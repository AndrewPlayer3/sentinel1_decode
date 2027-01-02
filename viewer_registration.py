"""Register focused radar images by matching log-amplitude texture in each burst."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, replace
from datetime import datetime
import xml.etree.ElementTree as ET

import numpy as np
from scipy import ndimage, signal
import tifffile


@dataclass(eq=False)
class Burst:
    number: int
    time: float
    spacing: tuple
    data: np.ndarray
    row: int
    col: int
    metres: float | None

    def samples(self, region):
        block = self.data[region]
        if block.ndim == 3:  # Sentinel-1 TIFF stores two signed int16 components.
            return block[..., 0] + np.complex64(1j)*block[..., 1]
        return block


def cf_bursts(array, segments):
    return [Burst(s.index, s.packet_time,
                  (s.azimuth.step, s.slant.step*1000),
                  array[s.row:s.row+s.rows, s.col:s.col+s.cols], s.row, s.col,
                  s.azimuth_spacing_m) for s in segments]


def slc_bursts(path, swath, polarization):
    annotation = path.parent.parent / "annotation" / (path.stem + ".xml")
    if not annotation.is_file():
        annotation = path.with_suffix(".xml")
    if not annotation.is_file():
        raise ValueError("Missing matching Sentinel-1 annotation XML in annotation/ or beside the TIFF.")
    try:
        xml = ET.parse(annotation)
    except ET.ParseError as exc:
        raise ValueError(f"Cannot read {annotation.name}: {exc}") from exc

    def field(name):
        value = xml.findtext(".//"+name)
        if not value:
            raise ValueError(f"Missing {name} in {annotation.name}")
        return value

    if field("productType") != "SLC" or field("swath") != swath:
        raise ValueError(f"Select the production {swath} SLC measurement TIFF.")
    if polarization and field("polarisation") != polarization:
        raise ValueError(f"Select the {polarization} polarization.")
    lines = int(field("linesPerBurst"))
    cols = int(field("numberOfSamples"))
    dy, dx = float(field("azimuthTimeInterval")), float(field("rangePixelSpacing"))
    metres = float(field("azimuthPixelSpacing"))
    bursts = xml.findall(".//burstList/burst")
    if not bursts or not all(np.isfinite(v) and v > 0 for v in (lines, cols, dy, dx, metres)):
        raise ValueError("Invalid Sentinel-1 burst sampling metadata.")
    shape = len(bursts)*lines, cols
    with tifffile.TiffFile(path) as tif:
        page = tif.pages[0]
        if page.shape != shape or page.compression != 1 or page.is_tiled:
            raise ValueError("Expected an uncompressed, strip-organized SLC matching its XML.")
        if page.sampleformat == 5 and page.bitspersample == 32:
            if (sum(page.databytecounts) != np.prod(shape)*4 or
                    not np.array_equal(np.diff(page.dataoffsets), page.databytecounts[:-1])):
                raise ValueError("The complex integer SLC strips must be contiguous.")
            array = np.memmap(path, tif.byteorder+"i2", mode="r", offset=page.dataoffsets[0],
                              shape=(*shape, 2))
        elif page.dtype == np.complex64:
            array = tifffile.memmap(path, mode="r")
        else:
            raise ValueError("Expected complex Sentinel-1 measurement pixels.")
    result = []
    for i, burst in enumerate(bursts):
        first, last = (np.fromstring(burst.findtext(key, ""), dtype=int, sep=" ")
                       for key in ("firstValidSample", "lastValidSample"))
        if len(first) != lines or len(last) != lines:
            raise ValueError("Invalid SLC valid-sample mask.")
        valid = np.flatnonzero((first >= 0) & (last >= first) & (last < cols))
        if not valid.size:
            continue
        # Use the common valid rectangle without interpolating across invalid lines.
        run = max(np.split(valid, np.flatnonzero(np.diff(valid) != 1)+1), key=len)
        y, end = i*lines+run[0], i*lines+run[-1]+1
        x, stop = first[run].max(), last[run].min()+1
        utc = datetime.fromisoformat(burst.findtext("sensingTime", "").rstrip("Z"))
        # Packet timestamps use GPS seconds. These are the leap steps during Sentinel-1.
        leap = 16 + (utc >= datetime(2015, 7, 1)) + (utc >= datetime(2017, 1, 1))
        time = (utc-datetime(1980, 1, 6)).total_seconds()+leap
        result.append(Burst(i, time, (dy, dx), array[y:end, x:stop], y, x, metres))
    return result


def texture(z):
    v = np.log(np.maximum(np.abs(z).astype(np.float32), 1e-30))
    v = np.clip(v, *np.percentile(v[::3, ::3], [2, 99.8]))
    return v - ndimage.gaussian_filter(v, 4)


def coarse(a, b, scale):
    # Build equally sampled thumbnails, averaging before decimation to suppress speckle.
    step = np.maximum(1, np.ceil(np.array(a.data.shape[:2]) / [512, 2048])).astype(int)
    def thumb(burst, stride):
        sy, sx = np.maximum(1, np.rint(stride)).astype(int)
        h, w = burst.data.shape[:2]
        h, w = h//sy, w//sx
        if min(h, w) < 8 or h*w > 10_000_000:
            raise ValueError("Insufficient common resolution for registration.")
        image = np.empty((h, w), np.float32)
        for i in range(0, h, 32):
            block = abs(burst.samples(np.s_[i*sy:min(i+32,h)*sy, :w*sx]))
            image[i:i+32] = block.reshape(-1, sy, w, sx).mean(axis=(1, 3))
        return texture(ndimage.zoom(image, np.array([sy, sx])/stride, order=1))
    small = thumb(a, step)
    large = thumb(b, step*scale)
    corr = signal.correlate(large, small, method="fft")
    shift = np.array(np.unravel_index(corr.argmax(), corr.shape))-np.array(small.shape)+1
    return shift * step * scale


def local_shift(a, b, center, scale, guess, half, margin):
    y, x = center
    patch = texture(a.samples(np.s_[y-half:y+half, x-half:x+half]))
    pos = scale*center + guess
    axis = np.arange(-half-margin, half+margin)
    coords = pos[:, None] + scale[:, None]*axis
    low = np.floor(coords[:, 0]).astype(int)
    high = np.ceil(coords[:, -1]).astype(int)+1
    if (low < 0).any() or (high > b.data.shape[:2]).any():
        return
    native = b.samples(np.s_[low[0]:high[0], low[1]:high[1]])
    search = ndimage.map_coordinates(texture(native), np.meshgrid(*(coords-low[:, None]),
                                      indexing="ij"), order=1)
    norm = np.linalg.norm(patch)
    if norm < 1e-5:
        return
    scores = signal.correlate(search, patch/norm, mode="valid", method="fft")
    summed = np.pad(search.astype(float)**2, ((1, 0), (1, 0))).cumsum(0).cumsum(1)
    k = 2*half
    energy = summed[k:, k:] + summed[:-k, :-k] - summed[k:, :-k] - summed[:-k, k:]
    scores /= np.sqrt(np.maximum(energy, 1e-12))
    i, j = np.unravel_index(scores.argmax(), scores.shape)
    if min(i, j, 2*margin-i, 2*margin-j) == 0 or scores[i, j] < .14:
        return
    def refine(left, peak, right):
        return .5*(right-left)/max(2*peak-left-right, 1e-10)
    shift = np.array([i+refine(*scores[i-1:i+2, j]), j+refine(*scores[i, j-1:j+2])])
    return guess + scale*(shift-margin), scores[i, j]


def fit(a, b, prediction=None):
    scale = np.array(a.spacing)/b.spacing
    if not np.isfinite(scale).all() or min(scale) < .2 or max(scale) > 5:
        raise ValueError("Pixel spacing ratio exceeds 5:1.")
    # For different passes, start every patch at its orbit-predicted location.
    # Fit residuals in the local image grid, keeping affine shear and scale.
    if prediction is None:
        prediction = np.vstack([np.diag(scale), coarse(a, b, scale)])
    shape = np.array(a.data.shape[:2])
    half = min(64, min(shape)//7)
    if half < 8:
        raise ValueError("Image too small for registration.")
    margin = min(24, max(4, min(shape)//12))
    matches = []
    for y in np.linspace(half, shape[0]-half, 7, dtype=int):
        for x in np.linspace(half, shape[1]-half, 15, dtype=int):
            point = np.array([y, x])
            guess = np.r_[point, 1] @ prediction - scale*point
            found = local_shift(a, b, point, scale, guess, half, margin)
            if found is not None:
                matches.append([y, x, *(found[0]-guess), found[1]])
    if len(matches) < 6:
        raise ValueError(f"Only {len(matches)} reliable matches.")
    m = np.array(matches)
    design = np.c_[m[:, :2], np.ones(len(m))]
    delta = m[:, 2:4]
    shift = np.median(delta, axis=0)
    error = np.linalg.norm((delta-shift)/scale, axis=1)
    for threshold in (8., 3., 1.5, .9):
        keep = error < threshold
        if keep.sum() < 6 or np.linalg.matrix_rank(design[keep]) < 3:
            raise ValueError("Too few consistent matches for an affine fit.")
        model = np.linalg.lstsq(design[keep], delta[keep], rcond=None)[0]
        error = np.linalg.norm((delta-design@model)/scale, axis=1)
    model += prediction
    return model, int(keep.sum()), np.median(error[keep]), np.median(m[keep, 4])


def overlap(shape, target, model):
    """Conservative rectangle in A whose corners all map inside B."""
    lo = np.zeros(2, int)
    hi = np.array(shape)-1
    for axis in (0, 1):
        slope = model[axis, axis]
        if slope <= 0:
            raise ValueError("Invalid registration scale.")
        shear = model[1-axis, axis]*hi[1-axis]
        lo[axis] = max(0, np.ceil((-model[2, axis]-min(0, shear))/slope))
        hi[axis] = min(hi[axis], np.floor((target[axis]-1-model[2, axis]-max(0, shear))/slope))
    if min(hi-lo) < 16:
        raise ValueError("No usable registered overlap.")
    return lo, hi+1


@dataclass
class Match:
    reference: object
    source: Burst
    model: np.ndarray
    count: int
    residual: float
    correlation: float
    orbit_assisted: bool = False
    esd_start_s: float = 0.
    esd_end_s: float = 0.
    esd_report: str = ""
    azimuth_xy: float = 0.
    azimuth_offsets: np.ndarray | None = None

    def coordinates(self, y, x):
        m = self.model
        row = m[0,0]*y + m[1,0]*x + m[2,0] + self.azimuth_xy*y*x
        if self.azimuth_offsets is not None:
            axis = np.arange(self.reference.cols)
            first,last = (np.interp(x,axis,v) for v in self.azimuth_offsets)
            row = row + first + (last-first)*y/(self.reference.rows-1)
        return row, m[0,1]*y + m[1,1]*x + m[2,1]

    def native_box(self, region):
        rows, cols = region
        corners = [[r-self.reference.row, c-self.reference.col, 1]
                   for r in (rows.start, rows.stop-1) for c in (cols.start, cols.stop-1)]
        if self.azimuth_offsets is not None:
            corners = [[r-self.reference.row,c-self.reference.col,1]
                       for r in (rows.start,rows.stop-1) for c in range(cols.start,cols.stop)]
        points = np.column_stack(self.coordinates(*np.asarray(corners).T[:2]))
        return tuple(slice(max(0, int(np.floor(a))), min(n, int(np.ceil(b))+1))
                     for a, b, n in zip(points.min(0), points.max(0), self.source.data.shape))


def resample(b, model, lo, hi, output, progress, azimuth_xy=0., azimuth_offsets=None):
    """Interpolate complex pixels in range strips with a locally estimated azimuth carrier."""
    def strip(x):
        end = min(x+512, hi[1])
        # Include neighboring columns for cubic interpolation near strip boundaries.
        corners = [[r, c, 1] for r in (lo[0], hi[0]-1) for c in (x, end-1)]
        native_x = np.array(corners) @ model[:, 1]
        start = max(0, int(native_x.min())-12)
        stop = min(b.data.shape[1], int(native_x.max())+14)
        z = b.samples(np.s_[:, start:stop]).astype(np.complex64, copy=True)
        # Adjacent-line phase changes can wrap repeatedly across a TOPS burst.
        pairs = np.sum(z[1:].astype(complex)*z[:-1].conj(), axis=1)
        # Resolve PRF crossings before integrating. Integer turns cancel on
        # native lines but change the reramp at fractional line coordinates.
        # The burst midpoint is assumed to be in the baseband ambiguity.
        increments = np.unwrap(np.angle(pairs))
        if increments.size:
            increments -= 2*np.pi*np.rint(np.median(increments)/(2*np.pi))
        phase = np.r_[0., np.cumsum(increments)]
        z *= np.exp(-1j*phase[:, None])
        offset = np.array([lo[0], x, 1]) @ model - [0, start]
        rows = np.arange(lo[0], hi[0])[:, None]
        cols = np.arange(x, end)
        y = model[2,0]+rows*model[0,0]+cols*model[1,0]
        if azimuth_xy or azimuth_offsets is not None:
            if azimuth_offsets is not None:
                first,last = azimuth_offsets[:,x:end]
                y += first+(last-first)*rows/(len(output)-1)
            y += azimuth_xy*rows*cols
            native_x = model[2,1]-start+rows*model[0,1]+cols*model[1,1]
            block = ndimage.map_coordinates(z, [y, native_x], order=3, mode="mirror")
        else:
            block = ndimage.affine_transform(z, model[:2].T, offset,
                                             output_shape=y.shape, order=3, mode="mirror")
        block *= np.exp(1j*np.interp(y, np.arange(len(phase)), phase))
        output[lo[0]:hi[0], x:end] = block

    # Keep work bounded so cancel waits for at most one batch. Qt stays on the main thread.
    with ThreadPoolExecutor(max_workers=3) as pool:
        for x in range(lo[1], hi[1], 3*512):
            progress((x-lo[1])/(hi[1]-lo[1]))
            list(pool.map(strip, range(x, min(hi[1], x+3*512), 512)))


def register(path, grid, other_path, other_grid, progress):
    """Keep reference file coordinates. Only expose valid jointly covered rectangles."""
    import json
    from tempfile import TemporaryFile
    level, shape, segments = grid
    if level != "azimuth_compressed" or (other_grid and other_grid[0] != level):
        raise ValueError("Registration requires azimuth-compressed inputs.")
    a_data = np.memmap(path, "complex64", "r", shape=shape)
    reference = cf_bursts(a_data, segments)
    if other_grid:
        _, other_shape, others = other_grid
        b_data = np.memmap(other_path, "complex64", "r", shape=other_shape)
        sources = cf_bursts(b_data, others)
    else:
        info = json.loads(path.with_suffix(".json").read_text())
        sources = slc_bursts(other_path, segments[0].swath, info["segments"][0].get("polarization"))
    if other_grid and segments[0].swath and sources and segments[0].swath != others[0].swath:
        raise ValueError("Select images of the same swath.")
    if not sources:
        raise ValueError("No valid comparison data.")
    candidates = []
    repeat = (other_grid is not None and segments[0].swath in ("IW1", "IW2", "IW3")
              and abs(reference[0].time-sources[0].time) > 3600)
    if repeat:
        from viewer_tops import geometric_pairs, refine_overlaps, refine_texture
        left = json.loads(path.with_suffix(".json").read_text())
        right = json.loads(other_path.with_suffix(".json").read_text())
        if left["segments"][0].get("polarization") != right["segments"][0].get("polarization"):
            raise ValueError("Select the same polarization for repeat-pass registration.")
        if "orbit" in left and "orbit" in right:
            for i, j, prediction in geometric_pairs(left, right, segments, others):
                candidates.append((reference[i], segments[i], sources[j], prediction))
        elif len(reference) != 1 or len(sources) != 1:
            raise ValueError("Reprocess both swaths with orbit metadata for repeat-pass registration.")
        else:
            repeat = False
    if not repeat:
        available = sources.copy()
        for a, seg in zip(reference, segments):
            if not available:
                break
            b = min(available, key=lambda candidate: abs(candidate.time-a.time))
            if abs(b.time-a.time) <= .1:
                candidates.append((a, seg, b, None))
                available.remove(b)
        if not candidates and len(reference) == len(sources) == 1 and other_grid:
            candidates = [(reference[0], segments[0], sources[0], None)]
    if not candidates:
        raise ValueError("No matching burst coverage. Check the acquisition and swath.")
    import shutil
    from tempfile import gettempdir
    if shutil.disk_usage(gettempdir()).free < np.prod(shape)*8:
        raise OSError("Insufficient temporary disk space for a registered complex image.")

    fitted, rejected = [], []
    for i, (a, seg, b, prediction) in enumerate(candidates):
        name = f"{seg.swath} burst {seg.index} ({i+1}/{len(candidates)})"
        progress(.2*i/len(candidates), ("Orbit matching " if repeat else "Matching ")+name)
        try:
            model, count, residual, corr = fit(a, b, prediction)
            overlap(a.data.shape, b.data.shape[:2], model)
        except ValueError as exc:
            rejected.append(f"{name}: {exc}")
            continue
        match = Match(seg, b, model, count, residual, corr, repeat)
        fitted.append((a, refine_texture(a, match) if repeat else match))
    if not fitted:
        raise ValueError("Registration failed. "+rejected[0])
    if repeat:
        fitted = refine_overlaps(fitted, lambda f, msg: progress(.2+.2*f, msg))
    with TemporaryFile() as tmp:
        aligned = np.memmap(tmp, "complex64", "w+", shape=shape)
    common, matches = [], []
    start = .4 if repeat else .2
    for i, (a, match) in enumerate(fitted):
        seg, b, model = match.reference, match.source, match.model
        name = f"{seg.swath} burst {seg.index} ({i+1}/{len(fitted)})"
        lo, hi = overlap(a.data.shape, b.data.shape[:2], model)
        if match.azimuth_offsets is not None:
            margin = int(np.ceil(np.max(abs(match.azimuth_offsets))/model[0,0]))
            lo[0] += margin
            hi[0] -= margin
        if match.azimuth_xy:
            # Bound the bilinear row displacement over the entire rectangle.
            margin = int(np.ceil(abs(match.azimuth_xy)*seg.rows*seg.cols/model[0,0]))
            lo[0] += margin
            hi[0] -= margin
        dest = aligned[seg.row:seg.row+seg.rows, seg.col:seg.col+seg.cols]
        resample(b, model, lo, hi, dest,
                 lambda f: progress(start+(1-start)*(i+f)/len(fitted), "Resampling "+name), match.azimuth_xy, match.azimuth_offsets)
        def shifted(axis, n):
            return replace(axis, start=axis.start+n*axis.step)
        common.append(replace(seg, row=seg.row+lo[0], col=seg.col+lo[1],
                              rows=hi[0]-lo[0], cols=hi[1]-lo[1],
                              slant=shifted(seg.slant, lo[1]), fast=shifted(seg.fast, lo[1]),
                              azimuth=shifted(seg.azimuth, lo[0])))
        matches.append(match)
    if not common:
        raise ValueError("Registration failed. "+rejected[0])
    progress(1, "Preparing comparison")
    return aligned, common, matches, rejected


def already_aligned(paths, a, b):
    """Keep highly correlated equal grids in their native sampling, avoiding interpolation."""
    images = [np.memmap(path, "complex64", "r", shape=a[1]) for path in paths]
    for left, right in zip(a[2], b[2]):
        if (left.swath != right.swath or abs(left.packet_time-right.packet_time) > .1 or
                abs(left.slant.start-right.slant.start) > left.slant.step*.1):
            return False
        y, x = left.row+left.rows//2, left.col+left.cols//2
        region = np.s_[max(left.row,y-128):min(left.row+left.rows,y+128),
                       max(left.col,x-256):min(left.col+left.cols,x+256)]
        u, v = [np.abs(im[region]).astype(float) for im in images]
        if np.allclose(u/max(u.max(), 1e-30), v/max(v.max(), 1e-30), atol=1e-6):
            continue
        u, v = texture(u), texture(v)
        if np.sum(u*v) <= .90*np.linalg.norm(u)*np.linalg.norm(v):
            return False
    return True
