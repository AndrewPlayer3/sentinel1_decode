"""Array operations for the CF32 viewer. All coordinates refer to sample centers."""
from dataclasses import dataclass

import numpy as np


MODES = ("Magnitude (dB)", "Magnitude (linear)", "Wrapped phase (rad)", "Real (I)",
         "Imaginary (Q)", "Multilook intensity (dB, 4×4)")


def display_array(z, mode):
    if mode == MODES[0]:
        out = np.abs(z)
        out += 1e-12
        np.log10(out, out=out)
        out *= 20
        return out
    if mode == MODES[1]:
        return np.abs(z)
    if mode == MODES[2]:
        return np.angle(z)
    if mode in MODES[3:5]:
        return (z.real if mode == MODES[3] else z.imag).copy()
    if mode != MODES[5]:
        raise ValueError(mode)
    # Average power before taking logs. Partial edge blocks keep their own divisor.
    rows, cols = z.shape
    out = np.empty(z.shape, np.float32)
    starts = np.arange(0, cols, 4)
    widths = np.minimum(4, cols - starts)
    for i in range(0, rows, 256):
        power = np.square(np.abs(z[i:i+256]), dtype=np.float64)
        heights = np.minimum(4, len(power) - np.arange(0, len(power), 4))
        sums = np.add.reduceat(power, starts, axis=1)
        means = np.add.reduceat(sums, np.arange(0, len(power), 4), axis=0)
        db = 10 * np.log10(means / heights[:, None] / widths + 1e-24)
        out[i:i+256] = db.repeat(4, 0).repeat(4, 1)[:len(power), :cols]
    return out


def spectrum(z, axes):
    """Hann taper each transformed axis and normalize by coherent gain."""
    out = z.astype(np.complex128)
    for axis in axes:
        n = z.shape[axis]
        if n < 4:
            raise ValueError("Select at least four samples along each transformed axis.")
        window = np.hanning(n)
        window /= window.sum()
        out *= window[:, None] if axis == 0 else window
    return display_array(np.fft.fftshift(np.fft.fftn(out, axes=axes), axes=axes), MODES[0])


@dataclass
class Cut:
    offsets: np.ndarray
    db: np.ndarray
    crossings: tuple
    bounds: tuple
    pslr: float
    islr: float
    estimated_bounds: bool

    @property
    def width(self):
        return self.crossings[1] - self.crossings[0]


def measure_cut(samples, peak, factor):
    power = np.square(np.abs(samples) / abs(samples[peak]))
    sides = (power[peak::-1], power[peak:])
    crossings = []
    for a in sides:
        below = np.flatnonzero(a <= .5)
        if not below.size:
            raise ValueError("Missing half-power crossing. Select an isolated point.")
        j = below[0]
        crossings.append(j - 1 + (.5 - a[j-1]) / (a[j] - a[j-1]))
    width = sum(crossings)
    end = round(10 * width)
    if min(map(len, sides)) <= end:
        raise ValueError("Response too broad for ±10 IRW. Select a sharper isolated point.")
    low, high = int(.75 * width), int(1.65 * width)
    bounds = []
    estimated = False
    main = side = highest = 0.
    for a in sides:
        minima = np.flatnonzero((a[1:-1] <= a[:-2]) & (a[1:-1] < a[2:])) + 1
        valid = minima[(minima >= low) & (minima <= high)]
        estimated |= not valid.size
        k = valid[0] if valid.size else low + np.argmin(a[low:high+1])
        bounds.append(k)
        lobe = a[k:end+1]
        main += a[:k].sum() + .5 * (a[k] - a[0])
        side += lobe.sum() - .5 * (lobe[0] + lobe[-1])
        highest = max(highest, lobe.max())
    return Cut((np.arange(len(power)) - peak) / factor, 10*np.log10(power + 1e-24),
               (-crossings[0]/factor, crossings[1]/factor),
               (-bounds[0]/factor, bounds[1]/factor),
               10*np.log10(max(highest, 1e-24)), 10*np.log10(max(side/main, 1e-24)), estimated)


def point_response(data, segment, region):
    """Search inside region, then interpolate complex samples around the brightest pixel."""
    y, x = region
    crop = data[region]
    if not crop.size:
        raise ValueError("Box contains no sample centers.")
    # Bound temporary storage even for a whole-swath selection.
    best = -1
    for i in range(0, len(crop), 128):
        block = np.abs(crop[i:i+128])
        r, c = np.unravel_index(block.argmax(), block.shape)
        if block[r, c] > best:
            best = block[r, c]
            row, col = y.start+i+r, x.start+c
    if best <= 0 or not np.isfinite(best):
        raise ValueError("No finite point target found.")
    h = min(40, row-segment.row, col-segment.col, segment.row+segment.rows-1-row,
            segment.col+segment.cols-1-col)
    if h < 16:
        raise ValueError("Select a point at least 16 pixels inside the valid segment.")
    z = data[row-h:row+h+1, col-h:col+h+1].astype(np.complex128) / best
    if not np.isfinite(z).all():
        raise ValueError("Nonfinite samples near target.")
    # Center the local azimuth carrier using adjacent pulse pairs.
    core = z[h-4:h+5, h-4:h+5]
    grid = np.arange(-h, h+1)
    z *= np.exp(-1j * np.angle(np.vdot(core[:-1], core[1:])) * grid)[:, None]
    factor = 32
    extent = (h-2)*factor
    offsets = np.arange(-extent, extent+1) / factor
    delta = offsets[:, None] - grid
    kernel = np.sinc(delta) / np.sinc(delta / len(grid))
    # Find the subpixel peak, then evaluate just the two full cuts and a local map.
    center = kernel[extent-factor:extent+factor+1]
    patch = abs(center @ z @ center.T)
    iy, ix = np.unravel_index(patch.argmax(), patch.shape)
    if min(iy, ix, 2*factor-iy, 2*factor-ix) == 0:
        raise ValueError("Peak is outside the search center. Enclose the entire target.")
    iy, ix = iy+extent-factor, ix+extent-factor
    rg = measure_cut(kernel @ (kernel[iy] @ z), ix, factor)
    az = measure_cut(kernel @ (z @ kernel[ix]), iy, factor)
    radius = 6*factor
    image = abs(kernel[iy-radius:iy+radius+1:2] @ z @ kernel[ix-radius:ix+radius+1:2].T)
    return row+offsets[iy], col+offsets[ix], rg, az, 20*np.log10(image / patch.max() + 1e-12)


COMPARISONS = ("A − B magnitude (dB)", "A − B phase (rad)", "Coherence (7×7)")


def comparison_array(a, b, mode, progress=None):
    """Compare aligned valid samples. Bound intermediates and retain a halo across strips."""
    if mode not in COMPARISONS or a.shape != b.shape:
        raise ValueError("Expected a comparison mode and matching sample grids.")
    out = np.empty(a.shape, np.float32)
    radius = 3 if mode == COMPARISONS[2] else 0
    step = max(1, 512_000 // a.shape[1])
    for start in range(0, len(a), step):
        if progress is not None:
            progress(start)
        stop = min(len(a), start + step)
        lo = max(0, start-radius)
        region = slice(lo, stop+radius)
        # Focused CF32 amplitudes can exceed sqrt(float32.max).
        x, y = a[region].astype(np.complex128), b[region].astype(np.complex128)
        if mode == COMPARISONS[0]:
            out[start:stop] = display_array(x, MODES[0]) - display_array(y, MODES[0])
        elif mode == COMPARISONS[1]:
            out[start:stop] = np.angle(x*y.conj())
        else:
            cross = abs(_box_sum(x*y.conj(), radius))
            norm = np.sqrt(_box_sum(abs(x)**2, radius).clip(min=0) *
                           _box_sum(abs(y)**2, radius).clip(min=0))
            coherence = np.divide(cross, norm, out=np.zeros_like(norm), where=norm > 0)
            out[start:stop] = coherence[start-lo:stop-lo].clip(0, 1)
    return out


def _box_sum(data, radius):
    for axis in (0, 1):
        pad = [(0, 0), (0, 0)]
        pad[axis] = (radius+1, radius)
        sums = np.pad(data, pad).cumsum(axis=axis)
        n = 2*radius+1
        data = sums[n:] - sums[:-n] if axis == 0 else sums[:, n:] - sums[:, :-n]
    return data
