"""Repeat-pass IW geometry and enhanced spectral diversity for focused CF32 bursts."""
from dataclasses import dataclass
import numpy as np
from scipy.interpolate import CubicHermiteSpline


def orbit(info, epoch):
    """Use local time to retain fractional-line precision across acquisitions."""
    try:
        data = info["orbit"]
        t = np.asarray(data["gps_seconds"], float) - epoch
        p = np.asarray(data["position_m"], float)
        v = np.asarray(data["velocity_m_s"], float)
        if (data["frame"] != "ECEF" or p.shape != (len(t), 3) or v.shape != p.shape
                or len(t) < 2 or np.any(np.diff(t) <= 0)):
            raise ValueError
        return CubicHermiteSpline(t, p, v)
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError("Repeat-pass registration needs valid ECEF orbit metadata in both files.") from exc


def _dot(a, b):
    return np.sum(a*b, axis=-1)


def _unit(a):
    return a/np.linalg.norm(a, axis=-1, keepdims=True)


def project(primary, secondary, t, r, *, terrain=None, ground=False):
    """Position right-looking zero-Doppler points on WGS84, then solve secondary time and range."""
    s = primary(t)
    along = _unit(primary(t, 1))
    down = _unit(along*_dot(along, s)[..., None] - s)
    right = np.cross(down, along)
    axes = np.array([6378137., 6378137., 6356752.314245])
    radius = np.linalg.norm(s, axis=-1)/np.linalg.norm(s/axes, axis=-1)
    for _ in range(5):
        vertical = (_dot(s, s)+r*r-radius**2)/(-2*_dot(s, down))
        if np.any(abs(vertical) >= r):
            raise ValueError("Range does not intersect the reference ellipsoid.")
        target = s + vertical[..., None]*down + np.sqrt(r*r-vertical**2)[..., None]*right
        radius = np.linalg.norm(target, axis=-1)/np.linalg.norm(target/axes, axis=-1)

    if terrain is not None:
        # Iterate the ellipsoidal height at fixed radar time and range.
        for _ in range(16):
            normal = _unit(target/axes**2)
            height = terrain(normal)
            error = height - (np.linalg.norm(target, axis=-1)-radius)*_dot(normal, _unit(target))
            if np.max(abs(error)) < .5:
                break
            radial = np.linalg.norm(target, axis=-1) + .7*error/_dot(normal, _unit(target))
            vertical = (_dot(s, s)+r*r-radial**2)/(-2*_dot(s, down))
            target = s + vertical[..., None]*down + np.sqrt(r*r-vertical**2)[..., None]*right
            radius = np.linalg.norm(target, axis=-1)/np.linalg.norm(target/axes, axis=-1)
        invalid = abs(error) > 5
    if ground:
        return _unit(target/axes**2)

    # Initialize at the closest orbit knot and solve (satellite-target) dot velocity = 0.
    knots = secondary.x
    u = np.full_like(t, knots[np.argmin(np.linalg.norm(secondary(knots)-s.mean(axis=0), axis=1))])
    for _ in range(5):
        d, v = secondary(u)-target, secondary(u, 1)
        u -= _dot(d, v)/(_dot(v, v)+_dot(d, secondary(u, 2)))
    if (not np.all(np.isfinite(u)) or np.any(u < knots[0]-3) or np.any(u > knots[-1]+3)):
        raise ValueError("No overlapping orbit coverage.")
    distance = np.linalg.norm(secondary(u)-target, axis=-1)
    if terrain is not None:
        distance[invalid] = np.nan
    return u, distance


def geometric_pairs(left, right, a_segments, b_segments):
    """Match by predicted ground coverage, allowing missing bursts or different source indices."""
    primary = orbit(left, a_segments[0].origin_ticks/65536)
    secondary = orbit(right, b_segments[0].origin_ticks/65536)
    available = list(range(len(b_segments)))
    for i, a in enumerate(a_segments):
        if not available:
            break
        y, x = np.mgrid[0:a.rows-1:3j, 0:a.cols-1:7j].reshape(2, -1)
        t = a.azimuth.start + y*a.azimuth.step
        r = 1000*(a.slant.start + x*a.slant.step)
        try:
            u, distance = project(primary, secondary, t, r)
        except ValueError:
            continue
        def separation(j):
            b = b_segments[j]
            return abs(u.mean() - (b.azimuth.start + .5*(b.rows-1)*b.azimuth.step))
        j = min(available, key=separation)
        b = b_segments[j]
        if separation(j) > .4*b.rows*b.azimuth.step:
            continue
        coords = np.c_[(u-b.azimuth.start)/b.azimuth.step,
                       (distance/1000-b.slant.start)/b.slant.step]
        model = np.linalg.lstsq(np.c_[y, x, np.ones_like(x)], coords, rcond=None)[0]
        if (not np.isfinite(model).all() or min(model[0,0], model[1,1]) <= 0 or
                abs(coords[:, 1].mean()-b.cols/2) > .45*b.cols):
            continue
        available.remove(j)
        yield i, j, model


@dataclass(frozen=True)
class Timing:
    delay_s: float
    slope_s_km: float = 0.
    center_km: float = 0.

    samples: tuple | None = None

    def at(self, r):
        if self.samples is not None:
            return np.interp(r, *self.samples)
        return self.delay_s + (r-self.center_km)*self.slope_s_km


@dataclass
class Overlap:
    # One independent measurement per range strip. Phase is the earlier
    # burst interferogram times the conjugate of the later one.
    phase: np.ndarray
    strength: np.ndarray
    separation_hz: np.ndarray
    validation: np.ndarray
    range_km: np.ndarray | None = None

    def estimate(self):
        use = ~self.validation & (self.strength >= .12)
        if use.sum() < 3:
            raise ValueError("insufficient coherent overlap")
        p, w, f = self.phase[use], self.strength[use], self.separation_hz[use]
        mean = np.average(np.exp(1j*p), weights=w)
        if abs(mean) < .6 or abs(np.angle(mean)) > .9*np.pi:
            raise ValueError("scattered or ambiguous overlap phase")
        if np.min(f) < 100 or np.max(f) > 2*np.min(f):
            raise ValueError("unreliable Doppler separation")
        # Solve within the principal ambiguity interval around the image fit.
        # A positive secondary line shift decreases the double-difference phase.
        # Start at the circular mean so a smooth range gradient crossing
        # the +/-pi cut isn't split into opposite timing errors.
        dt = np.angle(mean)/(2*np.pi*np.average(f, weights=w))
        for _ in range(4):
            err = np.angle(np.exp(1j*(p - 2*np.pi*f*dt)))
            dt += np.sum(w*f*err)/(2*np.pi*np.sum(w*f*f))
        return dt

    def profile(self):
        """Fit an additional range slope only when supported by coherent strips."""
        dt = self.estimate()
        use = ~self.validation & (self.strength >= .12)
        if self.range_km is None or use.sum() < 6:
            return Timing(dt)
        r, f, w = self.range_km[use], self.separation_hz[use], self.strength[use]
        center = np.average(r, weights=w*f*f)
        x = r-center
        if np.ptp(x) < 1e-6:
            return Timing(dt)
        error = np.angle(np.exp(1j*(self.phase[use]-2*np.pi*f*dt)))
        gradient = 2*np.pi*f*x
        slope = np.sum(w*error*gradient)/np.sum(w*gradient**2)
        residual = error-gradient*slope
        uncertainty = np.sqrt(np.sum(w*residual**2)/((len(r)-2)*np.sum(w*gradient**2)))
        # A resolved slope may take the ends across the phase cut, but
        # adjacent measurements must still resolve the ambiguity.
        if (abs(slope) < 3*uncertainty or np.max(abs(np.diff(gradient*slope))) > np.pi/2
                or np.max(abs(f*(dt+slope*x))) > .75):
            return Timing(dt)
        return Timing(dt, slope, center)

    def local_profile(self):
        """Resolve nonlinear timing only where neighboring training strips agree."""
        use = ~self.validation
        r, w, p, f = (v[use] for v in
                      (self.range_km, self.strength, self.phase, self.separation_hz))
        good = (w >= .12) & (f >= 100)
        if good.sum() < 12 or np.ptp(r) <= 0:
            raise ValueError("insufficient coherent local strips")
        # Circular kernel regression. Suppress isolated samples and phase
        # estimates near the half-cycle ambiguity rather than guessing a turn.
        step = np.median(np.diff(r))
        delta = (r[:, None]-r)/step
        weights = np.exp(-.5*(delta/.85)**2)*w*good
        z = weights @ np.exp(1j*p) / np.maximum(weights.sum(axis=1),1e-12)
        supported = (abs(z) > .7) & (((abs(delta)<2.1) & good).sum(axis=1)>=3)
        if supported.sum() < .65*len(r):
            raise ValueError("inconsistent local overlap phase")
        angle = np.angle(z)
        taper = np.clip((np.pi-abs(angle))/(.18*np.pi),0,1)
        dt = np.where(supported, angle*taper/(2*np.pi*np.maximum(f,100)),0.)
        if np.median(abs(angle[supported])) > .9*np.pi:
            raise ValueError("ambiguous local phase")
        return Timing(float(np.median(dt)), samples=(r,dt))

    def summary(self, reference=None):
        ref = self if reference is None else reference
        if not np.array_equal(self.range_km, ref.range_km):
            raise ValueError("overlap coverage changed")
        use = ref.validation & (ref.strength >= .12)
        if not use.any():
            return None
        z = np.average(np.exp(1j*self.phase[use]), weights=ref.strength[use])
        return float(np.angle(z)), float(abs(z)), int(use.sum())


def _sample(burst, y, x):
    """Interpolate an overlap patch and estimate its unaliased carrier in Hz."""
    from scipy import ndimage
    h, w = burst.data.shape[:2]
    if y.min() < 1 or y.max() > h-2 or x.min() < 1 or x.max() > w-2:
        raise ValueError("overlap outside valid samples")
    start = max(0, int(x.min())-10)
    end = min(w, int(x.max())+12)
    strip = burst.samples(np.s_[:, start:end])
    # Fit the carrier slope in the interior, avoiding weak burst edges.
    step = max(1, (end-start)//80)
    # Adjacent pairs spread through the burst keep the carrier unambiguous
    # without reading every full-width row for each edge measurement.
    lines = np.arange(int(.08*h), int(.92*h), max(1, h//128))
    z = strip[lines, ::step].astype(complex)
    other = strip[lines+1, ::step].astype(complex)
    inc = np.unwrap(np.angle(np.sum(other*z.conj(), axis=1)))
    inc -= 2*np.pi*np.rint(np.median(inc)/(2*np.pi))
    slope, offset = np.polyfit(lines+.5, inc, 1)
    def phase(t):
        return np.exp(1j*t*(offset+.5*slope*t))
    top = max(0, int(y.min())-10)
    bottom = min(h, int(y.max())+12)
    base = strip[top:bottom].astype(complex)*phase(np.arange(top, bottom))[:, None].conj()
    patch = ndimage.map_coordinates(base, [y-top, x-start], order=3, mode="mirror")*phase(y)
    return patch, (offset+slope*y.mean())/(2*np.pi*burst.spacing[0])


def _interferogram(a, match, t, r):
    seg = match.reference
    y = (t-seg.azimuth.start)/seg.azimuth.step
    x = (r-seg.slant.start)/seg.slant.step
    left, _ = _sample(a, y, x)
    right, freq = _sample(match.source, *match.coordinates(y, x))
    # Multilook each interferogram separately. Forward and backward looks
    # need not share speckle, even for the same ground location.
    def sums(z):
        return z.reshape(len(z)//4, 4, z.shape[1]//8, 8).sum((1, 3))
    power = np.sqrt(sums(abs(left)**2)*sums(abs(right)**2))
    gamma = sums(left*right.conj())/np.maximum(power, 1e-100)
    return gamma, freq


def measure_overlap(a, first, b, second, strips=20):
    """Sample the common time/range rectangle. Odd strips are validation only."""
    sa, sb = first.reference, second.reference
    if sb.index != sa.index+1 or second.source.number != first.source.number+1:
        raise ValueError("nonconsecutive bursts")
    dt = max(sa.azimuth.step, sb.azimuth.step)
    dr = max(sa.slant.step, sb.slant.step)
    t0 = max(s.azimuth.start for s in (sa, sb))
    t1 = min(s.azimuth.start+(s.rows-1)*s.azimuth.step for s in (sa, sb))
    r0 = max(s.slant.start for s in (sa, sb))
    r1 = min(s.slant.start+(s.cols-1)*s.slant.step for s in (sa, sb))
    rows = min(24, int((t1-t0)/dt-6)//4*4)
    cols = min(256, int((r1-r0)/dr/strips*.75)//8*8)
    if rows < 8 or cols < 32:
        raise ValueError("too little common time or range")
    times = (t0+t1)/2 + (np.arange(rows)-(rows-1)/2)*dt
    values = []
    for j in range(strips):
        center = r0+(j+.5)*(r1-r0)/strips
        r, t = np.meshgrid(center+(np.arange(cols)-(cols-1)/2)*dr, times)
        try:
            g, f = _interferogram(a, first, t, r)
            h, k = _interferogram(b, second, t, r)
        except ValueError:
            continue
        cross = np.mean(g*h.conj())
        if np.isfinite(cross) and np.isfinite(f-k):
            values.append((np.angle(cross), abs(cross), f-k, bool(j%2), center))
    if not values:
        raise ValueError("no valid overlap strips")
    p, w, f, val, distance = np.array(values).T
    return Overlap(p, w, f, val.astype(bool), distance)


def adjust(match, start, end):
    """Linearly blend the two overlap timing profiles in azimuth."""
    from dataclasses import replace
    model = match.model.copy()
    axis = match.reference.slant
    dt = match.source.spacing[0]
    last = match.reference.rows-1
    if start.samples is not None or end.samples is not None:
        r = axis.start + axis.step*np.arange(match.reference.cols)
        offsets = np.array([start.at(r), end.at(r)])/dt
        return replace(match, azimuth_offsets=offsets, esd_start_s=start.delay_s,
                       esd_end_s=end.delay_s)
    model[2,0] += start.at(axis.start)/dt
    model[0,0] += (end.at(axis.start)-start.at(axis.start))/(last*dt)
    model[1,0] += start.slope_s_km*axis.step/dt
    cross = (end.slope_s_km-start.slope_s_km)*axis.step/(last*dt)
    return replace(match, model=model, azimuth_xy=cross,
                   esd_start_s=start.delay_s, esd_end_s=end.delay_s)


def refine_overlaps(pairs, progress):
    """Estimate edge timing offsets before resampling the full secondary image."""
    from dataclasses import replace
    edges = [None]*(len(pairs)+1)
    notes = {}
    observations = {}
    for j, ((a, first), (b, second)) in enumerate(zip(pairs, pairs[1:]), 1):
        progress(.5*(j-1)/max(1, len(pairs)-1), f"ESD overlap {a.number} → {b.number}")
        try:
            stats = measure_overlap(a, first, b, second)
            try:
                timing = stats.profile()
            except ValueError:
                timing = None
            train = ~stats.validation & (stats.strength >= .12)
            if timing is not None:
                predicted = 2*np.pi*stats.separation_hz*timing.at(stats.range_km)
                error = np.angle(np.exp(1j*(stats.phase-predicted)))
            if train.sum() >= 6 and (timing is None or np.mean(error[train]**2) > .25**2):
                try:
                    timing = measure_overlap(a,first,b,second,strips=100).local_profile()
                except ValueError:
                    if timing is None:
                        raise
            if timing is None:
                raise ValueError("scattered or ambiguous overlap phase")
            edges[j] = timing
            observations[j] = stats
            label = "local median " if timing.samples is not None else ""
            notes[j] = f"ESD to next burst {label}{timing.delay_s*1e6:+.2f} µs"
        except ValueError as exc:
            notes[j] = f"ESD skipped ({exc})"
    result = []
    for j, (a, match) in enumerate(pairs):
        start, end = edges[j:j+2]
        # At a swath endpoint only one boundary is constrained. Never
        # transfer a correction across a missing burst or rejected boundary.
        if start is not None or end is not None:
            match = adjust(match, start or (end if j == 0 else Timing(0.)),
                           end or (start if j == len(pairs)-1 else Timing(0.)))
        result.append((a, replace(match, esd_report=notes.get(j+1, ""))))
    for j, before in observations.items():
        a, first = result[j-1]
        b, second = result[j]
        progress(.5+.5*(j-1)/(len(pairs)-1), f"Checking overlap {a.number} → {b.number}")
        try:
            after = measure_overlap(a, first, b, second)
            left, right = before.summary(), after.summary(before)
            if left and right:
                report = (f"{first.esd_report} • phase step {np.degrees(left[0]):+.1f}° → "
                          f"{np.degrees(right[0]):+.1f}° ({right[2]} check strips)")
                result[j-1] = a, replace(first, esd_report=report)
        except ValueError:
            result[j-1] = a, replace(first, esd_report=first.esd_report+" • check unavailable")
    return result


def _spectra(tile):
    """Deramp one native 128x128 patch, then form short, tapered sublooks."""
    y = np.arange(len(tile))
    increments = np.unwrap(np.angle(np.sum(tile[1:]*tile[:-1].conj(), axis=1)))
    slope, offset = np.polyfit(y[:-1]+.5, increments, 1)
    base = tile*np.exp(-1j*y[:, None]*(offset+.5*slope*y[:, None]))
    blocks = base.reshape(4, 32, 4, 32).transpose(0, 2, 1, 3).reshape(-1, 32, 32)
    window = np.hanning(32)
    return np.fft.fft2(blocks*window[:, None]*window)


def _fractional_offset(a, b):
    """Maximize incoherently summed sublook correlation near the amplitude fit."""
    u, v = _spectra(a), _spectra(b)
    power = np.sqrt(np.sum(abs(u)**2, axis=(1, 2))*np.sum(abs(v)**2, axis=(1, 2)))
    cross = u*v.conj()/np.maximum(power[:, None, None], 1e-100)
    t = np.arange(-8, 9)/10
    kernel = np.exp(-2j*np.pi*np.fft.fftfreq(32)[:, None]*t)

    def lag(c):
        scores = np.mean(abs(c@kernel)**2, axis=0)
        k = scores.argmax()
        if k == 0 or k == len(t)-1:
            return np.nan
        return t[k]+.05*(scores[k+1]-scores[k-1])/(2*scores[k]-scores[k-1]-scores[k+1])

    return lag(cross.sum(2)), lag(cross.sum(1)), np.mean(abs(cross.sum((1, 2))))


def refine_texture(a, match):
    """Resolve subpixel amplitude bias before ESD's narrow ambiguity interval."""
    from dataclasses import replace
    b = match.source
    if max(abs(match.model[:2]-np.eye(2)).ravel()) > .002 or a.data.shape[0] < 256 or a.data.shape[1] < 1100:
        return match
    fits = []
    for y in np.linspace(80, a.data.shape[0]-80, 5, dtype=int):
        for x in np.linspace(500, a.data.shape[1]-500, 10, dtype=int):
            yb, xb = np.rint([y, x, 1] @ match.model).astype(int)
            if min(yb, xb) < 64 or yb+64 > b.data.shape[0] or xb+64 > b.data.shape[1]:
                continue
            left = a.data[y-64:y+64, x-64:x+64].astype(complex)
            right = b.data[yb-64:yb+64, xb-64:xb+64].astype(complex)
            dy, dx, corr = _fractional_offset(left, right)
            if np.isfinite(dy+dx) and corr > .26:
                fits.append([y, x, 1., yb+dy, xb+dx, corr])
    if len(fits) < 12:
        return match
    z = np.array(fits)
    design = z[:, :3]
    if np.linalg.matrix_rank(design) < 3:
        return match
    error = z[:, 3:5]-design@match.model
    weights = z[:, 5]**2
    for _ in range(4):
        correction = np.linalg.lstsq(design*weights[:, None], error*weights[:, None], rcond=None)[0]
        residuals = np.linalg.norm(error-design@correction, axis=1)
        weights = z[:, 5]**2/np.maximum(1., residuals/.025)
    if np.median(residuals) > .12:
        return match
    return replace(match, model=match.model+correction, count=len(z),
                   residual=float(np.median(residuals)), correlation=float(np.median(z[:, 5])))
