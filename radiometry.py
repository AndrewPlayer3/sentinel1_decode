"""Transfer ESA IW GRD sigma nought to focused CF32 from the same acquisition."""

import argparse
from datetime import datetime
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter1d


def gps(value):
    t = datetime.fromisoformat(value.rstrip("Z"))
    leap = 16 + (t >= datetime(2015, 7, 1)) + (t >= datetime(2017, 1, 1))
    return (t - datetime(1980, 1, 6)).total_seconds() + leap


def reference(image, annotation, calibration):
    from osgeo import gdal

    meta, cal = (ET.parse(p).getroot() for p in (annotation, calibration))
    header = dict((e.tag, e.text) for e in meta.find("adsHeader"))
    if (
        header["productType"] != "GRD"
        or header["mode"] != "IW"
        or any(cal.findtext("adsHeader/" + k) != v for k, v in header.items())
    ):
        raise ValueError("Expected matching IW GRD annotation and calibration")
    gdal.UseExceptions()
    ds = gdal.Open(str(image))
    h, w = ds.RasterYSize, ds.RasterXSize
    if (h, w) != tuple(int(meta.findtext(".//" + k)) for k in ("numberOfLines", "numberOfSamples")):
        raise ValueError("GRD dimensions disagree with annotation")
    vectors = cal.findall(".//calibrationVector")
    lines = [int(v.findtext("line")) for v in vectors]
    lut = np.array(
        [
            np.interp(
                np.arange(w),
                np.fromstring(v.findtext("pixel"), sep=" "),
                np.fromstring(v.findtext("sigmaNought"), sep=" "),
            )
            for v in vectors
        ]
    )
    if not np.all(lut > 0):
        raise ValueError("Invalid sigma nought LUT")
    # Average linear power in ~600 m cells. Interpolate the LUT along both axes.
    n = 60
    x = np.arange(w // n) * n + (n - 1) / 2
    y = np.arange(h // n) * n + (n - 1) / 2
    power = np.empty((len(y), len(x)))
    for i in range(len(y)):
        rows = np.arange(i * n, (i + 1) * n)
        j = np.clip(np.searchsorted(lines, rows), 1, len(lines) - 1)
        lo, hi = np.asarray(lines)[j - 1], np.asarray(lines)[j]
        gain = lut[j - 1] + ((rows - lo) / (hi - lo))[:, None] * (lut[j] - lut[j - 1])
        dn = ds.ReadAsArray(0, i * n, w, n)
        blocks = ((dn / gain) ** 2)[:, : len(x) * n].reshape(n, -1, n)
        power[i] = np.where(blocks.min((0, 2)) > 0, blocks.mean((0, 2)), np.nan)
    points = meta.findall(".//geolocationGridPoint")
    px = np.unique([int(p.findtext("pixel")) for p in points])
    line = np.unique([int(p.findtext("line")) for p in points])
    ranges = np.array([float(p.findtext("slantRangeTime")) for p in points]).reshape(len(line), len(px))
    r = RegularGridInterpolator((line, px), ranges)((y[:, None], x[None, :])) * 149896229
    t = gps(meta.findtext(".//productFirstLineUtcTime")) + y * float(
        meta.findtext(".//azimuthTimeInterval")
    )
    return header, t, r, power


def cells(data, g, ref):
    _, times, ranges, sigma = ref
    ny = round(0.09 * g["azimuth_sampling_rate_hz"])
    nx = round(400 / g["range_spacing_m"])
    h, w = g["rows"] // ny, g["valid_cols"] // nx
    row, col = g["row_offset"], g["first_valid_col"]
    start = (
        g["first_packet_coarse_time"] + g["first_packet_fine_time"] / 65536 + g["azimuth_start_offset_s"]
    )
    t = start + (np.arange(h) * ny + (ny - 1) / 2) / g["azimuth_sampling_rate_hz"]
    r = g["starting_slant_range_m"] + (col + np.arange(w) * nx + (nx - 1) / 2) * g["range_spacing_m"]
    for i, time in enumerate(t):
        j = np.searchsorted(times, time)
        if i < 3 or i >= h - 3 or j == 0 or j == len(times):
            continue
        a = (time - times[j - 1]) / (times[j] - times[j - 1])
        target = sum(
            weight * np.interp(r, ranges[k], sigma[k], left=np.nan, right=np.nan)
            for weight, k in [(1 - a, j - 1), (a, j)]
        )
        z = data[row + i * ny : row + (i + 1) * ny, col : col + w * nx]
        power = np.square(np.abs(z), dtype=np.float64).reshape(ny, w, nx).mean((0, 2))
        valid = np.isfinite(target) & (target > 0) & (power > 0)
        yield r[valid], 10 * np.log10(target[valid] / power[valid])


def fit(r, delta):
    # Robust range-only transfer. Never equalize the scene's own brightness.
    bins = np.rint(r / 1000).astype(int)
    x, counts = np.unique(bins, return_counts=True)
    x = x[counts >= 30]
    if len(x) < 20 or np.max(np.diff(x)) > 3:
        raise ValueError("Insufficient common GRD coverage")
    db = [np.median(delta[bins == k]) for k in x]
    return x * 1000, gaussian_filter1d(db, 1.2, mode="nearest")


def profile(path, ref):
    info = json.loads(path.with_suffix(".json").read_text())
    header = ref[0]
    if info["processing_level"] != "azimuth_compressed" or "radiometry" in info:
        raise ValueError("Expected uncalibrated focused CF32")
    if info["swath"] not in ("IW1", "IW2", "IW3"):
        raise ValueError("Expected an IW swath")
    source = info["source_file"].lower()
    if source.startswith("s1") and "-iw-raw-" in source:
        suffix = f"-{int(header['absoluteOrbitNumber']):06d}-{int(header['missionDataTakeId']):06x}.dat"
        if not source.startswith(header["missionId"].lower()) or not source.endswith(suffix):
            raise ValueError("GRD mission, orbit or datatake mismatch")
    data = np.memmap(path, "complex64", "r", shape=(info["rows"], info["cols"]))
    samples = [[], []]
    for g in info["segments"]:
        if g["polarization"] != header["polarisation"]:
            raise ValueError("Polarization mismatch")
        samples[g["source_index"] % 2].extend(cells(data, g, ref))
    if any(not group for group in samples):
        raise ValueError("Need overlapping even and odd bursts to fit and validate")
    train, test = [np.concatenate(group, axis=1) for group in samples]
    x, db = fit(*train)
    if x[-1] - x[0] < 0.8 * g["valid_cols"] * g["range_spacing_m"]:
        raise ValueError("Insufficient swath coverage")
    err = np.interp(test[0], x, db) - test[1]
    print(
        info["swath"],
        "held-out cells",
        len(err),
        "bias / median absolute error / P90 absolute error (dB)",
        np.round([np.median(err), np.median(abs(err)), np.percentile(abs(err), 90)], 3),
    )
    return dict(
        source_file=info["source_file"],
        polarization=g["polarization"],
        range_alpha=g["range_window_coefficient"],
        azimuth_alpha=g["azimuth_window_coefficient"],
        bandwidth_hz=g["doppler_bandwidth_hz"],
        delay=info["instrument_calibration"]["applied"],
        range_m=x.tolist(),
        gain_db=db.tolist(),
    )


def apply(path, output, document):
    """Stream a calibrated copy without repeating the FFTs."""
    info = json.loads(path.with_suffix(".json").read_text())
    p = document["swaths"][info["swath"]]
    if (
        document["method"] not in ("grd_sigma0_v1", "l0_iw_sigma0_v1")
        or "radiometry" in info
        or info["processing_level"] != "azimuth_compressed"
        or p["source_file"] != info["source_file"]
        or p["delay"] != info["instrument_calibration"]["applied"]
    ):
        raise ValueError("Incompatible calibration or already calibrated")
    shape = info["rows"], info["cols"]
    data = np.memmap(path, "complex64", "r", shape=shape)
    gains = []
    for g in info["segments"]:
        if (
            p["polarization"] != g["polarization"]
            or p["range_alpha"] != g["range_window_coefficient"]
            or p["azimuth_alpha"] != g["azimuth_window_coefficient"]
            or p["bandwidth_hz"] != g["doppler_bandwidth_hz"]
        ):
            raise ValueError("Incompatible processing settings")
        r = g["starting_slant_range_m"] + np.arange(shape[1]) * g["range_spacing_m"]
        curve = p["bursts"][str(g["source_index"])] if "bursts" in p else p
        gain = 10 ** (np.interp(r, curve["range_m"], curve["gain_db"]) / 20)
        if not np.all(np.isfinite(gain) & (gain > 0)):
            raise ValueError("Invalid amplitude gain")
        rows = 10 ** (np.asarray(curve.get("row_db", np.zeros(g["rows"]))) / 20)
        if rows.shape != (g["rows"],) or not np.all(np.isfinite(rows) & (rows > 0)):
            raise ValueError("Invalid azimuth gain")
        gains.append((gain, rows))
    info["radiometry"] = dict(
        method=document["method"], reference=document["reference"], profile=p, power="sigma0"
    )
    output.mkdir(parents=True, exist_ok=True)
    target = output / path.name
    if target.with_suffix(".json").exists():
        raise FileExistsError(target.with_suffix(".json"))
    with target.open("xb") as f:
        for g, (gain, rows) in zip(info["segments"], gains):
            end = g["row_offset"] + g["rows"]
            for i in range(g["row_offset"], end, 64):
                j = i - g["row_offset"]
                (data[i : min(i + 64, end)] * gain * rows[j : j + 64, None]).astype("complex64").tofile(
                    f
                )
    target.with_suffix(".json").write_text(json.dumps(info, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply-to", type=Path, help="Directory for calibrated copies")
    for name in ("measurement", "annotation", "calibration", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("focused", type=Path, nargs="+")
    args = parser.parse_args()
    ref = reference(args.measurement, args.annotation, args.calibration)
    profiles = {}
    for path in args.focused:
        swath = json.loads(path.with_suffix(".json").read_text())["swath"]
        if swath in profiles:
            raise ValueError("Provide one focused file per swath")
        profiles[swath] = profile(path, ref)
    with args.output.open("x") as f:
        json.dump(dict(method="grd_sigma0_v1", reference=ref[0], swaths=profiles), f, indent=2)
    if args.apply_to:
        for path in args.focused:
            apply(path, args.apply_to, json.loads(args.output.read_text()))
