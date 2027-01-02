"""Estimate IW VV sigma0 gains using only Level-0 and Sentinel-1 auxiliary data."""

import argparse
import json
from pathlib import Path
import subprocess
import zipfile
import xml.etree.ElementTree as ET

import numpy as np
from viewer_insar import smooth, open_dem
from viewer_tops import project
from radiometry import apply


def auxiliary(path, kind):
    with zipfile.ZipFile(path) as z:
        (name,) = [k for k in z.namelist() if k.lower().endswith(f"-aux-{kind}.xml")]
        return name, ET.fromstring(z.read(name))


def range_gain(length, cols, alpha):
    # Match get_reference_function precisely. Its energy term is mean |h|^4
    # over the padded FFT. The unnormalised SRC inverse contributes cols.
    h = (alpha - (1 - alpha) * np.cos(2 * np.pi * np.arange(length) / (length - 1))) / length
    return cols * np.linalg.norm(h) * (cols + 2 * length) / np.sum(h**4)


def azimuth_gain(antenna, g, speed, wavelength, shrink):
    # Fraction of incident antenna power passed by the TOPS Doppler filter.
    pattern = antenna.find("azimuthAntennaPattern")
    db = np.fromstring(pattern.findtext("values"), sep=" ")
    angle = (np.arange(len(db)) - len(db) // 2) * float(pattern.findtext("azimuthAngleIncrement"))
    f = np.linspace(-0.5, 0.5, 4097) * g["input_prf_hz"]
    psi = np.degrees(f * wavelength / (2 * speed))
    power = 10 ** (np.interp(psi, angle, db) / 10)
    # A TOPS target traverses the beam faster than a stripmap target.
    extracted = 10 ** (np.interp(psi * shrink, angle, db) / 10)
    u = f / g["doppler_bandwidth_hz"]
    alpha = g["azimuth_window_coefficient"]
    window = np.where(abs(u) <= 0.5, alpha + (1 - alpha) * np.cos(2 * np.pi * u), 0)
    return np.sqrt(np.sum(extracted * window**2) / power.sum())


def elevation_gain(antenna, look):
    eap = antenna.find("elevationAntennaPattern")
    a = np.fromstring(eap.findtext("values"), sep=" ")
    pattern = a[::2] + 1j * a[1::2]
    angles = (np.arange(len(pattern)) - len(pattern) // 2) * float(
        eap.findtext("elevationAngleIncrement")
    )
    if np.any((look < angles[0]) | (look > angles[-1])):
        raise ValueError("Look direction outside antenna coverage")
    return np.sqrt(abs(np.interp(look, angles, pattern)))


def curve(g, packet, track, epoch, terrain, antenna, wavelength, pg, proc, steering):
    n = g["valid_cols"]
    r = g["starting_slant_range_m"] + np.linspace(0, n - 1, 257) * g["range_spacing_m"]
    mid = (
        g["first_packet_coarse_time"]
        - epoch
        + g["first_packet_fine_time"] / 65536
        + g["input_rows"] / 2 / g["input_prf_hz"]
    )
    t = np.full_like(r, mid)
    normal = project(track, None, t, r, terrain=terrain, ground=True)
    axes = np.array([6378137.0, 6378137.0, 6356752.314245])
    ground = normal * axes**2 / np.linalg.norm(normal * axes, axis=1)[:, None]
    if terrain is not None:
        ground += normal * terrain(normal)[:, None]
    pos = track(mid)
    los = pos - ground
    los /= np.linalg.norm(los, axis=1)[:, None]
    altitude = np.linalg.norm(pos) * (1 - 1 / np.linalg.norm(pos / axes))
    roll = 29.45 - 0.0566 * (altitude / 1000 - 711.7)
    look = np.degrees(np.arccos(los @ (pos / np.linalg.norm(pos)))) - roll
    incidence = np.arccos(np.sum(los * normal, axis=1))
    eap = elevation_gain(antenna, look)
    rg = range_gain(packet["chirp_length"], n, g["range_window_coefficient"])
    speed = np.linalg.norm(track(mid, 1))
    vr = np.sqrt(g["azimuth_spacing_m"] * speed * g["azimuth_sampling_rate_hz"])
    center_range = r[len(r) // 2]
    shrink = 1 + center_range * steering / vr
    az = azimuth_gain(antenna, g, speed, wavelength, shrink)
    ka = -2 * vr**2 / (wavelength * center_range)
    ks = 2 * speed * steering / wavelength
    kt = ka * ks / (ka - ks)
    time = (np.arange(g["rows"]) - g["rows"] / 2) / g["azimuth_sampling_rate_hz"]
    element = antenna.find("azimuthAntennaElementPattern")
    pattern = np.fromstring(element.findtext("values"), sep=" ")
    angle = (np.arange(len(pattern)) - len(pattern) // 2) * float(
        element.findtext("azimuthAngleIncrement")
    )
    row_db = -np.interp(np.degrees(time * kt * wavelength / (2 * speed)), angle, pattern)
    # Focusing already compensates R^3 relative to mid-range.
    ref = g["starting_slant_range_m"] + (n // 2) * g["range_spacing_m"]
    k = float(antenna.findtext("absoluteCalibrationConstant"))
    gain = pg * proc * (ref / 800000.0) ** 1.5 * np.sqrt(np.sin(incidence) / k) / (rg * az * eap)
    if not np.all(np.isfinite(gain) & (gain > 0)):
        raise ValueError("Invalid geometry or calibration gain")
    return dict(
        range_m=r.tolist(),
        gain_db=(20 * np.log10(gain)).tolist(),
        row_db=row_db.tolist(),
        pg_amplitude=pg,
        roll_deg=roll,
    )


def profile(info, raw, cal, ins, pp, terrain):
    sw = info["swath"]
    if (
        info["source_file"] != raw["source_file"]
        or info["processing_level"] != "azimuth_compressed"
        or "radiometry" in info
        or sw not in ("IW1", "IW2", "IW3")
    ):
        raise ValueError("Expected uncalibrated IW swath from supplied Level-0 file")
    query = f"[swath='{sw}'][polarisation='VV']"
    antenna = cal.find(".//calibrationParams" + query)
    instrument = ins.find(".//internalCalibrationParams" + query)
    params = pp.find(f".//product[productId='IW_SLC__1']//swathParams[swath='{sw}']/gain")
    proc = float(params.text.split()[2])  # HH HV VV VH
    model = np.fromstring(instrument.findtext("pgProductModel/values"), sep=" ")
    if not np.allclose(model.reshape(-1, 2), model[:2]):
        raise ValueError("Only constant nominal PG models supported")
    pri, peaks = np.asarray(raw["measurements"]).T
    if np.any(peaks <= 0) or np.any(np.diff(pri) <= 0):
        raise ValueError("Invalid calibration sequence")
    drift = np.median(peaks) / peaks
    epoch = info["segments"][0]["first_packet_coarse_time"]
    track = smooth(info, epoch)
    steering = np.radians(
        float(ins.findtext(f".//swathParams[swath='{sw}']/radarParams/azimuthSteeringRate"))
    )
    curves = {}
    for g in info["segments"]:
        index = g["source_index"]
        packet = raw["bursts"][sw][index]
        if g["polarization"] != "VV" or packet["time"] != g["first_packet_coarse_time"]:
            raise ValueError("Expected matching VV bursts")
        pg = np.linalg.norm(model[:2]) * np.interp(packet["pri"], pri, drift)
        curves[str(index)] = curve(
            g,
            packet,
            track,
            epoch,
            terrain,
            antenna,
            299792458 / info["radar_frequency_hz"],
            pg,
            proc,
            steering,
        )
    return dict(
        source_file=info["source_file"],
        polarization="VV",
        range_alpha=g["range_window_coefficient"],
        azimuth_alpha=g["azimuth_window_coefficient"],
        bandwidth_hz=g["doppler_bandwidth_hz"],
        delay=info["instrument_calibration"]["applied"],
        bursts=curves,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("raw", "cal", "ins", "pp1", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("focused", nargs="+", type=Path)
    parser.add_argument("--dem", type=Path)
    parser.add_argument("--apply-to", type=Path)
    args = parser.parse_args()
    files = [auxiliary(getattr(args, k), k) for k in ("cal", "ins", "pp1")]
    names, roots = zip(*files)
    if len({Path(name).stem[:3] for name in names}) != 1 or (
        args.raw.name.lower().startswith("s1")
        and not args.raw.name.lower().startswith(Path(names[0]).stem[:3])
    ):
        raise ValueError("Auxiliary mission mismatch")
    raw = json.loads(
        subprocess.check_output([Path(__file__).parent / "bin/s1_write", "calibration_power", args.raw])
    )
    terrain = open_dem(args.dem, strict=False) if args.dem else None
    doc = dict(
        method="l0_iw_sigma0_v1",
        reference=dict(
            auxiliary=names, replica=raw["method"], measurements=raw["measurements"], dem=str(args.dem)
        ),
        swaths={},
    )
    for path in args.focused:
        info = json.loads(path.with_suffix(".json").read_text())
        doc["swaths"][info["swath"]] = profile(info, raw, *roots, terrain)
    with args.output.open("x") as f:
        json.dump(doc, f, allow_nan=False)
    if args.apply_to:
        for path in args.focused:
            apply(path, args.apply_to, doc)


if __name__ == "__main__":
    main()
