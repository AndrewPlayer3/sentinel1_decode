import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from radiometry import apply, fit


class RadiometryTests(unittest.TestCase):
    def test_robust_transfer(self):
        r = np.repeat(np.arange(25) * 1000, 40)
        gain = np.full(r.shape, -380.0)
        gain[::4] += 30
        x, y = fit(r, gain)
        np.testing.assert_array_equal(x, np.unique(r))
        np.testing.assert_allclose(y, -380.0)
        with self.assertRaises(ValueError):
            fit(r[:40], gain[:40])

    def test_phase_and_settings(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            path = root / "a.cf32"
            z = np.array([0, 1j, 3 - 4j, -1, 2j], np.complex64)
            z.tofile(path)
            g = dict(
                source_index=5,
                row_offset=0,
                rows=1,
                starting_slant_range_m=10,
                range_spacing_m=1,
                polarization="VV",
                range_window_coefficient=0.75,
                azimuth_window_coefficient=0.8,
                doppler_bandwidth_hz=330,
            )
            info = dict(
                rows=1,
                cols=5,
                source_file="a.dat",
                swath="IW2",
                segments=[g],
                processing_level="azimuth_compressed",
                instrument_calibration=dict(applied=False),
            )
            path.with_suffix(".json").write_text(json.dumps(info))
            profile = dict(
                source_file="a.dat",
                range_m=[11, 13],
                gain_db=[-40, -20],
                delay=False,
                polarization="VV",
                range_alpha=0.75,
                azimuth_alpha=0.8,
                bandwidth_hz=330,
            )
            doc = dict(method="grd_sigma0_v1", reference={}, swaths=dict(IW2=profile))
            out = root / "out"
            apply(path, out, doc)
            result = np.fromfile(out / path.name, np.complex64)
            np.testing.assert_allclose(result, z * [0.01, 0.01, 10**-1.5, 0.1, 0.1])
            with self.assertRaises(ValueError):
                apply(out / path.name, root / "again", doc)
            doc["method"] = "l0_iw_sigma0_v1"
            profile["bursts"] = {"5": dict(range_m=[11, 13], gain_db=[-40, -20], row_db=[20])}
            apply(path, root / "l0", doc)
            np.testing.assert_allclose(np.fromfile(root / "l0" / path.name, np.complex64), 10 * result)
            profile["range_alpha"] = 0.65
            with self.assertRaises(ValueError):
                apply(path, root / "wrong", doc)
