"""Orbit projection, TOPS spectral diversity and repeat-pass registration."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from viewer_registration import register
from viewer_tops import Overlap, orbit, project


class RepeatPassTests(unittest.TestCase):
    @staticmethod
    def vectors(epoch, offset=0):
        # Equatorial position, northbound velocity. Identical tracks
        # visit the same points at a known time offset.
        t = np.arange(-2., 6.)
        return dict(frame="ECEF", gps_seconds=(epoch+t).tolist(),
                    position_m=[[7078137., 0., (x-offset)*7500] for x in t],
                    velocity_m_s=[[0., 0., 7500.]]*len(t))

    def test_zero_doppler(self):
        a = orbit({"orbit": self.vectors(10)}, 10)
        b = orbit({"orbit": self.vectors(1000000, .25)}, 1000000)
        t = np.array([.2, .6, 1.1])
        r = np.array([820000., 854000., 901000.])
        u, distance = project(a, b, t, r)
        np.testing.assert_allclose(u, t+.25, atol=1e-9)
        np.testing.assert_allclose(distance, r, atol=1e-6)
        with self.assertRaises(ValueError):
            project(a, b, t, r/10)
        with self.assertRaises(ValueError):
            orbit({"orbit": {}}, 10)

    def test_range_slope_across_phase_cut(self):
        r = np.linspace(800., 860., 20)
        f = np.full_like(r, 4000.)
        delay = 95e-6 + (r-830.)*1.3e-6
        phase = np.angle(np.exp(2j*np.pi*f*delay))
        check = np.arange(len(r))%2 == 1
        phase[check] = 0.
        obs = Overlap(phase, np.ones_like(r), f, check, r)
        np.testing.assert_allclose(obs.profile().at(r), delay, atol=1e-12)

    def test_esd_uses_training_only(self):
        freq = np.linspace(3900., 4200., 12)
        check = np.arange(12)%2 == 1
        phase = 2*np.pi*freq*23e-6
        phase[check] = -1.5
        obs = Overlap(phase, np.ones_like(phase), freq, check)
        self.assertAlmostEqual(obs.estimate(), 23e-6, places=12)
        self.assertAlmostEqual(obs.summary()[0], -1.5)
        obs.strength[:] = .01
        with self.assertRaises(ValueError):
            obs.estimate()
        obs.strength[:] = 1
        obs.phase[:] = np.pi
        with self.assertRaises(ValueError):
            obs.estimate()

    def test_registration_with_injected_delay(self):
        from viewer import read_grid
        with tempfile.TemporaryDirectory() as tmp:
            paths, grids = [], []
            n, w = 320, 1200
            rng = np.random.default_rng(3)
            scene = rng.uniform(.25, 2, (2, n, w))
            for index, epoch in enumerate([1200000000, 1201036800]):
                path = Path(tmp)/f"pass{index}.cf32"
                # Relative carrier displacement with unchanged amplitudes
                # isolates ESD from the log-texture tie point fit.
                y = np.arange(n)-(n-1)/2-index*.018
                phase = np.pi*1500*(y/500)**2
                (scene*np.exp(1j*phase[None,:,None])).astype('complex64').tofile(path)
                segs = [dict(source_index=k, row_offset=k*n, rows=n, valid_cols=w,
                             first_valid_col=0, first_packet_coarse_time=epoch,
                             first_packet_fine_time=0, azimuth_start_offset_s=k*.58,
                             polarization="VV", range_spacing_m=2.75, starting_slant_range_m=855000,
                             range_sampling_rate_hz=54e6, azimuth_sampling_rate_hz=500)
                        for k in range(2)]
                path.with_suffix(".json").write_text(json.dumps(dict(
                    schema_version=1, swath="IW2", processing_level="azimuth_compressed",
                    rows=2*n, cols=w, segments=segs, orbit=self.vectors(epoch))))
                paths.append(path)
                grids.append(read_grid(path))
            output, _, matches, rejected = register(paths[0], grids[0], paths[1], grids[1], lambda *_: None)
            self.assertFalse(rejected)
            self.assertEqual(len(matches), 2)
            for match in matches:
                self.assertTrue(match.orbit_assisted)
                self.assertAlmostEqual(match.esd_start_s*500, .018, delta=.002)
            self.assertTrue(np.isfinite(output).all())
            del output

    def test_bilinear_reramp_across_strip_boundary(self):
        from viewer_registration import Burst, Match, resample
        y, x = np.mgrid[:128, :640]
        z = np.exp(.4j*y).astype('complex64')
        b = Burst(0, 0., (.002, 2.), z, 0, 0, None)
        m = Match(None, b, np.eye(3, 2), 1, 0., 1., azimuth_xy=1e-5)
        out = np.zeros_like(z)
        resample(b, m.model, (4, 8), (120, 630), out, lambda _: None, m.azimuth_xy)
        region = np.s_[4:120, 8:630]
        native, _ = m.coordinates(y[region], x[region])
        np.testing.assert_allclose(out[region], np.exp(.4j*native), atol=2e-6)
