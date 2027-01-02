import unittest
import xml.etree.ElementTree as ET
import numpy as np

from l0_radiometry import elevation_gain, range_gain
from viewer_focused import terrain_factor
from viewer_geocode import geographic_axes


class InstrumentTests(unittest.TestCase):
    def test_complex_pattern_interpolation(self):
        antenna = ET.fromstring("""<params><elevationAntennaPattern>
        <elevationAngleIncrement>1</elevationAngleIncrement>
        <values>0 4 4 0 0 -4</values></elevationAntennaPattern></params>""")
        np.testing.assert_allclose(elevation_gain(antenna, np.array([0, 0.5])), [2, 8**0.25])
        with self.assertRaises(ValueError):
            elevation_gain(antenna, np.array([2.0]))

    def test_filter_scaling(self):
        n = 128
        self.assertAlmostEqual(range_gain(n, 3000, 1) / (3000 * (3000 + 2 * n) * n**2.5), 1)

    def test_flat_gamma_and_facing_slope(self):
        a = np.radians(35.0)
        los = np.tile([-np.sin(a), 0, np.cos(a)], (4, 1))
        velocity = np.tile([0.0, 1.0, 0.0], (4, 1))
        factor = terrain_factor(los, velocity, np.array([0, 0.1, 1.0, -2.0]), np.zeros(4))
        self.assertAlmostEqual(factor[0], 1 / np.cos(a))
        self.assertLess(factor[1], factor[0])
        self.assertTrue(np.isnan(factor[2:]).all())

    def test_fine_scene_grids(self):
        lon, lat = np.array([-119, -116]), np.array([35, 37])
        for spacing in (10, 20, 30):
            x, y = geographic_axes(lon, lat, spacing, True, streaming=True)
            self.assertGreater(len(x) * len(y), 30_000_000)
            self.assertAlmostEqual((y[0] - y[1]) * 111132, spacing)
            self.assertAlmostEqual((x[1] - x[0]) * 111132 * np.cos(np.radians(36)), spacing)
            with self.assertRaises(ValueError):
                geographic_axes(lon, lat, spacing, True)
