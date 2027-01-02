import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from viewer_downloads import focused_orbit
from viewer_focused import sample_bursts, multilook
from viewer_geocode import GeographicGrid


def burst(name,start):
    return SimpleNamespace(swath=name,row=1,col=2,rows=5,cols=5,azimuth_spacing_m=10,
                           azimuth=SimpleNamespace(start=start,step=1),
                           slant=SimpleNamespace(start=800,step=.006))


class FocusedTests(unittest.TestCase):
    def test_interior_overlap_and_gaps(self):
        a,b = burst('A',0),burst('A',3)
        b.row = 6
        data = np.zeros((6,7),np.complex64)
        data[1:,2:] = 1+2j
        values,db = sample_bursts([a,b],{'A':np.vstack([data,2*data[1:]])},np.array([3,4,8,1]),
                                 np.array([800.012,800.012,800.012,799]),[None,None])
        np.testing.assert_equal(values[:2],[1+2j,2+4j])
        self.assertTrue(np.isnan(values[2:]).all())
        self.assertTrue(np.isnan(db[2:]).all())

    def test_multilook_power_and_partial_edges(self):
        data = np.zeros((6,7),np.complex64)
        data[1:,2:] = 2e20
        data[1,2] = -2e20
        result,ny,nx = multilook(burst('A',0),data,20)
        self.assertEqual((ny,nx),(2,2))
        self.assertEqual(result.shape,(3,3))
        np.testing.assert_allclose(result,20*np.log10(2e20),atol=1e-4)

    @patch('viewer_downloads._orbit_files',side_effect=ValueError('No coverage'))
    def test_smooth_fallback_and_legacy_epoch(self,lookup):
        info = dict(source_file='s1b-test.dat',orbit=dict(frame='ECEF',gps_seconds=[1.5,2.5,3.5],
                    position_m=[[7078137,0,7500*t] for t in [0,1,2]],velocity_m_s=[[0,0,7500]]*3))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/'s.json'
            for legacy in [True,False]:
                if not legacy:
                    info['orbit']['time_source'] = 'pod_preferred'
                path.write_text(json.dumps(info))
                track,kind,_ = focused_orbit(path,65536,Path(folder),lambda msg:None)
                self.assertIn('Smoothed',kind)
                self.assertEqual(track.x[0],1 if legacy else .5)
            lookup.side_effect = InterruptedError
            with self.assertRaises(InterruptedError):
                focused_orbit(path,65536,Path(folder),lambda msg:None)

    def test_complex_geotiff(self):
        try:
            from osgeo import gdal
        except ImportError:
            self.skipTest('GDAL not installed')
        geo = GeographicGrid(np.array([0.,1.]),np.array([1.,0.]),None)
        z = np.array([[2+4j,-3j],[1,complex(np.nan,np.nan)]],np.complex64)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'iq.tif'
            geo.save(path,{'Focused I/Q':z},{})
            ds = gdal.Open(str(path))
            np.testing.assert_equal(ds.ReadAsArray(),z)
            self.assertEqual(ds.GetSpatialRef().GetAuthorityCode(None),'4326')
            ds = None
