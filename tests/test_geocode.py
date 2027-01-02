import tempfile
import unittest
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicHermiteSpline
from viewer_geocode import GeographicGrid, geocode, radar_coordinates
from viewer_insar import lonlat
from viewer_tops import project


class GeocodingTests(unittest.TestCase):
    def test_zero_doppler_round_trip(self):
        times = np.arange(-3.,4.)
        p = np.column_stack((np.full_like(times,7078137),0*times,7500*times))
        track = CubicHermiteSpline(times,p,np.tile([0,0,7500],(len(times),1)))
        t = np.array([-.9,0.,.8])
        r = np.array([801.,803.,805.])
        lon,lat = lonlat(project(track,None,t,r*1000,ground=True))
        u,d,los = radar_coordinates(track,0,lon,lat,0)
        np.testing.assert_allclose(t,u,atol=1e-8)
        np.testing.assert_allclose(r,d,atol=1e-6)
        np.testing.assert_allclose(np.linalg.norm(los,axis=1),1.)
        self.assertTrue((los[:,0]<0).all() and (los[:,2]>0).all())
        grid = geocode(track,np.linspace(-1,1,101),np.linspace(800,806,51),spacing=60)
        self.assertTrue(np.all(np.diff(grid.lat)<0))
        for i in range(3):
            j = np.argmin(abs(grid.lat-lat[i]))
            k = np.argmin(abs(grid.lon-lon[i]))
            row,col = divmod(grid.indices[j,k],51)
            self.assertEqual(row,round((t[i]+1)*50))
            self.assertEqual(col,round((r[i]-800)/.12))

    def test_export(self):
        try:
            from osgeo import gdal
        except ImportError:
            self.skipTest('GDAL not installed')
        grid = GeographicGrid(np.array([1.,2.]),np.array([3.,2.]),np.array([[1,0],[2,-1]]))
        with tempfile.TemporaryDirectory() as folder:
            f = Path(folder)/'map.tif'
            grid.save(f,{'values':np.arange(4)},dict(orbit='RESORB'))
            ds = gdal.Open(str(f))
            self.assertEqual(ds.GetGeoTransform(),(.5,1.,0.,3.5,0.,-1.))
            self.assertEqual(ds.GetSpatialRef().GetAuthorityCode(None),'4326')
            np.testing.assert_equal(ds.ReadAsArray(),[[1,0],[2,np.nan]])
            ds = None
