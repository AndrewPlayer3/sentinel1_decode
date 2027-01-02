from datetime import datetime, timedelta
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
import zipfile

import numpy as np

from viewer_insar import interferogram, precise, smooth, phase_grid


class InterferometryTests(unittest.TestCase):
    def setUp(self):
        self.info = dict(orbit=dict(frame='ECEF',gps_seconds=[0,10,20,30],
            position_m=[[7078137,0,7500*t] for t in (0,10,20,30)],
            velocity_m_s=[[0,0,7500]]*4))

    def test_precise_time_and_coverage(self):
        osv = []
        for t in (0,10,20,30):
            tai = datetime(1980,1,6)+timedelta(seconds=t+19)
            osv.append(f'<OSV><TAI>TAI={tai.isoformat()}</TAI><X>7078137</X><Y>0</Y>'
                       f'<Z>{7500*t}</Z><VX>0</VX><VY>0</VY><VZ>7500</VZ></OSV>')
        xml = ('<root><File_Type>AUX_POEORB</File_Type><Ref_Frame>EARTH_FIXED</Ref_Frame>'
               + ''.join(osv)+'</root>')
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'orbit.zip'
            with zipfile.ZipFile(path,'w') as z:
                z.writestr('pass.EOF',xml)
                z.writestr('archive/pass.EOF',xml)
            o = precise(path,self.info,10)
            np.testing.assert_allclose(o(1),[7078137,0,82500])
            eof = Path(tmp)/'pass.EOF'
            eof.write_text(xml.replace('POEORB','RESORB'))
            np.testing.assert_allclose(precise(eof,self.info,10,'RESORB')(1),o(1))
            with self.assertRaisesRegex(ValueError,'POEORB'):
                precise(eof,self.info,10,'POEORB')
            self.info['orbit']['gps_seconds'][-1] += 1
            with self.assertRaisesRegex(ValueError,'cover'):
                precise(path,self.info,10)

    def test_conflicting_orbit_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'pair.zip'
            with zipfile.ZipFile(path,'w') as archive:
                archive.writestr('a.EOF','a')
                archive.writestr('b.EOF','b')
            with self.assertRaisesRegex(ValueError,'distinct'):
                precise(path,self.info,10)

    def test_interferogram_sign_and_coherence(self):
        p = smooth(self.info,0)
        a = np.full((50,100),2e20*np.exp(.4j))
        b = np.full_like(a,1e20)
        s = SimpleNamespace(rows=50,cols=100,azimuth=SimpleNamespace(start=1,step=.002),
                            slant=SimpleNamespace(start=850,step=.002))
        tracks = (p,p,5.405e9)
        t,r,z = interferogram(a,b,s,tracks)
        self.assertEqual(z.shape,(10,4))
        np.testing.assert_allclose(z,np.exp(.4j),atol=1e-5)
        np.testing.assert_allclose(t[0],1.004)
        np.testing.assert_allclose(r[0],850.024)
        t,r,z = interferogram(a,b,s,tracks,looks=(4,8))
        self.assertEqual(z.shape,(12,12))
        np.testing.assert_allclose([t[0],r[0]],[1.003,850.007])
        np.testing.assert_allclose(z,np.exp(.4j),atol=1e-5)
        for counts in [(0,1),(2,51),(1,-1)]:
            with self.assertRaises(ValueError):
                interferogram(a,b,s,tracks,looks=counts)
        b[:]=0
        self.assertTrue(np.isnan(interferogram(a,b,s,tracks)[2]).all())

    def test_terrain_phase(self):
        p = smooth(self.info,0)
        for pos in self.info['orbit']['position_m']:
            pos[1] += 35
        tracks = (p,smooth(self.info,0),5.405e9)
        t,r = np.arange(3.),np.array([830.,840.])
        base = phase_grid(tracks,t,r)
        zero = phase_grid(tracks,t,r,lambda n: np.zeros(len(n)))
        elevated = phase_grid(tracks,t,r,lambda n: np.full(len(n),1000.))
        np.testing.assert_allclose(zero,base,atol=.001)
        self.assertGreater(np.min(abs(elevated-base)),1)
