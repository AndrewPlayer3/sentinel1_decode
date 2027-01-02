import shutil
import unittest
from unittest.mock import patch
import numpy as np

from viewer_unwrap import displacement, mosaic, unwrap, tile_grid
from viewer_tops import Overlap


class UnwrapTests(unittest.TestCase):
    def test_mosaic_overlap_and_gap(self):
        def burst(y,x,value):
            return np.arange(6)+y,np.arange(4)+x,np.full((6,4),value)
        t,r,z = mosaic([burst(4,1,2),burst(0,0,1),burst(11,0,3)])
        self.assertEqual(z.shape,(17,5))
        self.assertEqual(z[4,2],1)
        self.assertEqual(z[5,2],2)
        self.assertTrue(np.isnan(z[10]).all())

    def test_los_reference(self):
        p = np.array([[0.,2*np.pi],[1.,5.]])
        labels = np.array([[1,1],[0,2]])
        result = displacement(p,labels,299792458.,(0,0))
        np.testing.assert_allclose(result[0],[0,-.5])
        self.assertTrue(np.isnan(result[1]).all())
        with self.assertRaises(ValueError):
            displacement(p,labels,299792458.,(1,0))

    @unittest.skipUnless(shutil.which('snaphu'),'SNAPHU not installed')
    def test_deformation_ramp(self):
        y,x = np.mgrid[:100,:128]
        true = .1*x+.08*y
        z = .9*np.exp(1j*true)
        z[:4] = 0
        phase,labels = unwrap(z,(5,25),.3)
        ok = labels==1
        self.assertGreater(ok.sum(),10000)
        self.assertFalse(labels[:4].any())
        self.assertLess(np.std((phase-true)[ok]),1e-4)

    @patch('viewer_unwrap.os.cpu_count',return_value=12)
    def test_worker_limits(self,_):
        self.assertEqual(tile_grid((3654,967)),(4,2))
        self.assertEqual(tile_grid((3654,967),1),(1,1))
        self.assertEqual(tile_grid((128,128)),(1,1))
        self.assertEqual(tile_grid((500,900),2),(1,2))

    @unittest.skipUnless(shutil.which('snaphu'),'SNAPHU not installed')
    @patch('viewer_unwrap.os.cpu_count',return_value=2)
    def test_parallel_component_across_seam(self,_):
        y,x = np.mgrid[:400,:800]
        true = .07*x+.03*y
        z = .9*np.exp(1j*true)
        messages = []
        phase,labels = unwrap(z,(5,25),.3,status=messages.append)
        self.assertIn('rebuilding',messages[-1])
        self.assertTrue(np.all(labels==1))
        self.assertLess(np.std(phase-true),1e-3)

    def test_local_esd(self):
        r = np.linspace(0,1,100)
        f = np.full(100,4000.)
        check = np.arange(100)%2==1
        expected = np.sin(2*np.pi*r)
        phase = np.where(check,2.7,expected)
        stat = Overlap(phase,np.ones(100),f,check,r)
        fit = stat.local_profile()
        np.testing.assert_allclose(fit.at(r[5:-5])*2*np.pi*4000,expected[5:-5],atol=.02)
        stat.strength[:] = 0
        with self.assertRaises(ValueError):
            stat.local_profile()
