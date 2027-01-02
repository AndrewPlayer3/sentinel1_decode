import gzip
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from zipfile import ZipFile

import numpy as np
from viewer_trop import combined,fit_field,observation,zenith_at


class TropTests(unittest.TestCase):
    def test_interpolation_and_gap(self):
        text = ' ABCD 19:179:06300 2100 3\n ABCD 19:179:06600 2200 4'
        stamp = datetime(2019,6,28,1,47,30)
        self.assertAlmostEqual(zenith_at(text,'ABCD',stamp),2.15)
        with self.assertRaises(ValueError):
            zenith_at(text.replace('06600','06900'),'ABCD',stamp)
        with self.assertRaises(ValueError):
            zenith_at(text,'EFGH',stamp)

    @patch('viewer_trop.fetch')
    def test_cached_day(self,fetch):
        def provide(url,path,report):
            with ZipFile(path,'w') as archive:
                archive.writestr('ABCD.2019.179.trop.gz',gzip.compress(b' ABCD 19:179:06600 2000 5'))
        fetch.side_effect = provide
        with TemporaryDirectory() as tmp:
            for _ in range(2):
                self.assertEqual(observation('ABCD',datetime(2019,6,28,1,50),Path(tmp),lambda _:None),2)
        fetch.assert_called_once()

    def test_local_support_and_duplicate_coordinates(self):
        field = fit_field([10,10,10],[45,45,45],[.02,.02,.02])
        near,far = field([10,20],[45,45])
        self.assertGreater(near,0)
        self.assertLess(near,.02)
        self.assertAlmostEqual(far,0)

    @patch('viewer_trop.scene_hours',return_value=np.array([1.,2.]))
    @patch('viewer_trop.observation')
    @patch('viewer_trop.open_dem')
    @patch('viewer_trop.ground_blocks')
    def test_differential_sign_and_los_mapping(self,blocks,dem,obs,hours):
        blocks.return_value = [(slice(0,1),np.array([0.,0.]),np.array([0.,0.]),None,np.array([1.,.5]))]
        obs.side_effect = [2.,2.03]*3
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/'era.npz'
            np.savez(path,hours=[1.,2.],lat=[0,1],lon=[0,1],height=[0,100],
                     delta=np.full((2,2,2,2),.005),gx=[0,1],gy=[0,1],geoid=np.zeros((2,2)))
            sites = [(s,0.,0.,0.) for s in ['AAAA','BBBB','CCCC']]
            adjustment,samples,skip = combined([],path,None,[0],[0,1],None,sites,Path(tmp),lambda _:None)
        self.assertEqual(len(samples),3)
        self.assertFalse(skip)
        self.assertAlmostEqual(samples['AAAA'][2],.02)
        self.assertGreater(adjustment[0,0],0)
        self.assertAlmostEqual(adjustment[0,1],2*adjustment[0,0])
