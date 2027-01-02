from datetime import date
import unittest

import numpy as np

from viewer_geocode import GeographicGrid
from viewer_gnss import stations,positions,cells,compare,MJD


class GNSSChecks(unittest.TestCase):
    def test_screen_and_change(self):
        periods = [(date(2019,6,25),date(2019,6,30)),(date(2019,7,7),date(2019,7,12))]
        listing = ['TEST 35 242 0 0 0 0 2019-06-01 2019-08-02 X']
        self.assertEqual(list(stations(listing,periods,[[-119,-117],[34,36]])),[('TEST',-118,35)])
        lines = [f'TEST _ _ {(a-MJD).days+k} 0 0 -118 1 {v} 2 0 3 0 0 35 -118 3'
                 for a,b in periods for k,v in enumerate([0,.1,.2] if a.month==6 else [.2,.4,8])]
        _,change,na,nb = positions(lines,'TEST',periods)
        np.testing.assert_allclose(change,[.3,0,0])
        self.assertEqual((na,nb),(3,3))
        with self.assertRaises(ValueError):
            positions(lines[:-1],'TEST',periods)
        with self.assertRaises(ValueError):
            positions(lines[:-1]+[lines[-1].replace('0 35','1 35')],'TEST',periods)

    def test_distinct_cells_and_common_mask(self):
        grid = GeographicGrid(np.array([0,.001,.002]),np.array([.001,0]),np.array([[0,0,1],[2,-1,3]]))
        layers = {'Coherence':np.array([.4,.39,.9,1]),'LOS':np.array([1,2,3,np.nan]),
                  'LOS ERA5':np.array([1,2,np.nan,4])}
        np.testing.assert_equal(cells(grid,layers,0,0,300,.4),[0])

    def test_held_out(self):
        rows = [dict(site=i,gnss_m=1,radar_m=v) for i,v in enumerate([1,2,5])]
        offset,err,rms = compare(rows,{0,1},'radar_m')
        np.testing.assert_equal(offset,[.5,.5,.5])
        self.assertEqual(rms,3.5)
        offset,_,_ = compare(rows,set(),'radar_m')
        np.testing.assert_equal(offset,[2.5,2,.5])
        self.assertIsNone(compare(rows[:1],set(),'radar_m')[2])
        self.assertIsNone(compare([],set(),'radar_m')[2])
