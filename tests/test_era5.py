import unittest
import numpy as np

from viewer_era5 import column_delay, corrected_los


class TestERA5(unittest.TestCase):
    def test_column(self):
        z = np.arange(0.,50001.,1000.)
        p = 100000*np.exp(-z/8000)
        def evaluate(q):
            return column_delay(p,z*9.80665,np.full_like(z,280),np.full_like(z,q),
                                np.array([0.,1000.]))
        dry = evaluate(0)
        self.assertAlmostEqual(dry[0,0],2.271,places=2)
        np.testing.assert_equal(dry[:,1],0)
        wet = evaluate(.005)
        self.assertGreater(wet[0,1],wet[1,1])
        self.assertGreater(wet[1,1],0)
        np.testing.assert_equal(dry[:,0],wet[:,0])

    def test_positive_toward_and_datum(self):
        delay = np.array([[[.01,.02],[.02,.05],[0.,0.]]])
        los = np.array([[0.,-.04,np.nan]])
        np.testing.assert_allclose(corrected_los(los,delay),[[0,0,np.nan]],atol=1e-12)
        np.testing.assert_allclose(corrected_los(los*0,delay,(0,1)),[[-.04,0,np.nan]])
