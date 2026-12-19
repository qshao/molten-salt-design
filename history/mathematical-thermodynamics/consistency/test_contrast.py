"""Synthetic and model checks for the experimental contrast calculator."""
import unittest
import numpy as np
from contrast_tool import compute,T,s,WEIGHT,SLOPE

class ContrastTests(unittest.TestCase):
    def test_exact_cancel(self):
        for a in [0.,1.e6,1.e7]:
            self.assertAlmostEqual(compute(68.074+a*s)[0],0.)
    def test_drift(self):
        self.assertAlmostEqual(compute(80.+.01*(T-975),slope=.01)[0],0.)
        self.assertAlmostEqual(compute([80.]*3,err=[.3]*3,drift=.001)[2][1],.6+.001*abs(SLOPE))
    def test_covariance(self):
        self.assertAlmostEqual(compute([80.]*3,cov=np.ones((3,3)))[1],0.)
        self.assertAlmostEqual(compute([80.]*3,cov=np.eye(3))[1],np.linalg.norm(WEIGHT))
    def test_invalid(self):
        for m in [np.zeros((2,2)),np.ones((3,3))-np.eye(3),np.diag([1.,1.,-1.])]:
            with self.assertRaises(ValueError):compute([80.]*3,cov=m)
        with self.assertRaises(ValueError):compute([80.,80.,np.nan])
        with self.assertRaises(ValueError):compute([80.]*3,err=[0,0,-.1])

if __name__=='__main__':unittest.main()
