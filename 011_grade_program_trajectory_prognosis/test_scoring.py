"""Synthetic unit tests for score math only; not clinical evidence."""
import unittest
import numpy as np
import pandas as pd
from common import bh
from phenotype import fit_hps,fit_hts
class TestScores(unittest.TestCase):
    def test_bh(self):
        np.testing.assert_allclose(bh([.01,.04,.03,np.nan])[:3],[.03,.04,.04])
    def test_hps_heldout(self):
        x=pd.DataFrame({"P1":[0,.1,.2,.3,.8,.9,1.,.95]},index=list("abcdefgh"))
        g=pd.Series([2,2,2,2,4,4,4,4],index=x.index)
        score,m=fit_hps(x,g,"a")
        self.assertLess(score,0);self.assertEqual(m["programs"],["P1"])
        x.loc["a","P1"]=10
        score2,m2=fit_hps(x,g,"a")
        self.assertEqual(m,m2);self.assertGreater(score2,0)
    def test_hts(self):
        x=pd.DataFrame({"early":[.8,.8,.8,.8,.1,.1,.1,.1],"late":[.1,.1,.1,.1,.8,.8,.8,.8],"unassigned":[.1]*8},index=list("abcdefgh"))
        g=pd.Series([2]*4+[4]*4,index=x.index)
        z,m,c=fit_hts(x,g,"a");self.assertLess(z,0);self.assertAlmostEqual(c,.9)
        z,m,c=fit_hts(x,g,"h");self.assertGreater(z,0)
        x.loc["a"]=[0,0,1];z,m,c=fit_hts(x,g,"a");self.assertTrue(np.isnan(z))
if __name__=="__main__":unittest.main()
