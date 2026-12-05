"""Synthetic unit checks for contrast arithmetic, not biological results."""
import unittest
import numpy as np
from trajectory_genes import phase_contrasts,ttest
class TestDynamic(unittest.TestCase):
    def test_transient(self):
        a=np.array([[[0.],[3.],[0.]],[[0.],[4.],[0.]],[[0.],[5.],[0.]],[[0.],[6.],[0.]]])
        z=phase_contrasts(a)
        self.assertTrue((z["mid-early"]>0).all())
        self.assertTrue((z["late-mid"]<0).all())
        self.assertTrue((z["late-early"]==0).all())
        m,p,_,_,s=ttest(z["mid-early"]);self.assertGreater(m[0],0);self.assertLess(p[0],.05);self.assertEqual(s[0],1.)
    def test_null(self):
        m,p,*_=ttest(np.zeros((5,2)));np.testing.assert_array_equal(p,[1,1])
    def test_branch_shape(self):
        a=np.array([[[1.],[2.],[4.]]]);b=np.array([[[2.],[3.],[5.]]])
        for z in phase_contrasts(b-a).values():self.assertEqual(z[0,0],0)
if __name__=="__main__":unittest.main()
