import unittest,numpy as np
from math_engine.core import *
from ds.methods import loop,dp
class Test(unittest.TestCase):
    def test_terms(self):
        for c,s in [([1,1],[0,1]),([1,1,1],[0,0,1]),([3,2],[2,5]),([0,0],[2,5])]:
            for n in range(15):
                self.assertEqual(matrix_term(c,s,n),loop(c,s,n)); self.assertEqual(dp(c,s,n),loop(c,s,n))
    def test_power(self):
        for n in [0,1,8]: np.testing.assert_array_equal(power(companion([1,1]),n),np.linalg.matrix_power(np.array([[1,1],[1,0]]),n))
    def test_characteristic(self):
        for c in [[1],[1,1],[1,1,1],[0,0]]: np.testing.assert_allclose(characteristic(c),np.poly(companion(c)),atol=1e-7)
    def test_eigen(self):
        for c in [[1],[1,1],[1,1,1],[0,-1],[2,-1]]:
            roots,p,d,pi,w=spectral(c,[1]*len(c)); expected=np.linalg.eigvals(companion(c))
            for r in roots: self.assertLess(min(abs(r-x) for x in expected),1e-5)
            np.testing.assert_allclose(multiply(companion(c),p),multiply(p,d),atol=1e-6)
            if pi is not None: np.testing.assert_allclose(multiply(multiply(p,d),pi),companion(c),atol=1e-6)
    def test_inverse(self):
        for a in [[[1]],[[1,2],[3,4]],[[0,1],[1,0]]]: np.testing.assert_allclose(inverse(a),np.linalg.inv(a))
        with self.assertRaises(ValueError): inverse([[1,1],[1,1]])
    def test_formula(self):
        for c,s in [([1,1],[0,1]),([1,1,1],[0,0,1]),([0,-1],[1,0])]:
            r,p,d,pi,w=spectral(c,s)
            for n in [0,1,10]: self.assertAlmostEqual(sum(a*b**n for a,b in zip(w,r)).real,matrix_term(c,s,n),places=6)
if __name__=='__main__': unittest.main()
