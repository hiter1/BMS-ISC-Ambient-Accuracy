import unittest
import numpy as np
from numpy.testing import assert_allclose
from scipy.stats import norm
from scipy.optimize import lsq_linear
from src.diagnoser import thermal_glr_projections,thermal_window_glr
from src.structural_variants import build_variant
from scripts.reproduce import crossing

class MethodChecks(unittest.TestCase):
    def test_positive_ambient_endpoint_has_one_sided_null_quantile(self):
            # With exactly collinear heat and ambient responses at the upper bound,
            # the LR is (max(N(0,1),0))². Interior-centered null gives a lower quantile.
            a=np.array([.3,.5,.9,1.2]); s=100*a; bound=.35
            z=norm.ppf(np.linspace(.00001,.99999,100001))
            gram=np.column_stack((a,s)).T@np.column_stack((a,s))
            projections=(bound+z/np.linalg.norm(a))[:,None]*gram[0]
            score=thermal_glr_projections(projections,gram,bound)
            assert_allclose(np.quantile(score,.99),norm.isf(.01)**2,atol=.003)
            for value in (0.,1.,3.):
                y=bound*a+value*a/np.linalg.norm(a)
                assert_allclose(thermal_window_glr(y,a,s,bound)[0],value**2,atol=1e-10)

    def test_thermal_projection_geometry_matches_independent_optimizer(self):
            rng=np.random.default_rng(42)
            a,s=rng.normal(size=(2,30)); s+=a*5
            for b in (-.35,0.,.35):
                y=b*a+rng.normal(size=30)
                fit0=lsq_linear(a[:,None],y,bounds=(-.35,.35),tol=1e-12)
                fit1=lsq_linear(np.column_stack((a,s)),y,
                    bounds=([-.35,0.],[.35,np.inf]),tol=1e-12)
                expected=max(0.,2*(fit0.cost-fit1.cost))
                assert_allclose(thermal_window_glr(y,a,s,.35)[0],expected,atol=1e-8)

    def test_structural_ambient_conditions_and_single_fault_origin(self):
            expected={'nonthermal':False,'temperature_measurement_only':False,
                'known_ambient':True,'unknown_ambient_signal':False,'unknown_ambient_constant':True}
            for mode,isolable in expected.items():
                model=build_variant(mode)
                self.assertTrue(np.all(np.sum(model.F!=0,axis=0)==1))
                i,j=model.f.index('f_i'),model.f.index('f_isc')
                for causality in ('mixed','int'):
                    result=model.IsolabilityAnalysis(causality=causality,permute=False)
                    self.assertEqual(not bool(result[i,j] or result[j,i]),isolable)
            constant=build_variant('unknown_ambient_constant')
            self.assertIn('dT_amb',constant.x)
            self.assertIn('T_amb',constant.x)
            self.assertNotIn('T_amb',constant.z)

    def test_r50_interpolation_bracket_and_censoring(self):
            result=crossing([10,100,150,300],[1.,.75,.25,0.])
            self.assertEqual(result['r50_ohm'],125.)
            self.assertEqual((result['bracket_low_ohm'],result['bracket_high_ohm']),(100.,150.))
            self.assertEqual(crossing([10,100],[.3,.1])['status'],'below_smallest_tested')
            self.assertEqual(crossing([10,100],[1.,.8])['status'],'above_largest_tested')
            self.assertTrue(crossing([10,100,200],[1.,.4,.6])['nonmonotonic'])
