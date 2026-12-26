import unittest, math
from pfrsizer import Reaction,Feed,PFRConfig,solve_pfr,compute_equilibrium_conversion
class Checks(unittest.TestCase):
    def test_fogler53(self):
        E=82000*4.184
        r=Reaction(dict(A=-1,B=1,C=1),.072*math.exp(E/8314),E)
        s=solve_pfr(r,Feed(dict(A=193),1100,607950),config=PFRConfig(target_X=.8,cross_sectional_area=1))
        self.assertAlmostEqual(s.final_V,2.28,delta=.012)
        self.assertAlmostEqual(s.final_V,2.29047451,places=6)
    def test_audit(self):
        f=Feed(dict(A=1),300,100000)
        r=Reaction(dict(A=-1,B=1),10,10000)
        c=PFRConfig(target_X=.8,cross_sectional_area=1,isothermal_T=600)
        self.assertAlmostEqual(solve_pfr(r,f,config=c).final_V,.05959973,6)
        c.max_L=.0001
        self.assertFalse(solve_pfr(r,f,config=c).success)
        r=Reaction(dict(A=-1,B=1),.5,0,-10000)
        self.assertAlmostEqual(solve_pfr(r,Feed(dict(A=1),298.15),dict(A=100,B=200),PFRConfig(mode='adiabatic',target_X=.8)).final_T,342.594444,4)
        r=Reaction(dict(A=-1,B=1),1,0,-40000,reversible=True,Kc0=1,Tr=300)
        self.assertAlmostEqual(r.get_Kc(400),.018146,6)
        r=Reaction(dict(A=-1,B=2),1,0,reversible=True,Kc=10)
        self.assertAlmostEqual(compute_equilibrium_conversion(300,1e5,Feed(dict(A=1,I=9)),r),.546251,6)
