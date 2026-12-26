from studio import *
import unittest
class Studio(unittest.TestCase):
    def setUp(self):
        self.d={k:v[0] if isinstance(v,list) else v for k,v in fields.items()}
    def test_liquid(self):
        self.d['Fluid']='Liquid'
        s=solve(self.d,example,kinetics)
        self.assertAlmostEqual(s['Volume m3'][-1],.002*np.log(5),8)
        self.assertAlmostEqual(sum(s[k][-1] for k in 'ABC'),1)
        self.d.update({'Mode':'Rate','Length / limit (m)':s['Length m'][-1]})
        self.assertAlmostEqual(solve(self.d,example,kinetics)['Conversion'][-1],.8,6)
    def test_energy(self):
        self.d.update(Thermal='Adiabatic',Fluid='Liquid')
        a=solve(self.d,'A 1 100 0\nB 0 100 1','A -> B | 1 | 0 | -10000')
        t=a['T K'][-1]
        self.assertAlmostEqual(100*(t-300)+.4*(t-298.15)**2,8000,2)
        self.d['Thermal']='Countercurrent'
        b=solve(self.d,example,kinetics)
        self.assertAlmostEqual(b['Utility K'][-1],320,5)
        self.assertAlmostEqual(b['Duty W'][-1],1000*(320-b['Utility K'][0]),4)
