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
