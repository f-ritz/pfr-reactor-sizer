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
    def test_tubes(self):
        self.d.update(Fluid='Liquid',Mode='Rate',Friction='Darcy',Tubes=2,**{'Viscosity (Pa s)':.1,'Length / limit (m)':1})
        b=solve(self.d,example,kinetics)
        self.assertAlmostEqual(b['P bar'][-1],1-128*.1*.0005/np.pi/.1**4/1e5,8)
        self.assertAlmostEqual(b['Volume m3'][-1],np.pi*.005)
    def test_real(self):
        for model in EOS_NAMES:
            self.d.update(Fluid=model,Mode='Rate',**{'Length / limit (m)':5})
            s=solve(self.d,'A 1 100 0 190.56 45.99 .011\nB 0 100 0 190.56 45.99 .011','A -> B | 10 | 0 | 0 | 3')
            self.assertAlmostEqual(s['Conversion'][-1],.75,5)
            self.assertAlmostEqual(s['Duty W'][-1],0,3)
    def test_scan(self):
        a=scan(self.d,example,kinetics,'Feed (K)',290,310,'B','C')
        self.assertEqual(len(a['Molar yield']),21)
        np.testing.assert_allclose(a['Molar yield'],a['Net mol/s']/.8)
    def test_network(self):
        from network import cascade
        self.d.update(Fluid='Liquid')
        b=cascade(self.d,example,kinetics,[[[.5,.1],[.5,.1]],[[1,.1]]],.2)
        decay=np.exp(-.5*.3*np.pi*.1**2/4/.001*.8)
        self.assertAlmostEqual(b['A'][-1],.8*decay/(1-.2*decay),6)
        self.assertAlmostEqual(sum(b[k][-1] for k in 'ABC'),1,6)
    def test_fogler113(self):
        from fixtures import butane
        from scipy.integrate import quad
        d,f,r=butane()
        def integrand(x):
            t=330+6900*x/(141+161/9)
            k=31.1*np.exp(65700/R*(1/360-1/t))
            K=3.03*np.exp(6900/R*(1/t-1/333))
            return 146.7/(9.3*k*(1-x-x/K))
        s=solve(d,f,r)
        self.assertAlmostEqual(s['T K'][-1],360,delta=.5)
        self.assertAlmostEqual(s['Volume m3'][-1],quad(integrand,0,.7)[0],5)
        d['Target fraction']=.4
        v=solve(d,f,r)['Volume m3'][-1]
        self.assertAlmostEqual(v,1.15,delta=.025)
