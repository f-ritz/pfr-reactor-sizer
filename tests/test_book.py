import unittest
from fixtures import case114,case121,case122,case125,case127
from studio import solve

class Fogler(unittest.TestCase):
    def compare(self,case,**targets):
        res=solve(*case())
        for key,(target,tolerance) in targets.items():
            self.assertAlmostEqual(res[key][-1],target,delta=tolerance)
    def test_114_graph(self):
        self.compare(case114,Conversion=(.49,.01),**{'T K':(572,2)})
    def test_121a(self):
        self.compare(case121,Conversion=(.7185996,.00002),**{'T K':(336.7102,.001),'Utility K':(335.6949,.001)})
    def test_122c(self):
        self.compare(case122,Conversion=(.456201,.000001),**{'T K':(984.8171,.001),'Utility K':(996.215,.001)})
    def test_125(self):
        self.compare(case125,B=(55.04326,.0001),C=(22.47837,.0001),**{'T K':(722.0882,.001)})
    def test_127(self):
        self.compare(case127,C=(4.592674/60,1e-7),D=(.003648/60,1e-7),**{'T K':(524.395,.001)})
