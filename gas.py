"""Single vapor-phase cubic EOS with classical quadratic mixing, kij=0.
R in J/mol/K, pressure input bar. H departure in J/mol at same T,P.
"""
from dataclasses import dataclass
import numpy as np

R=8.314462618
EOS_NAMES=("Peng–Robinson","Soave–Redlich–Kwong")
@dataclass(frozen=True)
class GasState:
    z: float
    h_departure: float
    roots: tuple
    phi: np.ndarray

def gas_state(eos,temperature,pressure,flows,species):
    f=np.maximum(np.asarray(flows,float),0)
    if f.sum()<=0 or temperature<=0 or pressure<=0:
        raise ValueError("Positive gas flow, temperature and pressure required.")
    y=f/f.sum()
    tc=np.array([s.tc for s in species]); pc=np.array([s.pc for s in species])*1e5
    omega=np.array([s.omega for s in species])
    if not np.all(np.isfinite(np.r_[tc,pc,omega])) or np.any(tc<=0) or np.any(pc<=0):
        raise ValueError("Cubic gases require Tc (K), Pc (bar), and acentric factor for all species.")
    t=temperature; p=pressure*1e5
    if eos==EOS_NAMES[0]:
        kappa=.37464+1.54226*omega-.26992*omega**2
        ca,cb=.45724,.07780; u,w=2.,-1.
    elif eos==EOS_NAMES[1]:
        kappa=.480+1.574*omega-.176*omega**2
        ca,cb=.42748,.08664; u,w=1.,0.
    else: raise ValueError("Unknown cubic gas model.")
    sqrttr=np.sqrt(t/tc); g=1+kappa*(1-sqrttr)
    if np.any(g<=0): raise ValueError("Cubic alpha function outside supported range.")
    ai0=ca*R**2*tc**2/pc
    sqrtai=np.sqrt(ai0)*g
    dsqrtai=-np.sqrt(ai0)*kappa/(2*tc*sqrttr)
    weighted=float(y@sqrtai); a=weighted**2
    da=2*weighted*float(y@dsqrtai)
    b=float(y@(cb*R*tc/pc))
    A=a*p/(R*t)**2; B=b*p/(R*t)
    # Z polynomial from P=RT/(v-b)-a/(v^2+ubv+wb^2).
    coeff=[1.,(u-1)*B-1.,A+w*B*B-u*B-u*B*B,-A*B-w*B*B-w*B**3]
    roots=np.roots(coeff)
    real=tuple(sorted(float(z.real) for z in roots if abs(z.imag)<1e-7 and z.real>B))
    if not real: raise ValueError("No admissible cubic vapor root.")
    z=real[-1]
    d=np.sqrt(u*u-4*w)
    logterm=np.log1p(d*B/(z+(u-d)*B/2))
    departure=R*t*(z-1)+(t*da-a)/(b*d)*logterm
    ratio=cb*R*tc/pc/b
    logphi=ratio*(z-1)-np.log(z-B)-A/(B*d)*(2*sqrtai/weighted-ratio)*logterm
    return GasState(z,float(departure),real,np.exp(logphi))
