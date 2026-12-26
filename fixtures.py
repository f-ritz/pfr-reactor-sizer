from studio import fields,np,R
def butane():
    d={k:v[0] if isinstance(v,list) else v for k,v in fields.items()}
    d.update(Fluid='Liquid',Thermal='Adiabatic',**{'Feed (K)':330,'Liquid (L/s)':146.7/3.6/9.3,'Target fraction':.7,'Diameter (m)':.3})
    k=31.1/3600*np.exp(65700/R/360)
    K=3.03*np.exp(6900/R*(1/298.15-1/333))
    return d,f'A {146.7/3.6} 141\nB 0 141\nI {16.3/3.6} 161',f'A -> B | {k} | 65700 | -6900 | {K}'

def case114():
    d={k:v[0] if isinstance(v,list) else v for k,v in fields.items()}
    d["Mode"]="Rate"
    d.update(Mode='Rate',Thermal='Adiabatic',Fluid='Liquid',**{'Feed (K)':480,'Diameter (m)':1,'Length / limit (m)':100})
    E=10000/1.987
    return d,'A 1 104.6\nB 0 104.6\nI 1 209.2',f'A -> B | {3.5e-5/60*np.exp(E/298)} | {E*R} | -58576 | {75000*np.exp(58576/R*(1/298.15-1/298))}'

def case121():
    d={k:v[0] if isinstance(v,list) else v for k,v in fields.items()}
    d["Mode"]="Rate"
    d.update(Fluid='Liquid',Mode='Rate',Thermal='Cocurrent',**{'Feed (K)':305,'Liquid (L/s)':14.67/3.6/1.86,'Diameter (m)':1,'Length / limit (m)':20/np.pi,'Utility inlet (K)':315,'U (W/m²/K)':5000/3.6/4,'Utility capacity (W/K)':14000/3.6})
    k=31.1/3600*np.exp(7906/360)
    K=3.03*np.exp(34500/8.314*(1/298.15-1/333))
    return d,f'A {14.67/3.6} 159\nB 0 159',f'A -> B | {k} | {7906*R} | -34500 | {K}'

def case122():
    d={k:v[0] if isinstance(v,list) else v for k,v in fields.items()}
    d["Mode"]="Rate"
    d.update(Mode='Rate',Thermal='Cocurrent',**{'Feed (K)':1035,'Pressure (bar)':18.8*R*1035/1e5,'Diameter (m)':.1,'Length / limit (m)':.4/np.pi,'Utility inlet (K)':1250,'U (W/m²/K)':16500*.1/4,'Utility capacity (W/K)':.111*34.5})
    return d,'A .0376 163\nB 0 77\nC 0 77',f'A -> B + C | {3.58*np.exp(34222/1035)} | {34222*R} | 80768.65'

def case125():
    d={k:v[0] if isinstance(v,list) else v for k,v in fields.items()}
    d["Mode"]="Rate"
    d.update(Fluid='Ideal gas',Thermal='Fixed jacket',**{'Feed (K)':423,'Pressure (bar)':100*R*423/1e5,'Diameter (m)':.1,'Length / limit (m)':.4/np.pi,'Utility inlet (K)':373,'U (W/m²/K)':4000*1000*.1/4})
    return d,'A 100 90\nB 0 90\nC 0 180',f'A -> B | {10*np.exp(4000/300)} | {4000*R} | -20000\n2 A -> C | {.000045*np.exp(9000/300)} | {9000*R} | -120000'

def case127():
    d={k:v[0] if isinstance(v,list) else v for k,v in fields.items()}
    d["Mode"]="Rate"
    d.update(Thermal='Cocurrent',**{'Feed (K)':300,'Pressure (bar)':200*R*300/1e5,'Length / limit (m)':4/np.pi,'Utility inlet (K)':325,'U (W/m²/K)':80*4184/60*.1/4,'Utility capacity (W/K)':500*4.184/60})
    d['Reaction heat']='Constant ΔH'
    e1,e2=8000/1.987,12000/1.987
    return d,f'A {5/60} 41.84\nB {10/60} 50.208\nC 0 58.576\nD 0 66.944',f'A + 2 B -> C | {40e-6/60*np.exp(e1/300)} | {e1*R} | -125520\n2 A + 3 C -> D | {2e-12/180*np.exp(e2/300)} | {e2*R} | -83680'
