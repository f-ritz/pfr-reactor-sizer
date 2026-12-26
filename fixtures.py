from studio import fields,np,R
def butane():
    d={k:v[0] if isinstance(v,list) else v for k,v in fields.items()}
    d.update(Fluid='Liquid',Thermal='Adiabatic',**{'Feed (K)':330,'Liquid (L/s)':146.7/3.6/9.3,'Target fraction':.7,'Diameter (m)':.3})
    k=31.1/3600*np.exp(65700/R/360)
    K=3.03*np.exp(6900/R*(1/298.15-1/333))
    return d,f'A {146.7/3.6} 141\nB 0 141\nI {16.3/3.6} 161',f'A -> B | {k} | 65700 | -6900 | {K}'
