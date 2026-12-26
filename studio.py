import tkinter as tk
from tkinter import ttk, messagebox, filedialog
import numpy as np
from scipy.integrate import solve_ivp
from pfrsizer import __version__
from gas import gas_state, EOS_NAMES,R
from types import SimpleNamespace
fields={'Fluid':['Ideal gas','Liquid'],'Mode':['Size','Rate'],'Track':'A','Target fraction':.8,'Length / limit (m)':100,'Diameter (m)':.1,'Feed (K)':300,'Pressure (bar)':1,'Liquid (L/s)':1}
fields.update({'Thermal':['Isothermal','Adiabatic','Fixed jacket','Cocurrent','Countercurrent'],'Utility inlet (K)':320,'U (W/m²/K)':100,'Utility capacity (W/K)':1000})
fields.update({'Tubes':1,'Friction':['Off','Darcy'],'Viscosity (Pa s)':.001,'Roughness (mm)':.01,'Density liquid (kg/m³)':1000,'Gas MW inlet (g/mol)':28})
fields["Fluid"]+=list(EOS_NAMES)
fields["Reaction heat"]=["Cp corrected","Constant ΔH"]
species='Name   mol/s   Cp at 298.15 (J/mol/K)   optional slope (J/mol/K²)   •   cubic gases require slope, Tc (K), Pc (bar), ω'
example='A 1 100\nB 0 100\nC 0 100'
kinetics='A -> B | 0.5 | 0 | -10000\nB -> C | 0.1 | 0 | 5000'

def check(ok,msg):
    if not ok: raise ValueError(msg)

def solve(d,feed,rx):
    rows=[s.split() for s in feed.splitlines() if s.strip()]
    names=[s[0] for s in rows]
    check(not set(names).intersection({"Step","Length m","Volume m3","Conversion","Duty W","T K","Utility K","P bar"}),"Choose species names distinct from results")
    check(len(names)==len(set(names)) and d['Track'] in names,'Check species names and tracked species')
    data=np.array([s[1:] for s in rows],float)
    check(data.shape[1] in (2,3,6),"Enter flow and Cp for every component. Use equal column counts.")
    f,cp=data[:,:2].T
    slope=data[:,2] if data.shape[1]>2 else np.zeros(len(f))
    i=names.index(d['Track'])
    check(np.isfinite(data).all() and min(f)>=0 and f[i]>0 and min(cp)>0,'Check flows and heat capacities')
    cubic=d['Fluid'] in EOS_NAMES
    if cubic:
        check(data.shape[1]==6,'Supply flow, Cp, slope, Tc, Pc and acentric factor')
        props=[SimpleNamespace(tc=t,pc=p,omega=w) for t,p,w in data[:,3:]]
        def state(f,t,p): return gas_state(d['Fluid'],t,p,f,props)
        def residual(f,t,p):return state(f,t,p).h_departure*f.sum()
    reactions=[]
    for line in rx.splitlines():
        if not line.strip(): continue
        eq,*args=line.split('|')
        a,e,h=map(float,args[:3])
        check(len(args) in (3,4),'Optional final field is equilibrium K at 298.15 K')
        K=float(args[3]) if len(args)==4 else None
        if K is not None:check(K>0,'Use positive equilibrium K')
        nu=np.zeros(len(f))
        left,right=eq.split('->')
        for side,sign in [(left,-1),(right,1)]:
            for term in side.split('+'):
                *coef,name=term.split()
                nu[names.index(name)]+=sign*(float(coef[0]) if coef else 1)
        check(min(nu)<0<max(nu) and a>0,'Check reaction and rate constant')
        reactions.append((nu,a,e,h,K))
    check(reactions,'Enter a reaction')
    L,D,T,P,q,x=[float(d[k]) for k in ('Length / limit (m)','Diameter (m)','Feed (K)','Pressure (bar)','Liquid (L/s)','Target fraction')]
    check(min(L,D,T,P,q)>0 and 0<x<1,'Use positive conditions and a target between zero and one')
    tubes=int(d["Tubes"])
    mu,eps,rho,mw=[float(d[k]) for k in ("Viscosity (Pa s)","Roughness (mm)","Density liquid (kg/m³)","Gas MW inlet (g/mol)")]
    check(min(tubes,mu,rho,mw)>0 and 0<=eps<1000*D,"Check tube and transport data")
    area=tubes*np.pi*D**2/4
    mode=d['Thermal']
    ta,u,cap=map(float,[d['Utility inlet (K)'],d['U (W/m²/K)'],d['Utility capacity (W/K)']])
    check(ta>0 and u>=0 and cap>0,'Check utility inputs')
    sign={'Cocurrent':1,'Countercurrent':-1}.get(mode,0)
    def ode(z,y):
        F=np.maximum(y[:len(f)],0)
        P,T,utility=y[-3:]
        check(P>0,"Pressure exhausted")
        check(min(T,utility)>0,'Invalid temperature')
        dt=T-298.15
        capacity=cp+slope*dt
        check(min(capacity)>0,'Cp outside range')
        flow=q/1000 if d['Fluid']=='Liquid' else F.sum()*R*T/(P*1e5)
        phi=np.ones_like(F)
        if cubic:
            gas=state(F,T,P)
            flow*=gas.z
            phi=gas.phi
        C=F/flow
        df=np.zeros_like(F)
        heat=0
        for nu,a,e,h,K in reactions:
            rate=a*np.exp(-e/R/T)*np.prod(C**np.maximum(-nu,0))*area
            if K is not None:
                # Standard-state K from integrated Gibbs-Helmholtz with linear Cp
                b=nu@slope
                c=nu@cp-298.15*b
                lnK=np.log(K)+((h-c*298.15-b*298.15**2/2)*(1/298.15-1/T)+c*np.log(T/298.15)+b*dt/2)/R
                standard=1000 if d['Fluid']=='Liquid' else 1e5/(R*T*(gas.z if cubic else 1))
                lnKc=lnK+nu.sum()*np.log(standard)-nu@np.log(phi)
                rate-=a*np.exp(-e/R/T-lnKc)*np.prod(C**np.maximum(nu,0))*area
            df+=nu*rate
            heat+=rate*(h if d.get('Reaction heat')=='Constant ΔH' else h+nu@(cp*dt+slope*dt**2/2))
        duty=heat if mode=='Isothermal' else 0 if mode=='Adiabatic' else u*tubes*np.pi*D*(utility-T)
        dp=0
        if d["Friction"]=="Darcy":
            density=rho if d["Fluid"]=="Liquid" else f.sum()*mw/1000/flow
            velocity=flow/area
            re=density*velocity*D/mu
            blend=np.clip((re-2300)/1700,0,1)
            factor=64/re if re<=2300 else (1-blend)*64/re+blend*.25/np.log10(eps/1000/D/3.7+5.74/re**.9)**2
            dp=-factor*density*velocity**2/(2*D*1e5)
        flux=F@capacity
        if cubic:
            step=1e-5/max(1,np.max(abs(df))/F.sum(),abs(dp)/P)
            heat+=(residual(F+df*step,T,P+step*dp)-gas.h_departure*F.sum())/step
            flux+=(residual(F,T+.001,P)-residual(F,T-.001,P))/.002
            check(flux>0,'Invalid heat capacity flux')
            if mode=='Isothermal': duty=heat
        return np.r_[df,duty,dp,(duty-heat)/flux,-sign*duty/cap]
    def stop(z,y): return y[i]-f[i]*(1-x)
    stop.terminal=True
    sizing=d['Mode']=='Size'
    def integrate(start):
        s=solve_ivp(ode,(0,L),np.r_[f,0.,P,T,start],events=stop if sizing else None,method='BDF',rtol=1e-8,atol=1e-10,dense_output=True,max_step=L/60)
        check(s.success,s.message)
        check(not sizing or s.status==1,'Target missed within length limit')
        return s
    if sign<0:
        from scipy.optimize import newton
        start=newton(lambda t:integrate(t).y[-1,-1]-ta,ta,x1=ta+.1,tol=1e-7)
        s=integrate(start)
        check(abs(s.y[-1,-1]-ta)<1e-4,'Coolant boundary failed')
    else: s=integrate(ta)
    z=np.linspace(0,s.t[-1],101)
    Y=s.sol(z)
    check(Y[:len(f)].min()>-1e-7,'Negative flow')
    return dict(zip(['Length m','Volume m3','Conversion','Duty W','P bar','T K','Utility K']+names,[z,z*area,1-Y[i]/f[i],Y[len(f)],Y[-3],Y[-2],Y[-1],*Y[:len(f)]]))

def scan(d,feed,rx,key,lo,hi,product,other):
    check(0<lo<hi,'Set increasing positive bounds')
    rows=[]
    for value in np.linspace(lo,hi,21):
        s=solve({**d,key:value},feed,rx)
        delta=lambda k:s[k][-1]-s[k][0]
        consumed=-delta(d['Track'])
        check(consumed>0,'Tracked species must be consumed')
        rows.append([value,s['Conversion'][-1],delta(product),delta(product)/consumed,delta(product)/delta(other) if abs(delta(other))>1e-12 else np.nan])
    arr=np.array(rows)
    return dict(zip([key,'Conversion','Net mol/s','Molar yield','Selectivity'],arr.T))

def launch(root):
    root.title('PFR Designer '+__version__)
    root.geometry('1040x740')
    tk.Label(root,text='PFR Designer     /     Tubular reactors',bg='#18384f',fg='white',font=('Segoe UI',17,'bold'),anchor='w',padx=20,pady=14).pack(fill='x')
    bar=ttk.Frame(root,padding=8);bar.pack(fill='x')
    tabs=ttk.Notebook(root);tabs.pack(fill='both',expand=True)
    def page(title):
        w=ttk.Frame(tabs,padding=14);tabs.add(w,text='  '+title+'  ');return w
    form=page('Setup')
    controls={}
    for j,(k,v) in enumerate(fields.items()):
        r,c=j%11,j//11*2
        ttk.Label(form,text=k).grid(row=r,column=c,padx=10,pady=7,sticky='w')
        var=controls[k]=tk.StringVar(value=v[0] if isinstance(v,list) else v)
        widget=ttk.Combobox(form,textvariable=var,values=v,state='readonly') if isinstance(v,list) else ttk.Entry(form,textvariable=var)
        widget.grid(row=r,column=c+1,sticky='ew')
    def editor(parent,title,value,height):
        ttk.Label(parent,text=title).pack(anchor='w',pady=6)
        w=tk.Text(parent,height=height,font=('Consolas',11),undo=True)
        w.pack(fill='x');w.insert('1.0',value);return w
    inputs=page('Feed & reactions')
    feed=editor(inputs,species,example,7)
    rx=editor(inputs,'Reaction | Arrhenius A (SI) | E (J/mol) | ΔH at 298.15 K (J/mol) | optional K° at 298.15 K    •    Elementary orders, concentrations in mol/m³',kinetics,6)
    results=page('Results')
    output=tk.Text(results,wrap='none',font=('Consolas',10))
    for axis in ['horizontal','vertical']:
        scroll=ttk.Scrollbar(results,orient=axis,command=output.xview if axis=='horizontal' else output.yview)
        scroll.pack(side='bottom' if axis=='horizontal' else 'right',fill='x' if axis=='horizontal' else 'y')
        output.configure(**{axis[0].replace('h','x').replace('v','y')+'scrollcommand':scroll.set})
    output.pack(fill='both',expand=True)
    def read():return {k:v.get() for k,v in controls.items()},feed.get('1.0','end'),rx.get('1.0','end')
    def show(res):
        output.delete('1.0','end')
        output.insert('end','Outlet\n'+'   '.join(f'{k} = {v[-1]:.6g}' for k,v in res.items())+'\n\n')
        output.insert('end',''.join(f'{k:>16}' for k in res)+'\n')
        for row in zip(*res.values()):output.insert('end',''.join(f'{a:16.7g}' for a in row)+'\n')
        current.clear()
        current.update(res)
        d,f,r=read()
        snapshot.clear()
        snapshot.update(d,Feed=f,Reactions=r)
        choice.configure(values=list(res)[1:])
        choice.set('Conversion')
        plot()
        tabs.select(results)
    import csv
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    graph=page('Plot')
    fig=Figure(figsize=(7,4),tight_layout=True)
    canvas=FigureCanvasTkAgg(fig,master=graph)
    choice=ttk.Combobox(graph,state='readonly')
    choice.pack()
    canvas.get_tk_widget().pack(fill='both',expand=True)
    current={}
    def plot(*_):
        fig.clear()
        ax=fig.add_subplot()
        x=next(iter(current))
        ax.plot(current[x],current[choice.get()],color='#137782')
        ax.set(xlabel=x,ylabel=choice.get())
        ax.grid(alpha=.2)
        canvas.draw()
    choice.bind('<<ComboboxSelected>>',plot)
    def export():
        if not current:return messagebox.showinfo('Report','Solve a case first')
        path=filedialog.asksaveasfilename(defaultextension='.csv')
        if path:
            with open(path,'w',newline='',encoding='utf-8-sig') as stream:
                w=csv.writer(stream)
                w.writerow(current)
                w.writerows(zip(*current.values()))
                w.writerow([])
                w.writerows(snapshot.items())
    snapshot={}
    ttk.Button(bar,text='Export CSV',command=export).pack(side='right',padx=8)
    analysis=page('Analysis')
    params=[]
    for label,default in [('Variable',[k for k,v in fields.items() if isinstance(v,(float,int)) and k!='Tubes']),('Minimum',280),('Maximum',400),('Product','B'),('Byproduct','C')]:
        ttk.Label(analysis,text=label).pack(anchor='w')
        v=tk.StringVar(value='Feed (K)' if isinstance(default,list) else default)
        params.append(v)
        w=ttk.Combobox(analysis,textvariable=v,values=default,state='readonly') if isinstance(default,list) else ttk.Entry(analysis,textvariable=v)
        w.pack(anchor='w',pady=4)
    def optimize():
        try:
            k,l,h,p,b=[v.get() for v in params]
            res=scan(*read(),k,float(l),float(h),p,b)
            show(res)
            snapshot.update(Product=p,Byproduct=b)
            best=np.argmax(res['Net mol/s'])
            output.insert('1.0',f'Highest net {p} production on grid at {k} = {res[k][best]:.6g}\nMolar yield per mole consumed. Selectivity = net {p} / net {b}. NaN means undefined.\n')
        except Exception as exc:messagebox.showerror('Analysis',str(exc))
    ttk.Button(analysis,text='Sweep 21 points and maximize net product flow',command=optimize).pack(anchor='w')
    def run():
        try: show(solve(*read()))
        except Exception as exc:messagebox.showerror('Check case',str(exc))
    def classic():
        from pfrsizer.gui import PFRSizerApp
        w=tk.Toplevel(root);w.app=PFRSizerApp(w)
    ttk.Button(bar,text='Solve reactor',command=run).pack(side='right')
    ttk.Button(bar,text='Classic gas calculator',command=classic).pack(side='left')
    import json
    from network import panel
    network,restore=panel(page('Flowsheet'),read,show,snapshot,output)
    def load(data):
        controls["Reaction heat"].set("Cp corrected")
        for k,v in data['settings'].items():controls[k].set(v)
        for w,key in [(feed,'feed'),(rx,'rx')]:
            w.delete('1.0','end');w.insert('1.0',data[key])
        restore(data)
        tabs.select(form)
    def project(save):
        try:
            if save:
                path=filedialog.asksaveasfilename(defaultextension='.json')
                if path:
                    d,f,r=read()
                    with open(path,'w',encoding='utf8') as stream:json.dump(dict(settings=d,feed=f,rx=r,**network()),stream,indent=2)
            else:
                path=filedialog.askopenfilename(filetypes=[('PFR projects','*.json')])
                if path:
                    with open(path,encoding='utf8') as stream:load(json.load(stream))
        except Exception as exc:messagebox.showerror('Project',str(exc))
    def fogler():
        d={k:v[0] if isinstance(v,list) else v for k,v in fields.items()}
        d.update({'Track':'Ethane','Feed (K)':1100,'Pressure (bar)':6.0795,'Diameter (m)':.3})
        e=82000*4.184
        load(dict(settings=d,feed='Ethane 193 100\nEthylene 0 70\nHydrogen 0 30',rx=f'Ethane -> Ethylene + Hydrogen | {.072*np.exp(e/R/1000)} | {e} | 0',banks=[[[1.,1.]]],recycle='0'))
        messagebox.showinfo('Fogler 5–3','Expected 2.28 m³ (2.29047 with SI inputs). Volume benchmark only. Thermal data are placeholders, ignore duty.')
    def butane_case():
        from fixtures import butane
        d,f,r=butane()
        load(dict(settings=d,feed=f,rx=r,banks=[[[1.,1.]]],recycle="0"))
        messagebox.showinfo("Fogler 11–3","A = n-butane, B = isobutane, I = isopentane. Expect 360.4 K and 2.493 m³ at 70%. See BENCHMARKS.md for comparison.")
    for label,action in [('Open',lambda:project(False)),('Save',lambda:project(True))]:
        ttk.Button(bar,text=label,command=action).pack(side='left',padx=3)
    from fixtures import case114,case121,case122,case125,case127
    examples=ttk.Menubutton(bar,text='Fogler examples')
    menu=tk.Menu(examples,tearoff=False)
    examples.configure(menu=menu)
    examples.pack(side='left',padx=5)
    def textbook(fn):
        d,f,r=fn()
        load(dict(settings=d,feed=f,rx=r,banks=[[[1.,1.]]],recycle='0'))
        messagebox.showinfo('Textbook inputs','See BENCHMARKS.md for assumptions. These cases use equivalent SI parameters to reproduce the worked equations.')
    menu.add_command(label='5–3   Ethane sizing',command=fogler)
    menu.add_command(label='11–3   Butane sizing',command=butane_case)
    for title,fn in [('11–4   Adiabatic equilibrium',case114),('12–1   Liquid cooling',case121),('12–2   Gas heat exchange',case122),('12–5   Parallel reactions',case125),('12–7   Complex reactions',case127)]:
        menu.add_command(label=title,command=lambda fn=fn:textbook(fn))
    return run
