import numpy as np
from studio import solve,check

def cascade(d,feed,rx,banks,recycle):
    check(d['Thermal']=='Isothermal' and d['Friction']=='Off','Use isothermal operation and turn friction off for networks')
    check(banks and 0<=recycle<1,'Add a bank and use recycle from 0 to below 1')
    rows=[s.split() for s in feed.splitlines() if s.strip()]
    names=[r[0] for r in rows]
    fresh=np.array([float(r[1]) for r in rows])
    inlet=fresh/(1-recycle)
    for _ in range(150):
        flow=inlet.copy()
        history=[flow]
        duty=[0.]
        volume=[0.]
        for bank in banks:
            check(bank and abs(sum(a for a,l in bank)-1)<1e-8,'Branch fractions must total one')
            mixed=np.zeros_like(flow)
            heat=vol=0.
            for split,length in bank:
                check(0<split<=1 and length>0,'Enter positive splits and lengths')
                stream='\n'.join(' '.join([r[0],str(v*split),*r[2:]]) for r,v in zip(rows,flow))
                cfg={**d,'Mode':'Rate','Length / limit (m)':length,'Liquid (L/s)':float(d['Liquid (L/s)'])*split/(1-recycle)}
                s=solve(cfg,stream,rx)
                mixed+=np.array([s[n][-1] for n in names])
                heat+=s['Duty W'][-1]
                vol+=s['Volume m3'][-1]
            flow=mixed
            history.append(flow)
            duty.append(duty[-1]+heat)
            volume.append(volume[-1]+vol)
        new=fresh+recycle*flow
        if np.allclose(new,inlet,rtol=1e-8,atol=1e-10):break
        inlet=new
    else:raise ValueError('Recycle failed to converge after 150 iterations')
    i=names.index(d['Track'])
    ext=np.vstack([fresh,*history,flow*(1-recycle)])
    return {'Step':np.arange(len(ext)),'Conversion':1-ext[:,i]/fresh[i],'Volume m3':[0,*volume,volume[-1]],'Duty W':[0,*duty,duty[-1]],**dict(zip(names,ext.T))}

def panel(parent,read,show,snapshot,output):
    import tkinter as tk
    from tkinter import ttk,messagebox,simpledialog
    banks=[[[1.,1.]]]
    row=ttk.Frame(parent);row.pack(fill='x')
    ttk.Label(row,text='Fraction of outlet recycled').pack(side='left')
    recycle=tk.StringVar(value='0')
    ttk.Entry(row,textvariable=recycle,width=8).pack(side='left')
    ttk.Label(parent,text='Each bank uses the Setup diameter and tube count per branch. Click a bank to edit flow fractions and lengths.').pack(anchor='w',pady=10)
    canvas=tk.Canvas(parent,bg='#edf5f7',height=320)
    sc=ttk.Scrollbar(parent,orient='horizontal',command=canvas.xview)
    canvas.config(xscrollcommand=sc.set)
    canvas.pack(fill='x');sc.pack(fill='x')
    def edit(i):
        value=simpledialog.askstring('Edit bank','One fraction and length (m) per branch, separated by commas.\nExample    0.4 2, 0.6 3',initialvalue=', '.join(f'{a:g} {l:g}' for a,l in banks[i]))
        if not value:return
        try:
            items=[list(map(float,x.split())) for x in value.split(',')]
            check(all(len(x)==2 and min(x)>0 for x in items) and abs(sum(x[0] for x in items)-1)<1e-8,'Positive pairs required. Fractions must total 1.')
            banks[i]=items
            draw()
        except Exception as exc:messagebox.showerror('Bank',str(exc))
    def draw():
        canvas.delete('all')
        canvas.create_text(40,145,text='Feed')
        for i,bank in enumerate(banks):
            x=145+i*175
            canvas.create_line(x-85,145,x-65,145,arrow='last')
            tag='b'+str(i)
            canvas.create_rectangle(x-65,30,x+65,260,fill='white',outline='#18384f',tags=tag)
            canvas.create_text(x,50,text=f'Bank {i+1}',tags=tag)
            for j,(a,l) in enumerate(bank):
                y=70+175*(j+.5)/len(bank)
                canvas.create_line(x-53,145,x-53,y,x+53,y,x+53,145,fill='#187d83',width=3,tags=tag)
                canvas.create_text(x,y-10,text=f'{a:.1%}   {l:g} m',tags=tag)
            canvas.tag_bind(tag,'<Button-1>',lambda e,i=i:edit(i))
        canvas.create_line(x+65,145,x+110,145,arrow='last')
        canvas.create_text(x+140,145,text='Product')
        if recycle.get() not in ('0','0.0'):
            canvas.create_line(x+85,145,x+85,290,70,290,70,145,arrow='last',fill='#187d83',width=2)
        canvas.configure(scrollregion=canvas.bbox('all'))
    def run():
        try:
            show(cascade(*read(),banks,float(recycle.get())))
            snapshot.update(Banks=str(banks),Recycle=recycle.get())
            output.insert('1.0','Steps show fresh feed, mixed inlet, each bank outlet, then net product. Conversion uses fresh feed as basis.\n')
        except Exception as exc:messagebox.showerror('Flowsheet',str(exc))
    for label,fn in [('Add series bank',lambda:(banks.append([[1.,1.]]),draw())),('Remove last',lambda:len(banks)>1 and (banks.pop(),draw())),('Solve flowsheet',run)]:
        ttk.Button(row,text=label,command=fn).pack(side='right')
    recycle.trace_add('write',lambda *_:draw())
    draw()
    def restore(data):
        banks[:]=data['banks']
        recycle.set(data['recycle'])
        draw()
    return lambda:dict(banks=banks,recycle=recycle.get()),restore
