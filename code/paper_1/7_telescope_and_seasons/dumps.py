# The moments when Kepler unloaded its reaction wheels (from the quality flags), and every single dip of each candidate in our own light
import sys,json,time; sys.path[:0]=['/home/claude/marion/kep/code','/home/claude/marion/kep2/code']
import numpy as np,pandas as pd,kepvet as V,ownnoise as O
C=pd.read_csv('/home/claude/marion/maxwell/candidates17.csv'); K=O.K; out=[]
for r in C.itertuples():
    f9=f'{r.kic:09d}'; D=[]
    for u in V.keys(f9):
        x=V.load(u)
        if x is None: continue
        t=x['t']; q=x['q'].astype(int); fl=np.nonzero((q&32)>0)[0]
        for i in fl:                                   # the moment itself often has no time stamp: take the middle of its neighbours
            a=t[max(i-2,0):i+3]; a=a[np.isfinite(a)]
            if len(a): D.append((float(np.median(a)),int(x['quarter'])))
    D=np.array(sorted(D)); td=D[:,0] if len(D) else np.array([])
    L=O.light(r.kic); du=r.T14/24
    kn=K[(K.kepid==r.kic)&K.kind.isin(['confirmed','candidate','eclipsing_binary','false_positive'])&K['dur'].notna()&K.T0.notna()]
    sig=[(float(a.P),float(a.T0),max(float(a.dur),1.)/24) for a in kn.itertuples()]; bk=O.mask(L,sig) if sig else None
    ev=O.events(L,r.P,r.T0,du,1.,bk); s=O.comb(ev)
    out.append(dict(name=r.name,kic=int(r.kic),P=r.P,T0=r.T0,du=du,dumps=td.tolist(),ev=[list(map(float,e)) for e in ev]))
    print(r.name,'T14 h',round(r.T14,2),'|',len(td),'dumps, median step',round(float(np.median(np.diff(td))),3) if len(td)>2 else None,'d |',len(ev),'dips, strength',round(s[0],2),'depth ppm',round(s[1]*1e6,1),flush=True)
json.dump(out,open('/home/claude/marion/maxwell/dumps.json','w')); print('DONE')
