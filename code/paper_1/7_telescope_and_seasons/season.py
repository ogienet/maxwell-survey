# The dips of the four seasons (four detectors), and those near and far from wheel unloading, compared with false clocks in the light of the same star. Use: season.py part n_parts
import sys,json,time; sys.path[:0]=['/home/claude/marion/kep/code','/home/claude/marion/kep2/code']
import numpy as np,pandas as pd,ownnoise as O
D=json.load(open('/home/claude/marion/maxwell/dumps.json')); K=O.K; p,n=int(sys.argv[1]),int(sys.argv[2]); out=[]
def cb(d,s): w=1/s**2; return (w*d).sum()/w.sum(),1/np.sqrt(w.sum())
def stat(ev,td):
    d=np.array([e[2] for e in ev]); s=np.array([e[3] for e in ev]); g=(np.abs(d)<.05)&(s>0)&(s<.05); d,s=d[g],s[g]; t=np.array([e[1] for e in ev])[g]; q=np.array([int(e[4]) for e in ev])[g]%4
    a=[cb(d[q==j],s[q==j]) for j in range(4) if (q==j).sum()>=2]; w=np.array([1/x[1]**2 for x in a]); v=np.array([x[0] for x in a]); m=(w*v).sum()/w.sum(); chi=(w*(v-m)**2).sum()
    i=np.searchsorted(td,t); h=np.minimum(np.abs(t-td[np.clip(i-1,0,len(td)-1)]),np.abs(td[np.clip(i,0,len(td)-1)]-t))*24; N=h<6
    nf=np.nan if N.sum()<2 or (~N).sum()<2 else (cb(d[N],s[N])[0]-cb(d[~N],s[~N])[0])/np.hypot(cb(d[N],s[N])[1],cb(d[~N],s[~N])[1])
    fa=cb(d[~N],s[~N]); al=cb(d,s); return al[0]/al[1],chi,nf,fa[0]/fa[1],float(N.mean())
for i,o in enumerate(D):
    if i%n!=p: continue
    t0=time.time(); L=O.light(o['kic']); td=np.array(o['dumps']); du=o['du']; kn=K[(K.kepid==o['kic'])&K.kind.isin(['confirmed','candidate','eclipsing_binary','false_positive'])&K['dur'].notna()&K.T0.notna()]
    sig=[(float(a.P),float(a.T0),max(float(a.dur),1.)/24) for a in kn.itertuples()]+[(o['P'],o['T0'],du)]; bad=O.mask(L,sig); rng=np.random.default_rng(o['kic']); R=[]
    real=stat(o['ev'],td); nd=1000 if o['P']>5 else 400
    while len(R)<nd:
        P=o['P']*(1+rng.uniform(-.12,.12)); ev=O.events(L,P,o['T0']+rng.uniform(0,P),du,1.,bad)
        if len(ev)>=max(4,.4*len(o['ev'])): R.append(stat(ev,td))
    R=np.array(R); r=dict(name=o['name'],draws=nd,strength_formal=real[0],own_sd=float(R[:,0].std()),strength_own=real[0]/float(R[:,0].std()),season_chi2=real[1],p_season=float((R[:,1]>=real[1]).mean()),near_far=real[2],near_far_own=real[2]/float(np.nanstd(R[:,2])),p_near_far=float((np.abs(R[:,2])>=abs(real[2])).mean()),far_formal=real[3],far_own=real[3]/float(R[:,3].std()),share_near=real[4],share_chance=float(R[:,4].mean()),share_sd=float(R[:,4].std()))
    out.append(r); json.dump(out,open(f'/home/claude/marion/maxwell/season.{p}.json','w')); print({k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()},round(time.time()-t0),'s',flush=True)
print('DONE')
