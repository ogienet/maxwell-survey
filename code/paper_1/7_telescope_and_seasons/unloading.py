# Can the unloading of the reaction wheels (every 2.98 days) make the dips of the candidates?
# 1. The average depth of the light of each star at every distance from an unloading, and what this adds to the dips of the candidate.
# 2. How often a random starting time brings as many dips near an unloading as the candidate has.
import sys,json,time as _t; sys.path[:0]=['/home/claude/marion/kep/code','/home/claude/marion/kep2/code']
import numpy as np,pandas as pd,ownnoise as O
C11=pd.read_csv('/home/claude/marion/maxwell/candidates11.csv'); DJ=json.load(open('/home/claude/marion/maxwell/dumps.json')); KN=pd.read_csv('/home/claude/marion/kep2/data/kep_known2.csv')
def at_times(L,tcs,du,bad=None,sign=1.):
    """depth of the light at given moments, measured like a dip (same windows as ownnoise.events)"""
    ev=[]; h=max(.4*du,.0103); lo=.62*du+.0205; w=max(2*du,.3)
    for qi,(q,t,y) in enumerate(L):
        y=sign*(y-1); b=None if bad is None else bad[qi]
        for c,tc in enumerate(tcs):
            if tc<t[0] or tc>t[-1]: continue
            i0,i1=np.searchsorted(t,(tc-lo-w,tc+lo+w)); x=t[i0:i1]-tc; z=y[i0:i1]
            if b is not None:
                if b[i0:i1][np.abs(x)<h].any(): continue
                m=~b[i0:i1]; x=x[m]; z=z[m]
            i=np.abs(x)<h; l=(x<-lo)&(x>-lo-w); r_=(x>lo)&(x<lo+w)
            if i.sum()<1 or l.sum()<4 or r_.sum()<4: continue
            o=l|r_; X=x[o]; Z=z[o]; mx=X.mean(); mz=Z.mean(); sxx=((X-mx)**2).sum(); s=((X-mx)*(Z-mz)).sum()/sxx; re_=Z-mz-s*(X-mx); n=o.sum(); sg=np.sqrt((re_**2).sum()/n)*np.sqrt(1/i.sum()+1/n); ev.append((c,float(tc),float((mz+s*(x[i]-mx)-z[i]).mean()),float(sg),int(q)))
    return ev
# ---------- 1
rows=[]; t0_=_t.time(); cyc=2.983301*24
for r in C11.itertuples():
    L=O.light(r.kic); dq=np.sort(np.array([x for x in DJ if x['kic']==r.kic][0]['dumps'])); k=KN[(KN.kepid==r.kic)&KN.kind.isin(['confirmed','candidate'])]; sig0=[(float(a_.P),float(a_.T0),max(float(a_.dur),1.)/24) for a_ in k.itertuples()]; bad=O.mask(L,sig0+[(r.P,r.T0,r.T14/24)]); bad0=O.mask(L,sig0) if sig0 else None
    lags=np.arange(-36,36,2.)+1; prof=[]
    for tau in lags:
        c_=O.comb(at_times(L,dq+tau/24,r.T14/24,bad)); d=c_[1]*1e6 if c_[3]>=3 else np.nan; prof.append((d,abs(d/c_[0]) if c_[0] not in (0,None) and d==d and c_[0]!=0 else np.nan))
    prof=np.array(prof); ev=O.events(L,r.P,r.T0,r.T14/24,1.,bad0); te=np.array([e[1] for e in ev]); d_e=np.array([e[2] for e in ev])*1e6; s_e=np.array([e[3] for e in ev])*1e6; j=np.argmin(np.abs(te[:,None]-dq[None,:]),1); lag=(te-dq[j])*24; b_=np.clip(((lag+36)//2).astype(int),0,len(lags)-1); w=1/s_e**2; pv=np.nan_to_num(prof[b_,0]); pe_=np.nan_to_num(prof[b_,1])
    D_=(w*d_e).sum()/w.sum(); C_=(w*pv).sum()/w.sum(); wb=np.array([w[b_==q].sum() for q in range(len(lags))])/w.sum(); eC=np.sqrt(np.nansum((wb*prof[:,1])**2)); S0=D_*np.sqrt(w.sum()); rows.append(dict(name=r.name,star_kic=r.kic,depth_in_our_light_ppm=round(D_,1),share_of_the_unloading_ppm=round(C_,1),error_ppm=round(eC,1),largest_shift_ppm=round(np.nanmax(np.abs(prof[:,0])),0),chi2=round(np.nansum((prof[:,0]/prof[:,1])**2),0),strength=round(S0,2),strength_after_correction=round((D_-C_)*np.sqrt(w.sum()),2))); print(rows[-1],round(_t.time()-t0_),'s',flush=True)
UN=pd.DataFrame(rows); print(UN.to_string())
# ---------- 2
CH={}; t0_=_t.time()
for r in C11.itertuples():
    L=O.light(r.kic); dq=np.sort(np.array([x for x in DJ if x['kic']==r.kic][0]['dumps'])); k=KN[(KN.kepid==r.kic)&KN.kind.isin(['confirmed','candidate'])]; sig0=[(float(a_.P),float(a_.T0),max(float(a_.dur),1.)/24) for a_ in k.itertuples()]; bad0=O.mask(L,sig0) if sig0 else None
    sh=lambda ev: float((np.abs(np.array([e[1] for e in ev])[:,None]-dq[None,:]).min(1)<.25).mean())
    s0_=sh(O.events(L,r.P,r.T0,r.T14/24,1.,bad0)); rng=np.random.default_rng(int(r.kic)); n_=2000 if r.P>5 else 500; v=np.array([sh(O.events(L,r.P,r.T0+rng.uniform(0,r.P),r.T14/24,1.,bad0)) for _ in range(n_)]); CH[int(r.kic)]=(round(s0_,3),round(float(v.mean()),3),round(float((v>=s0_-1e-9).mean()),4),n_); print(r.name,CH[int(r.kic)],round(_t.time()-t0_),'s',flush=True)
