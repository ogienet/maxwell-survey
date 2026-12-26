# 6,000 fake planets in the Kepler light: put into the light of a star, searched with the same program, and held against the same limits
# Taken from the record of the run. The ends of two lines, marked with "end written anew", were cut off in the copy of the record that we could read.
import os,sys,time,threading,numpy as np,pandas as pd,concurrent.futures as cf
B=os.path.abspath('.cache/marion/kep2')+os.sep; sys.path.insert(0,B); import k4_run as R; T=R.T; KM=R.KM; G=R.G
S=R.stars(); L=KM.Lib([B+'lc'+os.sep+x for x in 'abcd'],quiet=False); have=np.array([k for k in L.tid.tolist() if k in S.index]); print(len(have),'stars',flush=True)
rng=np.random.default_rng(20261225); n=6000; J=pd.DataFrame(dict(kid=rng.choice(have,n),P=np.exp(rng.uniform(np.log(.8),np.log(400),n)),rp=np.exp(rng.uniform(np.log(.5),np.log(3.),n)),b=rng.uniform(0,.9,n),u=rng.uniform(size=n)))
out=B+'out'+os.sep+'fake_kepler.csv'; rows=[]; lock=threading.Lock(); t0=time.time()
def one(x):
    kid,P,rp,b,u=int(x.kid),float(x.P),float(x.rp),float(x.b),float(x.u); s=S.loc[kid]; Rs,Ms=float(s.R),float(s.M); a=4.2083*Ms**(1/3)*P**(2/3)/Rs; q=rp*T.RE/Rs; dur=P/np.pi*np.arcsin(min(1.,np.sqrt(max((1+q)**2-b*b,0))/a))
    r=dict(kid=kid,P=P,rp=rp,b=b,durh=dur*24,ntr=0,found=False,strict=False)   # end written anew
    try:
        p,_=L.pieces(kid); st=KM.Star(p,Rs,Ms) if p else None
        if st is None or not st.nch or st.ngood<800: r['err']='no light'; raise StopIteration
        t_=min(z[0] for z in p); T0=t_+u*P; r['T0']=T0; f=T.fake(P,T0,rp,b,Rs,Ms); c,N,D,ch=T.nbs.events(*st.a(),KM.DT,P,T0,dur); r['ntr']=int((D>.5*np.max(D)).sum()) if len(D) and np.max(D)>0 else 0
        if r['ntr']>=3:
            st=KM.Star(p,Rs,Ms,inject=f); z0=st.stats(P,T0,dur); r['S_true']=float(z0['S']/st.beta(dur)) if z0 else np.nan; rec,lone,_,rot=T.process3(st,G.search,pmin=.5,pmax=500.,maxround=8); r['nrot']=len(rot); r['nlone']=len(lone)
            for z in rec:
                dt=abs((z['T0']-T0+P/2)%P-P/2)
                if abs(z['P']/P-1)<.002+dur/1400 and dt<.6*dur+.02:
                    eS=z['S']/z['beta']; a_=4.2083*Ms**(1/3)*z['P']**(2/3)/Rs; T14=24*z['P']/np.pi*np.arcsin(min(1.,(1+z['Rp']*.009168/Rs)/a_)); fd=z['dur']*24/T14
                    ok=eS>=7 and z['S1']/z['beta']>=.6*eS and z['smax']<.55*z['S'] and z['ntr']>=3 and z['chi']<1.6 and z['Rp']<8 and .35<=fd<=1.35 and len(rot)==0 and len(lone)<=1 and abs(z.get('oe',0))<3 and z['P']>.8 and z.get('S2',0)<.3*z['S']
                    r['found']=True; r['S']=eS; r['strict']=bool(r['strict'] or ok)   # end written anew
    except StopIteration: pass
    except Exception as e: r['err']=repr(e)[:100]
    with lock:
        rows.append(r)
        if len(rows)%500==0: pd.DataFrame(rows).to_csv(out,index=False); print(len(rows),round(time.time()-t0),'s',flush=True)
with cf.ThreadPoolExecutor(10) as ex: list(ex.map(one,J.itertuples()))
F=pd.DataFrame(rows); F.to_csv(out,index=False); print('done',len(F),round(time.time()-t0),'s','errors',F.get('err',pd.Series(dtype=str)).notna().sum(),flush=True)
F=F[F.ntr>=3] if 'err' not in F else F[(F.ntr>=3)&F.err.isna()]
print('with three transits or more',len(F),'found',F.found.mean().round(3),'pass all cuts',F.strict.mean().round(3)); pb=[.8,3,10,30,100,400]; rb=[.5,.7,1.,1.4,2.,3.]
for nm in ('found','strict'): print(nm); print(F.pivot_table(index=pd.cut(F.rp,rb),columns=pd.cut(F.P,pb),values=nm,aggfunc='mean',observed=False).round(2).to_string())
print(F.pivot_table(index=pd.cut(F.rp,rb),columns=pd.cut(F.P,pb),values='strict',aggfunc='size',observed=False).to_string())
