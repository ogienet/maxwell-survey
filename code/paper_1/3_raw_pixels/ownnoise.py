# Kepler field: how strong is a dip compared with the star's own noise? raw pixels, sum over the aperture of every quarter
# every draw takes another year (within 12%) and another phase, leaves out the dips of the signal itself and of all listed signals of the star, and is measured like the real one
# use: ownnoise.py list.csv out.json part of draws   (list: kepid,P,T0,durh,sign)
import sys,json,time,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/kep/code'); import kepvet as V
W='/home/claude/marion/kep2/'; K=pd.read_csv(W+'data/kep_known2.csv')
def light(k):
    out=[]
    for u in V.keys(f'{k:09d}'):
        r=V.load(u)
        if r is None: continue
        t,F,ap=r['t'],r['F'],r['ap']; g=np.isfinite(t)&((r['q']&~(1<<7|1<<11|1<<13|1<<9))==0)&np.isfinite(F[:,ap]).all(1)
        if g.sum()<200: continue
        y=F[g][:,ap].sum(1); out.append((r['quarter'],t[g],y/np.median(y)))
    return sorted(out,key=lambda x:x[1][0])
def events(L,P,T0,du,sign=1.,bad=None):
    """depth and error of every single dip against a straight line through the light on both sides (as in kepvet.quarter)"""
    ev=[]; h=max(.4*du,.0103); lo=.62*du+.0205; w=max(2*du,.3)
    for qi,(q,t,y) in enumerate(L):
        y=sign*(y-1); b=None if bad is None else bad[qi]
        for c in np.arange(np.ceil((t[0]-T0)/P),np.floor((t[-1]-T0)/P)+1):
            tc=T0+c*P; i0,i1=np.searchsorted(t,(tc-lo-w,tc+lo+w)); x=t[i0:i1]-tc; z=y[i0:i1]
            if b is not None:
                if b[i0:i1][np.abs(x)<h].any(): continue
                m=~b[i0:i1]; x=x[m]; z=z[m]
            i=np.abs(x)<h; l=(x<-lo)&(x>-lo-w); r=(x>lo)&(x<lo+w)
            if i.sum()<1 or l.sum()<4 or r.sum()<4: continue
            o=l|r; X=x[o]; Z=z[o]; mx=X.mean(); mz=Z.mean(); sxx=((X-mx)**2).sum(); s=((X-mx)*(Z-mz)).sum()/sxx; res=Z-mz-s*(X-mx); n=o.sum(); sg=np.sqrt((res**2).sum()/n)*np.sqrt(1/i.sum()+1/n)   # same error as the first program
            ev.append((int(c),float(tc),float((mz+s*(x[i]-mx)-z[i]).mean()),float(sg),int(q)))
    return ev
def comb(e,lim=.05):
    if not len(e): return 0.,np.nan,np.nan,0
    d=np.array([a[2] for a in e]); s=np.array([a[3] for a in e]); g=(np.abs(d)<lim)&(s<lim)&(s>0); d,s=d[g],s[g]
    if len(d)<3: return 0.,np.nan,np.nan,len(d)
    w=1/s**2; D=(w*d).sum()/w.sum(); return D*np.sqrt(w.sum()),D,((d-D)**2*w).sum()/max(len(d)-1,1),len(d)
def mask(L,sig):
    out=[]
    for q,t,y in L:
        b=np.zeros(len(t),bool)
        for P,T0,du in sig: b|=np.abs((t-T0+P/2)%P-P/2)<.62*du+.0205
        out.append(b)
    return out
if __name__=='__main__':
    C=pd.read_csv(sys.argv[1]); out=sys.argv[2]; p,n,nd=int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]); R=[]; t0=time.time()
    for i,c in enumerate(C.itertuples()):
        if i%n!=p: continue
        k=int(c.kepid); L=light(k); du=c.durh/24; kn=K[(K.kepid==k)&K.kind.isin(['confirmed','candidate','eclipsing_binary','false_positive'])&K['dur'].notna()&K.T0.notna()]
        sig=[(float(a.P),float(a.T0),max(float(a.dur),1.)/24) for a in kn.itertuples()]; own=[(c.P,c.T0,du)]; bk=mask(L,sig) if sig else None
        e=events(L,c.P,c.T0,du,c.sign,bk); s,d,chi,m=comb(e); r=dict(kepid=k,P=c.P,T0=c.T0,durh=c.durh,sign=c.sign,snr=s,depth=d*1e6,chi=chi,nev=m,known=len(sig),ev=e)
        tt=np.array([a[1] for a in e]); md=np.median(tt); q=np.array([a[4] for a in e]); cy=np.array([a[0] for a in e])
        for nm,g in (('first',tt<=md),('second',tt>md),('odd',cy%2==1),('even',cy%2==0),('s0',q%4==0),('s1',q%4==1),('s2',q%4==2),('s3',q%4==3)):
            v=comb([a for a,b in zip(e,g) if b]); r[nm]=(round(v[0],2),None if not np.isfinite(v[1]) else round(v[1]*1e6,1),v[3])
        rng=np.random.default_rng(k); bad=mask(L,sig+own); N=[]
        while len(N)<nd:
            P=c.P*(1+rng.uniform(-.12,.12)); v=comb(events(L,P,c.T0+rng.uniform(0,P),du,c.sign,bad))
            if v[3]>=max(3,.4*m): N.append(v[0])
        N=np.array(N); r['noise_sd']=float(N.std()); r['noise_mean']=float(N.mean()); r['noise_mad']=float(1.4826*np.median(np.abs(N-np.median(N)))); r['noise_max']=float(N.max()); r['noise_min']=float(N.min()); r['draws']=N.round(3).tolist(); R.append(r); json.dump(R,open(f'{out}.{p}','w'),default=float)
        print(i,k,round(c.P,3),'snr',round(s,2),'own noise sd',round(r['noise_sd'],2),'max',round(r['noise_max'],2),'min',round(r['noise_min'],2),'halves',r['first'][0],r['second'][0],'odd/even',r['odd'][0],r['even'][0],round(time.time()-t0),'s',flush=True)
