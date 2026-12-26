# transit fits of the new Kepler signals: own light from the raw pixels, every dip on its own straight baseline, 29.4 min exposures, density of the star as a prior
# use: kfit.py list.csv out part of   (list: kepid,P,T0,durh); writes one json line per signal
import sys,json,time,glob,numpy as np,pandas as pd; sys.path[:0]=['/home/claude/marion/kep/code','/home/claude/marion/kep2/code','/home/claude/marion/k2e/code']
import kepvet as V,ownnoise as O,fit as F,batman; from astropy.io import fits
EXP=0.0204335981; RE=0.0091577; G_=F.GG*F.RHOSUN*86400**2/(3*np.pi); W='/home/claude/marion/kep2/'; K=O.K
S=pd.concat([pd.read_parquet(W+'data/stars.parquet')[['kepid','R','M','Teff']],pd.read_parquet('/home/claude/marion/kep/data/stars.parquet').reset_index()[['kepid','R','M','Teff']]]).drop_duplicates('kepid').set_index('kepid')
def crowd(k):
    """share of the light in the aperture that comes from the star itself, one number per quarter"""
    q={}
    for f in glob.glob(V.C+f'kplr{k:09d}*lpd-targ.fits.gz'):
        with fits.open(f) as h: v=h[1].header.get('CROWDSAP'); q[int(h[0].header.get('QUARTER'))]=float(v) if v else np.nan
    return q
def points(L,P,T0,du,bad,cr):
    """all exposures around the predicted dips, each dip divided by a straight line through the light on both sides"""
    X=[];Y=[];E=[];N=[];Q=[]; lo=.62*du+.0205; w=max(2*du,.3); win=1.7*du+.05
    for qi,(q,t,y) in enumerate(L):
        c0=cr.get(int(q),np.nan); c0=1. if not np.isfinite(c0) or c0<=0 else c0; b=None if bad is None else bad[qi]
        for c in np.arange(np.ceil((t[0]-T0)/P),np.floor((t[-1]-T0)/P)+1):
            tc=T0+c*P; i0,i1=np.searchsorted(t,(tc-lo-w,tc+lo+w)); x=t[i0:i1]-tc; z=y[i0:i1]-1
            if b is not None:
                if b[i0:i1][np.abs(x)<max(.4*du,.0103)].any(): continue
                m=~b[i0:i1]; x=x[m]; z=z[m]
            l=(x<-lo)&(x>-lo-w); r=(x>lo)&(x<lo+w); o=l|r
            if l.sum()<4 or r.sum()<4: continue
            A=np.polyfit(x[o],z[o],1); res=z-np.polyval(A,x); sg=1.4826*np.median(np.abs(res[o]-np.median(res[o]))); g=(np.abs(x)<win)&(np.abs(res)<max(6*sg,.02) if False else np.abs(res)<.05)
            if not np.isfinite(sg) or sg<=0 or sg>.02: continue
            g&=~((np.abs(x)>lo)&(np.abs(res)>5*sg)); X+=list(x[g]); Y+=list(res[g]/c0); E+=[sg/c0]*int(g.sum()); N+=[c]*int(g.sum()); Q+=[q]*int(g.sum())
    return map(np.array,(X,Y,E,N,Q))
def refine(x,y,e,n,P,T0,du):
    """best clock with a fixed box-like dip; returns shifts of T0 and P and their errors"""
    n0=np.round(np.average(n,weights=1/e**2)); T=np.arange(-.45*du-.02,.45*du+.0201,.0015); span=max(n.max()-n.min(),1); dP=np.linspace(-1,1,41)*(.6*du+.02)/span*1.; Z=np.zeros((len(dP),len(T))); w=1/e**2
    for a,p in enumerate(dP):
        xx=x-(n-n0)*p; o=np.argsort(xx); xs=xx[o]; ws=np.r_[0,np.cumsum(w[o])]; wy=np.r_[0,np.cumsum((w*y)[o])]; W0,WY=ws[-1],wy[-1]
        i=np.searchsorted(xs,T-du*.45); j=np.searchsorted(xs,T+du*.45); win=ws[j]-ws[i]; wyi=wy[j]-wy[i]; d=wyi/np.maximum(win,1e-9)-(WY-wyi)/np.maximum(W0-win,1e-9); Z[a]=np.where(d<0,d*d*win*(W0-win)/W0,0)
    a,b=np.unravel_index(Z.argmax(),Z.shape); g=np.exp(.5*(Z-Z.max())); g/=g.sum(); mt=(g.sum(0)*T).sum(); mp=(g.sum(1)*dP).sum(); st=np.sqrt((g.sum(0)*(T-mt)**2).sum()); sp=np.sqrt((g.sum(1)*(dP-mp)**2).sum()); return n0,T[b],dP[a],st,sp,float(np.sqrt(Z.max()))
def run(k,P,T0,durh,nw=40,ns=2600,seed=1):
    du=durh/24; L=O.light(k); g=K[(K.kepid==k)&K.kind.isin(['confirmed','candidate','eclipsing_binary','false_positive'])&K['dur'].notna()&K.T0.notna()]; sig=[(float(a.P),float(a.T0),max(float(a.dur),1.)/24) for a in g.itertuples() if abs(a.P/P-1)>.002]; bad=O.mask(L,sig) if sig else None; cr=crowd(k)
    x,y,e,n,q=points(L,P,T0,du,bad,cr); n0,dt,dp,st,sp,snr=refine(x,y,e,n,P,T0,du); P1=P+dp; T1=T0+n0*P+dt; xx=x-dt-(n-n0)*dp; rng=np.random.default_rng(seed); s=S.loc[k]; R,M=float(s.R),float(s.M); eR,eM=.04*R,.04*M; rho0=M/R**3; er=rho0*np.hypot(.04,3*.04)
    h=2.5/1440; B=np.round(xx/h).astype(int); w=1/e**2; u,inv=np.unique(B,return_inverse=True); sw=np.bincount(inv,w); by=np.bincount(inv,w*y)/sw; bx=np.bincount(inv,w*xx)/sw; be=1/np.sqrt(sw); m=batman.TransitParams(); m.ecc=0.; m.w=90.; m.limb_dark='quadratic'; m.t0=0.; m.per=P1
    ld=(.45,.24) if s.Teff>4500 else (.52,.2) if s.Teff>4000 else (.4,.32)   # rough values of the Kepler band; the prior below is wide
    def lnp(z):
        t0,lk,b,rho,u1,u2,lj,c=z; kk=np.exp(lk)
        if not(0<=b<1+kk and .001<kk<.3 and rho>.05*rho0 and 0<u1<1 and -.2<u2<.8 and u1+u2<1 and -.7<lj<1.2) or abs(t0)>.05+.5*du: return -np.inf
        aR=(G_*rho*P1*P1)**(1/3.)
        if b>=aR: return -np.inf
        m.rp=kk; m.a=aR; m.inc=np.degrees(np.arccos(b/aR)); m.u=[u1,u2]; f=batman.TransitModel(m,bx-t0,supersample_factor=9,exp_time=EXP,max_err=1.).light_curve(m)-1+c; r=(by-f)/(be*np.exp(lj)); return -.5*np.sum(np.minimum(r*r,25.))-len(bx)*lj-.5*((rho-rho0)/er)**2-.5*((u1-ld[0])/.1)**2-.5*((u2-ld[1])/.1)**2-.5*(lj/.3)**2
    dep=max(1e-6,-(np.average(y[np.abs(xx)<.3*du],weights=w[np.abs(xx)<.3*du]))); X=np.c_[rng.normal(0,.003,nw),np.log(np.sqrt(dep))+rng.normal(0,.1,nw),rng.uniform(.02,.85,nw),rho0*(1+rng.normal(0,.05,nw)),rng.normal(ld[0],.05,nw),rng.normal(ld[1],.05,nw),rng.normal(0,.05,nw),rng.normal(0,dep*.05,nw)]; N=8; lp=np.array([lnp(v) for v in X]); C=[];LL=[]
    for i in range(ns):
        for hh in (0,1):
            a=np.arange(nw)[hh::2]; o=np.arange(nw)[1-hh::2]
            if rng.random()<.8: z=((1+rng.random(len(a)))**2)/2; qq=X[rng.choice(o,len(a))]; Y=qq+z[:,None]*(X[a]-qq); lz=(N-1)*np.log(z)
            else: i1=rng.choice(o,len(a)); i2=rng.choice(o,len(a)); Y=X[a]+(2.38/np.sqrt(2*N)*rng.uniform(.3,1.1))*(X[i1]-X[i2])+rng.normal(0,1e-7,(len(a),N)); lz=0.
            l=np.array([lnp(v) for v in Y]); acc=np.log(rng.random(len(a)))<lz+l-lp[a]; X[a[acc]]=Y[acc]; lp[a[acc]]=l[acc]
        if i>=ns*2//5: C.append(X.copy()); LL.append(lp.copy())
    C=np.concatenate(C); LL=np.concatenate(LL); kk=np.exp(C[:,1]); aR=(G_*C[:,3]*P1**2)**(1/3.); b=C[:,2]; ci=b/aR; sn=np.sqrt(np.maximum((1+kk)**2-b**2,0))/(aR*np.sqrt(1-ci**2)); T14=P1/np.pi*np.arcsin(np.clip(sn,0,1))*24; Rp=kk*rng.normal(R,eR,len(kk))/RE; f=lambda v:[float(z) for z in np.percentile(v,[50,16,84])]
    best=C[LL.argmax()]; kb=np.exp(best[1]); m.rp=kb; m.a=(G_*best[3]*P1*P1)**(1/3.); m.inc=np.degrees(np.arccos(best[2]/m.a)); m.u=[best[4],best[5]]; gx=np.linspace(-1.7*du-.05,1.7*du+.05,161); gm=batman.TransitModel(m,gx-best[0],supersample_factor=9,exp_time=EXP,max_err=1.).light_curve(m)-1
    ed=np.linspace(-1.6*du-.03,1.6*du+.03,22); i_=np.digitize(xx,ed)-1; fold=[[float(np.average(xx[i_==j],weights=w[i_==j])),float(np.average(y[i_==j],weights=w[i_==j])),float(1/np.sqrt(w[i_==j].sum()))] for j in range(21) if (i_==j).sum()>2]; mm=np.interp(bx,gx,gm)+best[7]; chi=float((((by-mm)/be)**2).mean()); cy=len(np.unique(n))
    return dict(kepid=k,P=P1,eP=sp,T0_bkjd=T1+float(np.median(C[:,0])),eT0=float(np.hypot(st if st>0 else 0,0)),eT0_fit=float(np.std(C[:,0])),n0=float(n0),snr_box=snr,k=f(kk),depth=f(kk**2*1e6),b=f(b),T14_h=f(T14),aR=f(aR),Rp=f(Rp),graz=float(np.mean(b>1-kk)),p16=float(np.mean(Rp<1.6)),p185=float(np.mean(Rp<1.85)),jit=f(np.exp(C[:,6])),chi=chi,ndips=cy,crowd=[float(np.nanmedian(list(cr.values()) or [np.nan])),float(np.nanmin(list(cr.values()) or [np.nan]))],R=R,M=M,Teff=float(s.Teff),fold=fold,mx=gx.tolist(),mm=gm.tolist(),c=float(best[7]),known=len(sig))
if __name__=='__main__':
    C=pd.read_csv(sys.argv[1]); p,n=int(sys.argv[3]),int(sys.argv[4])
    for i,c in enumerate(C.itertuples()):
        if i%n!=p: continue
        t0=time.time()
        try: r=run(int(c.kepid),float(c.P),float(c.T0),float(c.durh)); g=lambda q,d:f"{q[0]:.{d}f} (-{q[0]-q[1]:.{d}f} +{q[2]-q[0]:.{d}f})"; print(r['kepid'],f"P {r['P']:.6f}±{r['eP']:.6f} T0 {r['T0_bkjd']:.4f}±{r['eT0_fit']:.4f} dips {r['ndips']} box {r['snr_box']:.1f} Rp {g(r['Rp'],2)} b {g(r['b'],2)} T14 {g(r['T14_h'],2)} h depth {r['depth'][0]:.0f} ppm grazing {r['graz']:.2f} chi {r['chi']:.2f} own share of light {r['crowd'][0]:.3f} ({r['crowd'][1]:.3f})",round(time.time()-t0),'s',flush=True)
        except Exception as z: r=dict(kepid=int(c.kepid),P=float(c.P),err=repr(z)); print(c.kepid,'FAILED',repr(z)[:300],flush=True)
        open(f'{sys.argv[2]}.{p}.jsonl','a').write(json.dumps(r)+'\n')
