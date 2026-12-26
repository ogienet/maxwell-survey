"""Does the rule that throws out single bright exposures favor the real light? The same measurement with the rule turned round and with an even rule.
Usage: python run.py round part n_parts      round 1: folder kep, round 2: folder kep_b"""
import sys,os,json,math,time
rd,part,n=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); HOME='/home/claude/skeptic/'+('kep' if rd==1 else 'kep_b'); sys.path.insert(0,HOME)
import numpy as np, keplib as K, check as C
from scipy.ndimage import median_filter
if rd==1: K.CACHE='/home/claude/skeptic/kep_sym/cache'
MODE='asis'
def light_curve(Q):
    f=Q.F[:,Q.ap].sum(1); Q.fmed=np.median(f[Q.good]); f=f/Q.fmed; x=f.copy(); i=np.arange(f.size)
    x[~Q.good]=np.interp(i[~Q.good],i[Q.good],f[Q.good]); r=x-median_filter(x,13,mode='nearest'); s=K.mad(r[Q.good]); w=Q.good.copy(); u=-r if MODE=='swapped' else r
    if MODE in ('asis','swapped'):
        up=(u>4.5*s)&Q.good; w[up]=False
        for k in np.flatnonzero(up):
            for a in (k+1,k+2):
                if a<f.size and u[a]>2.5*s: w[a]=False
        dn=np.flatnonzero((u<-6*s)&Q.good)
        for k in dn:
            if 0<k<f.size-1 and u[k-1]>-2.5*s and u[k+1]>-2.5*s and Q.good[k-1] and Q.good[k+1]: w[k]=False
    else:                                                     # even: single exposures beyond 6 sigma on either side
        for v in (r,-r):
            for k in np.flatnonzero((v>6*s)&Q.good):
                if 0<k<f.size-1 and v[k-1]<2.5*s and v[k+1]<2.5*s and Q.good[k-1] and Q.good[k+1]: w[k]=False
    Q.f=f; Q.w0=w; Q.nout=int(Q.good.sum()-w.sum())
def weighted(S,qs,dur,win,order,mask):
    T,X,H=K.template(dur,win,order)
    for Q,w in zip(qs,S.masks([mask])):
        if Q.B.max()>K.SATURATED: continue
        A,v=K.pixel_ses(Q.F,w,T,X,H,2,K.MININ,K.MINSIDE); k=np.isfinite(v)
        if k.sum()<200: continue
        A=A[k]/np.sqrt(v[k])[:,None]; z=A[:,Q.ap].sum(1); A=A[np.abs(z-np.median(z))<5*K.mad(z)]; A=np.clip(A,-6*np.sqrt(Q.Vp),6*np.sqrt(Q.Vp)); Cv=np.cov(A.T); Cv+=.03*np.diag(np.diag(Cv))
        wt=np.linalg.solve(Cv,Q.tgt); x=Q.F@wt; m=np.median(x[Q.good]); g=1+(x-m)/(Q.tgt@wt); i0=np.arange(g.size); y=g.copy(); y[~Q.good]=np.interp(i0[~Q.good],i0[Q.good],g[Q.good])
        rr=y-median_filter(y,13,mode='nearest'); sd=K.mad(rr[Q.good]); Q.f=g
        Q.w0=Q.good&((rr<4.5*sd)&(rr>-12*sd) if MODE=='asis' else (rr>-4.5*sd)&(rr<12*sd) if MODE=='swapped' else (np.abs(rr)<8*sd))
sig,stars,gaia=K.load_inputs(); R={}
for l in open(os.path.join(HOME,'measurements.jsonl')):
    d=json.loads(l); R[d['id']]=d
out=f'/home/claude/skeptic/kep_sym/out.{rd}.{part}.jsonl'; have={json.loads(l)['id'] for l in open(out)} if os.path.exists(out) else set()
for s0 in sig[part::n]:
    i=s0['id']; r=R[i]
    if i in have or not os.path.exists(os.path.join(K.CACHE,f"{s0['kic']}.npz")): continue
    t=time.time(); qs=K.load_star(s0['kic']); K.mean_images(qs); K.fit_images(qs,gaia[s0['kic']]); P,t0,dur,win,order=r['P1'],r['t1'],r['dur1_h']/24,r['window_h'],r['order']; half0=.75*s0['dur']+.03
    for Q in qs:
        w=(Q.good&~K.in_dip(Q.t,s0['P'],s0['t0'],half0)).astype(np.uint8); K.pick_aperture(Q,w,s0['dur'],min(max(9.,72*s0['dur']),(s0['P']-s0['dur'])*24),2); Q.ap0=Q.ap.copy()
    oth,singles,_,_=json.load(open(os.path.join(HOME,'cache',f'search_{i}.json'))); own=(P,t0,half0); rng=np.random.default_rng(int(i[1:])); Pf,tf=C.false_clocks(rng,P,t0,2500); o=dict(id=i,kic=int(s0['kic']),rd=rd)
    for MODE in ('asis','swapped','even'):
        for Q in qs: Q.ap=Q.ap0.copy(); light_curve(Q)
        S=K.Star(qs); grid=S.grid; S.others=[(q['P'],q['t0'],.6*q['dur_h']/24+.02) for q in r['others'] if not q['own_wing']]+[tuple(q) for q in singles]; sav=[(Q.ap,Q.f,Q.w0,Q.fmed) for Q in qs]; res={}
        nout=sum(Q.nout for Q in qs)
        for name in ('mine','photometer','weighted'):
            for Q,v in zip(qs,sav): Q.ap,Q.f,Q.w0,Q.fmed=v
            if name=='photometer':
                for Q in qs:
                    if Q.opt.any(): Q.ap=Q.opt.copy(); light_curve(Q)
            if name=='weighted': weighted(S,qs,dur,win,order,own)
            dm=S.series(dur,win,order,[own]); du=S.series(dur,win,order,noise=dm[2]); a,b,k1=K.clock(du[0],du[1],grid.t0,P,t0); d,s,k=K.clocks(dm[0],dm[1],grid.t0,Pf,tf); ok=k>=.6*k1; z=d[ok]/s[ok]; sp=float(np.std(z)); res[name]=[a*1e6,b*1e6,a/b/sp,sp,int(k1)]
        o[MODE]=res; o[MODE+'_out']=nout
    open(out,'a').write(json.dumps(o,default=float)+chr(10)); print(i,s0['kic'],{m:[round(o[m][x][2],2) for x in ('mine','photometer','weighted')] for m in ('asis','swapped','even')},round(time.time()-t),'s',flush=True)
print('DONE')
