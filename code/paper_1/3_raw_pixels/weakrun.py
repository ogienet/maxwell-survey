# raw-pixel check of a long list of Kepler signals: downloads the pixel files of a star, measures, tests against the star's own noise, deletes the files again
# use: weakrun.py list.csv out part of draws
import sys,os,json,time,glob,numpy as np,pandas as pd; sys.path[:0]=['/home/claude/marion/kep/code','/home/claude/marion/kep2/code']; import kepvet as V, ownnoise as O; V.LIM=.05
C=pd.read_csv(sys.argv[1]); f=f'{sys.argv[2]}.{sys.argv[3]}.jsonl'; p,n,nd=int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]); K=O.K; t0=time.time(); keep=set(int(x) for x in open('/home/claude/marion/kep2/vet2/keep.txt').read().split()); done=set()
if os.path.exists(f): done={(x['kepid'],round(x['P'],5)) for x in map(json.loads,open(f))}
_l=V.load
for i,c in enumerate(C.itertuples()):
    if i%n!=p or (int(c.kepid),round(c.P,5)) in done: continue
    k=int(c.kepid); r=dict(kepid=k,P=c.P,T0=c.T0,durh=c.durh,sign=c.sign)
    try:
        V.load=_l if c.sign>0 else (lambda u:(lambda q:None if q is None else dict(q,F=2*np.nanmedian(q['F'],0)-q['F']))(_l(u)))
        v=V.vet(k,c.P,c.T0,c.durh); V.load=_l
        if v is None: r['err']='no pixels'
        else:
            r.update({a:v[a] for a in ('snr','depth','err','chi','nev','nq','dra','ddec','ex','ey','dchi0')})
            if v['snr']>=5.5 and v['dchi0']<16:
                L=O.light(k); du=c.durh/24; g=K[(K.kepid==k)&K.kind.isin(['confirmed','candidate','eclipsing_binary','false_positive'])&K['dur'].notna()&K.T0.notna()]; sig=[(float(a.P),float(a.T0),max(float(a.dur),1.)/24) for a in g.itertuples()]
                e=O.events(L,c.P,c.T0,du,c.sign,O.mask(L,sig) if sig else None); s,d,chi,m=O.comb(e); r.update(snr2=s,chi2=chi,nev2=m,known=len(sig)); md=np.median([a[1] for a in e])
                for nm,g in (('first',lambda a:a[1]<=md),('second',lambda a:a[1]>md),('odd',lambda a:a[0]%2==1),('even',lambda a:a[0]%2==0),('s0',lambda a:a[4]%4==0),('s1',lambda a:a[4]%4==1),('s2',lambda a:a[4]%4==2),('s3',lambda a:a[4]%4==3)): q=O.comb([a for a in e if g(a)]); r[nm]=(round(q[0],2),None if not np.isfinite(q[1]) else round(q[1]*1e6,1),q[3])
                rng=np.random.default_rng(k); bad=O.mask(L,sig+[(c.P,c.T0,du)]); N=[]; tr=0
                while len(N)<nd and tr<4*nd:
                    tr+=1; P=c.P*(1+rng.uniform(-.12,.12)); q=O.comb(O.events(L,P,c.T0+rng.uniform(0,P),du,c.sign,bad))
                    if q[3]>=max(3,.4*m): N.append(q[0])
                N=np.array(N); r.update(noise_sd=float(N.std()),noise_mad=float(1.4826*np.median(np.abs(N-np.median(N)))),noise_max=float(N.max()),noise_min=float(N.min()))
    except Exception as z: r['err']=repr(z)[:200]
    open(f,'a').write(json.dumps(r,default=float)+'\n')
    if k not in keep:
        for x in glob.glob(V.C+f'kplr{k:09d}*'): os.remove(x)
    print(i,k,round(c.P,3),'snr',round(r.get('snr',np.nan),2),'off',round(r.get('dchi0',np.nan),1),r.get('err',''),round(time.time()-t0),'s',flush=True)
