# the same raw-pixel check for the signals of the upside-down light: every pixel is mirrored at its median, quarter by quarter
import sys,json,time,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/kep2/code'); import vetrun as v; V=v.V
_l=V.load
def load(u):
    r=_l(u)
    if r is None: return None
    m=np.nanmedian(r['F'],0); r=dict(r); r['F']=2*m-r['F']; return r
V.load=load
if __name__=='__main__':
    C=pd.read_csv(sys.argv[1]); out=sys.argv[2]; p,n=int(sys.argv[3]),int(sys.argv[4]); S=v.stars(); N=pd.read_parquet(v.W+'vet/near.parquet'); R=[]; t0=time.time()
    for i,c in enumerate(C.itertuples()):
        if i%n!=p: continue
        k=int(c.kepid); s=S.loc[k]; g=N[N.kepid==k]; cd=np.cos(np.radians(s.dec)); g=g.assign(dx=(g.ra-s.ra)*3600*cd,dy=(g.dec-s.dec)*3600); g['sep']=np.hypot(g.dx,g.dy); me=g[(g.sep<3)&(np.abs(g.g-s.G)<.6)].sort_values('sep').head(1); g=g.drop(me.index); x0,y0=(me.dx.iloc[0],me.dy.iloc[0]) if len(me) else (0.,0.); near=[(float(a-x0),float(b-y0)) for a,b in zip(g.dx,g.dy)]
        try: r=V.vet(k,float(c.P),float(c.T0),float(c.durh),near=near); r['kepid']=k; r['P']=float(c.P); r['near']=[dict(sep=round(float(np.hypot(*q)),2),dG=round(float(m-s.G),2),dchi=round(z,1)) for q,m,z in zip(near,g.g,r['dnear'])]; r.pop('dnear')
        except Exception as e: r=dict(kepid=k,P=float(c.P),err=repr(e)[:200])
        R.append(r); json.dump(R,open(f'{out}.{p}','w'),default=float)
    print('done',len(R),round(time.time()-t0))
