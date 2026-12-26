# raw pixel check of a list of signals in the Kepler field: every quarter's pixel file, every single dip, where the light goes missing, and which neighbour stars could do it
# use: vetrun.py list.csv out.json part of   (list: kepid,P,T0,durh)
import sys,os,io,json,time,numpy as np,pandas as pd,requests; sys.path.insert(0,'/home/claude/marion/kep/code'); import kepvet as V
W='/home/claude/marion/kep2/'; V.LIM=.05
def stars():
    a=pd.read_parquet(W+'data/stars.parquet'); b=pd.read_parquet('/home/claude/marion/kep/data/stars.parquet'); return pd.concat([a,b]).drop_duplicates('kepid').set_index('kepid')
def neighbours(S,ids,rad=20.):
    f=W+'vet/near.parquet'; old=pd.read_parquet(f) if os.path.exists(f) else None; todo=[k for k in ids if old is None or k not in set(old.kepid)]
    if todo:
        from astropy.table import Table; L=[]
        for a in range(0,len(todo),200):
            s=S.loc[todo[a:a+200]]; t=Table(dict(kid=np.array(s.index,'i8'),r=s.ra.values.astype('f8'),d=s.dec.values.astype('f8'))); v=io.BytesIO(); t.write(v,format='votable')
            q=f"SELECT t.kid, g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.ruwe FROM TAP_UPLOAD.my_table t, gaia_dr3_source g WHERE CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',t.r,t.d,{rad/3600:.6f}))=1"
            x=requests.post('https://irsa.ipac.caltech.edu/TAP/sync',data=dict(QUERY=q,FORMAT='csv',UPLOAD='my_table,param:table'),files={'table':('t.xml',v.getvalue(),'application/x-votable+xml')},timeout=600); assert x.text.startswith('kid'),x.text[:300]; L.append(pd.read_csv(io.StringIO(x.text)).rename(columns={'phot_g_mean_mag':'g'}))
        n=pd.concat(L).rename(columns={'kid':'kepid'}); old=n if old is None else pd.concat([old,n]); old.to_parquet(f)
    return old
if __name__=='__main__':
    C=pd.read_csv(sys.argv[1]); out=sys.argv[2]; p,n=int(sys.argv[3]),int(sys.argv[4]); S=stars(); N=pd.read_parquet(W+'vet/near.parquet'); R=[]; t0=time.time()
    for i,c in enumerate(C.itertuples()):
        if i%n!=p: continue
        k=int(c.kepid); s=S.loc[k]; g=N[N.kepid==k]; cd=np.cos(np.radians(s.dec)); g=g.assign(dx=(g.ra-s.ra)*3600*cd,dy=(g.dec-s.dec)*3600); g['sep']=np.hypot(g.dx,g.dy); me=g[(g.sep<3)&(np.abs(g.g-s.G)<.6)].sort_values('sep').head(1); g=g.drop(me.index); x0,y0=(me.dx.iloc[0],me.dy.iloc[0]) if len(me) else (0.,0.); near=[(float(a-x0),float(b-y0)) for a,b in zip(g.dx,g.dy)]
        try:
            r=V.vet(k,float(c.P),float(c.T0),float(c.durh),near=near); r['kepid']=k; r['P']=float(c.P); r['near']=[dict(sep=round(float(np.hypot(*q)),2),dx=round(q[0],2),dy=round(q[1],2),dG=round(float(m-s.G),2),dchi=round(z,1)) for q,m,z in zip(near,g.g,r['dnear'])]; r.pop('dnear')
        except Exception as e: r=dict(kepid=k,P=float(c.P),err=repr(e)[:200])
        R.append(r); json.dump(R,open(f'{out}.{p}','w'),default=float); print(i,k,round(c.P,3),'snr',round(r.get('snr',np.nan),1),'offset',round(r.get('dra',np.nan),2),round(r.get('ddec',np.nan),2),round(time.time()-t0),'s',flush=True)
