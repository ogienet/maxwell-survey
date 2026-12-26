# search one group of the Kepler stars: k4_run.py group outname [inv|shuf]
import os,sys,time,numpy as np,pandas as pd
B=os.path.abspath('.cache/marion/kep2')+os.sep; sys.path.insert(0,B); import k4_tools as T; KM=T.KM; KM.process=T.process3; G=T.KG.Gpu(); SV='DATA_FOLDER/send/'
def stars():
    a=pd.read_parquet(SV+'kep2_stars.parquet').set_index('kepid'); b=pd.read_parquet(SV+'kep_stars.parquet'); b=b.set_index('kepid' if 'kepid' in b else 'tid' if 'tid' in b else b.columns[0]) if b.index.name not in ('kepid','tid') else b; return pd.concat([a,b[~b.index.isin(a.index)]])
def go(g,tag,mode='real',nthr=10,part=None,pmax=500.,every=500):
    S=stars(); L=KM.Lib([B+'lc'+os.sep+x for x in g],quiet=True); have=L.tid.tolist(); s=S.loc[[k for k in have if k in S.index]]; s=s.sort_values('cdpp3') if 'cdpp3' in s else s; st=[(int(k),float(r.R),float(r.M)) for k,r in s.iterrows()]
    if part: st=st[part[0]::part[1]]
    kw=dict(sign=-1.) if mode=='inv' else dict(scramble=11) if mode=='shuf' else {}
    print(g,len(st),'stars',mode,flush=True); t0=time.time(); ok=KM.run(L,st,B+'out'+os.sep+tag+'.pkl',G.search,nthr=nthr,pmin=.5,pmax=pmax,maxround=8,every=every,**kw); print(tag,ok,round(time.time()-t0),'s',flush=True)
