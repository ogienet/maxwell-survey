# Kepler field: Gaia DR3 distances for every star that could be an orange dwarf
import pandas as pd,numpy as np,requests,io,time,concurrent.futures as cf,os
from astropy.table import Table
W='/home/claude/marion/kep2/data/'; os.makedirs(W+'gx',exist_ok=True)
k=pd.read_parquet('/home/claude/marion/k2d/data/kepstellar.parquet')
for c in ('teff','logg','kepmag','ra','dec','jmag','hmag','kmag','dutycycle','rrmscdpp03p0'): k[c]=pd.to_numeric(k[c],errors='coerce')
jk=k.jmag-k.kmag; s=k[(k.teff.between(3600,5750)|k.teff.isna())&((k.logg>3.8)|k.logg.isna())&jk.between(.42,1.0)&(k.kepmag<16.6)&k.kmag.notna()].copy(); s['epic_number']=s.kepid
s.to_parquet(W+'presel.parquet'); u=s[['epic_number','ra','dec']].reset_index(drop=True); print('to match',len(u),flush=True)
def job(i):
    f=W+f'gx/{i:06d}.csv'
    if os.path.exists(f): return
    t=Table.from_pandas(u.iloc[i:i+700],index=False); q_="SELECT t.epic_number, g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.ruwe FROM TAP_UPLOAD.my_table t, gaia_dr3_source g WHERE CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',t.ra,t.dec,0.0012))=1 AND g.parallax>0.6 AND g.parallax>8*g.parallax_error"
    for a in range(5):
        try:
            v=io.BytesIO(); t.write(v,format='votable'); q=requests.post('https://irsa.ipac.caltech.edu/TAP/sync',data=dict(QUERY=q_,FORMAT='csv',UPLOAD='my_table,param:table'),files={'table':('t.xml',v.getvalue(),'application/x-votable+xml')},timeout=600)
            if q.status_code==200 and q.text.startswith('epic_number'): open(f,'w').write(q.text); return
        except Exception as e: pass
        time.sleep(4+4*a)
    print(i,'failed',flush=True)
t0=time.time()
with cf.ThreadPoolExecutor(6) as ex:
    for n,_ in enumerate(ex.map(job,list(range(0,len(u),700))[::-1])):
        if n%15==0: print(n*700,round(time.time()-t0),'s',flush=True)
print('DONE',round(time.time()-t0),flush=True)
