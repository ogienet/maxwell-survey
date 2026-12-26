# All stars within 9 arcseconds in Gaia's Data Release 4, from the ESA archive, with patience because it often answers that it is busy
import sys,json,time,urllib.request,urllib.parse,io,pandas as pd,numpy as np
s=pd.read_csv('/home/claude/marion/maxwell/repo/data_release_1/second_check_1.csv'); st=pd.read_parquet('/home/claude/marion/kep2/data/stars.parquet').set_index('kepid')
kic=[7604328,10468885,10120548,8883231,8821780,9894073,7047824,10904004,8801761,8111356,8522745,9811915,12116380,7009179,10190873,5962262,7983449,10064256,8564020,10974176,9174862,6366817,6715368,11393970,9701450,6224166]
url='https://gea.esac.esa.int/tap-server/tap/sync'
def tap(q,t=120):
    d=urllib.parse.urlencode({'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q}).encode(); r=urllib.request.urlopen(urllib.request.Request(url,data=d),timeout=t).read().decode(); return pd.read_csv(io.StringIO(r))
red=pd.read_parquet('/home/claude/marion/kep/data/stars.parquet'); out=[]
for k in kic:
    if k in st.index: ra,dec=st.loc[k].ra,st.loc[k].dec
    else:
        r=red[(red.kepid if 'kepid' in red else red.tid)==k].iloc[0]; ra,dec=r.ra,r.dec
    q=f"SELECT TOP 60 * FROM gaiadr4.gaia_source WHERE DISTANCE(POINT({ra:.7f},{dec:.7f}),POINT(ra,dec))<0.00334"
    for a in range(14):
        try: d=tap(q); break
        except Exception as e:
            print(k,repr(e)[:90],getattr(e,'read',lambda:b'')()[-260:] if '400' in repr(e) else '',flush=True); time.sleep(12); d=None
    if d is None: continue
    d['kic']=k; d['east']=(d.ra-ra)*np.cos(np.radians(dec))*3600; d['north']=(d.dec-dec)*3600; out.append(d); print(k,len(d),flush=True); pd.concat(out).to_csv('/home/claude/marion/maxwell/gaia_dr4_neighbors.csv',index=False); time.sleep(1)
if out: pd.concat(out).to_csv('/home/claude/marion/maxwell/gaia_dr4_neighbors.csv',index=False)
print('DONE')
