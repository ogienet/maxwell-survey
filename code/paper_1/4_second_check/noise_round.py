# second blind round for the Kepler signals: every further signal of the real light and every signal of the upside-down light that passes the same first limit goes through the same program of the second checker
# 1. lists   2. Gaia neighbours (MAST copy of Gaia DR3)   3. pixel files; for upside-down signals every pixel is mirrored at its median of the quarter, and the star gets a number of its own
import os,sys,glob,json,shutil,time,io,numpy as np,pandas as pd,requests,concurrent.futures as cf
SK='/home/claude/skeptic/kep/'; SB='/home/claude/skeptic/kep_b/'; W='/home/claude/marion/kep2/'; V0=W+'vet/'; V2=W+'vet2/'
def rj(p): return [x for f in sorted(glob.glob(p)) for x in (lambda d:d if isinstance(d,list) else list(d.values()))(json.load(open(f)))]
def rd(p): return pd.DataFrame([json.loads(x) for f in sorted(glob.glob(V2+p)) for x in open(f)]).drop_duplicates(['kepid','P'])
def lists():
    a,b=pd.read_pickle(V0+'a.pkl'),pd.read_pickle(V0+'b.pkl'); r=rd('weakout.*.jsonl'); i=pd.concat([rd('weakinvout.*.jsonl'),rd('weakinvlongout.*.jsonl')]).drop_duplicates(['kepid','P']); c=['kepid','P','T0','durh','snr','dchi0']
    return pd.concat([a[c].assign(kind='real',group='strict'),r[c].assign(kind='real',group='weaker'),b[c].assign(kind='inv',group='strict'),i[c].assign(kind='inv',group='weaker')],ignore_index=True)
def stars():
    f=lambda p:(lambda d:d[[c for c in ('kepid','ra','dec','R','M','Teff','kepmag') if c in d]])(pd.read_parquet(p).reset_index()); return pd.concat([f(W+'data/stars.parquet'),f('/home/claude/marion/kep/data/stars.parquet')]).drop_duplicates('kepid').set_index('kepid')
def gaia(k,s,ses=requests.Session()):
    q=dict(service='Mast.Catalogs.GaiaDR3.Cone',params=dict(ra=float(s.ra),dec=float(s.dec),radius=21./3600),format='json',pagesize=500,page=1)
    for i in range(6):
        try:
            a=ses.post('https://mast.stsci.edu/api/v0/invoke',data=dict(request=json.dumps(q)),timeout=60).json()
            if a.get('status')=='COMPLETE': break
        except Exception as e: a=None
        time.sleep(2+2*i)
    else: return None
    d=pd.DataFrame(a['data'])[['source_id','ra','dec','phot_g_mean_mag']]; e,n=(d.ra-s.ra)*np.cos(np.radians(s.dec))*3600,(d.dec-s.dec)*3600; j=np.hypot(e,n).idxmin(); z=np.hypot(e[j],n[j])<1.5
    return d.assign(kic=k,east_arcsec=(e-(e[j] if z else 0)).round(2),north_arcsec=(n-(n[j] if z else 0)).round(2),gmag=d.phot_g_mean_mag)
def pixels(a):
    """download the pixel files of one star; mirrored light goes to a file with another star number"""
    sys.path.insert(0,SB); import fetch as F
    kic,kinds=a; f,n,t=F.fetch(kic); z=dict(np.load(f))
    if 'inv' in kinds:
        m={k:(2*np.nanmedian(v,0)-v).astype('f4') if k.endswith('_flux') else v for k,v in z.items()}; g=os.path.join(SB,'cache',f'{kic+100000000}.npz'); np.savez(g+'.t.npz',**m); os.replace(g+'.t.npz',g)
    if 'real' not in kinds: os.remove(f)
    return kic,n
if __name__=='__main__':
    os.makedirs(SB+'cache',exist_ok=True); [shutil.copy(f,SB) for f in glob.glob(SK+'*.py')+[SK+'common_times.json']]
    A=lists(); A=A[(A.snr>=6.)&(A.dchi0<16)&(A.P<100)].copy(); s0=pd.read_csv(SK+'signals.csv'); done={(int(k),round(p,2)) for k,p in zip(s0.kic,s0.period_days)}; A['first_round']=[(kd=='real') and (int(k),round(p,2)) in done for k,p,kd in zip(A.kepid,A.P,A.kind)]
    A['pr']=A.P.round(2); A=A.sort_values('snr',ascending=False).drop_duplicates(['kind','kepid','pr']).drop(columns='pr'); print(A.groupby(['kind','group','first_round']).size().to_string()); N=A[~A.first_round].sample(frac=1,random_state=11).reset_index(drop=True)
    N['id']=[f'L{i+1:03d}' for i in range(len(N))]; N['num']=[int(k)+(100000000 if d=='inv' else 0) for k,d in zip(N.kepid,N.kind)]; S=stars(); u=sorted(N.kepid.unique())
    with cf.ThreadPoolExecutor(4) as ex: G=dict(zip(u,ex.map(lambda k:gaia(k,S.loc[k]),u)))
    print('no answer from Gaia',[k for k,v in G.items() if v is None],flush=True); N.to_csv(SB+'key_second_round.csv',index=False)
    N.rename(columns={'P':'period_days','T0':'t0_bkjd','durh':'duration_hours'}).assign(kic=N.num)[['id','kic','period_days','t0_bkjd','duration_hours']].round(5).to_csv(SB+'signals.csv',index=False)
    q=N.drop_duplicates('num'); pd.DataFrame(dict(kic=q.num,ra=[S.ra[k] for k in q.kepid],dec=[S.dec[k] for k in q.kepid],kepmag=[S.kepmag[k] for k in q.kepid],radius_sun=[S.R[k] for k in q.kepid],mass_sun=[S.M[k] for k in q.kepid],teff_k=[S.Teff[k] for k in q.kepid])).to_csv(SB+'stars.csv',index=False)
    pd.concat([G[k].assign(kic=m) for k,m in zip(q.kepid,q.num)])[['kic','source_id','ra','dec','east_arcsec','north_arcsec','gmag']].to_csv(SB+'gaia_stars_within_20_arcsec.csv',index=False)
    J=[(int(k),set(g.kind)) for k,g in N.groupby('kepid')]; t0=time.time(); nb=0
    with cf.ThreadPoolExecutor(5) as ex:
        for i,(k,n) in enumerate(ex.map(pixels,J)):
            nb+=n
            if i%10==9: print(i+1,'of',len(J),'stars',round(nb/1e6),'MB',round(time.time()-t0),'s',flush=True)
    print('PIXELS DONE',round(time.time()-t0),'s',flush=True)
