import glob,numpy as np,pandas as pd
W='/home/claude/marion/kep2/data/'; g=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(W+'gx/*.csv'))],ignore_index=True); k=pd.read_parquet(W+'presel.parquet').drop(columns='epic_number'); m=g.rename(columns={'epic_number':'kepid'}).merge(k,on='kepid',suffixes=('','_k')); print('pairs',len(m),'stars',m.kepid.nunique())
dt=16.; m['ra0']=m.ra-m.pmra*dt/3.6e6/np.cos(np.radians(m.dec)); m['dec0']=m.dec-m.pmdec*dt/3.6e6; m['sep']=np.hypot((m.ra0-m.ra_k)*np.cos(np.radians(m.dec)),m.dec0-m.dec_k)*3600; m['dm']=m.phot_g_mean_mag-m.kepmag; m['score']=m.sep+1.5*np.abs(m.dm-np.nanmedian(m.dm)); m=m.sort_values('score').drop_duplicates('kepid'); m=m[(m.sep<3.0)&(np.abs(m.dm-np.nanmedian(m.dm))<0.8)]
m['MK']=m.kmag+5*np.log10(m.parallax)-10; m['bprp']=m.phot_bp_mean_mag-m.phot_rp_mean_mag
j=pd.read_csv('/home/claude/marion/fpp/tr110/src/triceratops/data/mamajek_dwarf_sequence.csv',comment='#'); j=j[j.M_Ks.notna()&j.Msun.notna()].sort_values('M_Ks'); j=j[(j.M_Ks>1.9)&(j.M_Ks<9.5)]
for c,o in (('R_Rsun','R'),('Msun','M'),('Teff','Teff')): m[o]=np.interp(m.MK,j.M_Ks,j[c])
jb=j[j.BpRp.notna()]; m['cdw']=np.interp(m.MK,jb.M_Ks,jb.BpRp); m['dcol']=m.bprp-m.cdw
old=set(pd.read_parquet('/home/claude/marion/kep/data/stars.parquet').kepid)
nq=m.st_quarters.astype(str).str.count('1'); m['nq']=nq
ok=(m.Teff<5400)&(m.R>0.55)&(m.R<0.90)&m.dcol.between(-.30,.30)&(m.nq>=3)&~m.kepid.isin(old); print('orange dwarfs',int(ok.sum()),'of',len(m),'; already searched as red dwarfs',int(m.kepid.isin(old).sum()))
s=m[ok].copy(); print(s[['R','M','Teff','kepmag','dcol','parallax','nq','rrmscdpp03p0']].describe().round(3).to_string())
q=pd.DataFrame(dict(kepid=s.kepid,ra=s.ra,dec=s.dec,R=s.R,M=s.M,Teff=s.Teff,kepmag=s.kepmag,parallax=s.parallax,ruwe=s.ruwe,bprp=s.bprp,G=s.phot_g_mean_mag,source_id=s.source_id,pmra=s.pmra,pmdec=s.pmdec,MK=s.MK,dcol=s.dcol,nq=s.nq,cdpp3=s.rrmscdpp03p0,nkoi=pd.to_numeric(s.nkoi,errors='coerce'),src='kepstellar+gaia')).sort_values('kepid').reset_index(drop=True); q.to_parquet(W+'stars.parquet')
# light in the habitable zone (Kopparapu 2014, Earth-mass): how many could show a planet of 1.6 Earth radii there?
L=q.R**2*(q.Teff/5772)**4; dT=q.Teff-5780; Sin=1.107+1.332e-4*dT+1.58e-8*dT**2-8.308e-12*dT**3-1.931e-15*dT**4; a=np.sqrt(L/Sin); P=365.25*np.sqrt(a**3/q.M); T14=P/np.pi*np.arcsin(q.R*1.06/(4.2083*q.M**(1/3)*P**(2/3)))*24; d=(1.6*0.0091577/q.R)**2*1e6; sn=d/(q.cdpp3*(3/T14)**.45)*np.sqrt(1300*q.nq/17/P); print('inner edge of the habitable zone, days',P.describe().round(1).to_dict()); print('stars that would show 1.6 Earth radii there at 8 sigma',int((sn>8).sum()),'at 7',int((sn>7).sum()))
