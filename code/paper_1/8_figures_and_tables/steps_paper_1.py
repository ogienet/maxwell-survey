# Steps behind the tables and figures of the first Maxwell paper, in the order in which they ran.
# They worked on files of the search (pixel measurements, fits, lists) that the other folders of this code make. Paths are those of the machine that ran them.
#
# Part 1 is an earlier stage. In the first measurement 17 signals lay above the limit, and this code gave them provisional numbers from 134 to 150, which were never published.
# Part 2 starts from the final measurement (4_second_check/final_strengths.py). It leaves 11 candidates, numbered anew from Maxwell-134 to Maxwell-144 in the order of their strength.


# ==================== Part 1: the earlier stage with 17 signals


# -------------------- Join both blind rounds with the list of signals that passed the raw pixels
import json,numpy as np,pandas as pd
rj=lambda fs:pd.DataFrame([json.loads(l) for f in fs for l in open(f)]); V0='/home/claude/marion/kep2/vet/'; W_='/home/claude/marion/kep2/vet2/'
A,Bm=pd.read_pickle(V0+'a.pkl'),pd.read_pickle(V0+'b.pkl'); wr=rj([f'{W_}weakout.{i}.jsonl' for i in (0,1,2)]); wi=rj([f'{W_}weakinvout.{i}.jsonl' for i in (0,1,2)]+[f'{W_}weakinvlongout.{i}.jsonl' for i in (0,1,2)])
print(len(A),len(Bm),len(wr),len(wi)); g=lambda t:t[(t.snr>=6)&(t.dchi0<16)]
real=pd.concat([g(A).assign(list='strict'),g(wr).assign(list='weaker')])[['kepid','P','T0','snr','dchi0','list']]; inv=pd.concat([g(Bm).assign(list='strict'),g(wi).assign(list='weaker')])[['kepid','P','T0','snr','dchi0','list']]
b=[0,5,20,60,100,1e4]; print('first limit, years',b); print('real',np.histogram(real.P,b)[0],len(real),'upside down',np.histogram(inv.P,b)[0],len(inv))
R1=verdicts.rows('/home/claude/skeptic/kep/'); K1=pd.read_csv(W_+'key_blind_kepler.csv'); print(list(K1.columns)); print(K1.iloc[:3].to_string()); 
r59=real[real.P<100].reset_index(drop=True); out=[]
for r in r59.itertuples():
    a=R1[(R1.kic==r.kepid)&(abs(R1.P/r.P-1)<2e-3)] if 'P' in R1 else R1[0:0]; c=B2[(B2.kepid==r.kepid)&(B2.kind=='real')&(abs(B2.Pk/r.P-1)<2e-3)]
    out.append(dict(kepid=r.kepid,P=r.P,snr=r.snr,list=r.list,first=(a.iloc[0].id if len(a) else ''),lo1=(a.iloc[0].lo if len(a) else np.nan),v1=(a.iloc[0].verdict if len(a) else ''),second=(c.iloc[0].id if len(c) else ''),lo2=(c.iloc[0].lo if len(c) else np.nan),v2=(c.iloc[0].verdict if len(c) else '')))
O=pd.DataFrame(out); O['lo']=O.lo1.fillna(O.lo2); print(len(O),'in the first round',(O['first']!='').sum(),'in the second',(O.second!='').sum(),'in neither',((O['first']=='')&(O.second=='')).sum()); print(O.sort_values('lo',ascending=False).round(3).to_string())
O.to_csv('/home/claude/marion/kep2/vet3/real59.csv',index=False)


# -------------------- Odds that the three further signals are something else than a planet
import requests,json,time
def mast(ra,dec,rad=.178412):
    out=[];pg=1
    while True:
        q={'service':'Mast.Catalogs.GaiaDR3.Cone','params':{'ra':ra,'dec':dec,'radius':rad},'format':'json','pagesize':5000,'page':pg}
        r=requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(q)},timeout=90).json(); out+=r.get('data',[]); 
        if pg>=r.get('paging',{}).get('pagesFiltered',1): return pd.DataFrame(out)
        pg+=1
for r_ in N3.itertuples():
    k=int(r_.ids.split()[1]); f=f'{G_}KIC_{k}.csv'
    if os.path.exists(f) and os.path.getsize(f)>40: print(k,'have',pd.read_csv(f).n.sum()); continue
    t=mast(r_.ra,r_.dec); t['g']=(pd.to_numeric(t.phot_g_mean_mag)*4).round()/4; t['c']=(pd.to_numeric(t.bp_rp)*4).round()/4; c=t.groupby(['g','c'],dropna=False).size().rename('n').reset_index(); c.to_csv(f,index=False); print(k,len(t),len(c))
J=[]
for a in F3:
    k=a['kepid']; s=st.loc[k]; g_=pd.read_csv(f'{G_}KIC_{k}.csv'); g_=g_[g_.g.notna()]; g_['c']=g_.c.fillna(1.); F_=np.array(a['fold']); bw=float(np.median(np.diff(F_[:,0])))*24
    J.append(dict(name=f"{k}:{a['P']:.2f}",star=f'KIC {k}',tel='Kepler',P=float(a['P']),M=a['M'],R=a['R'],Teff=a['Teff'],plx=float(s.parallax),mag=float(s.G),h=[round(float(v)*24,4) for v in F_[:,0]],d=[round(float(v)*100,6) for v in F_[:,1]],e=[round(float(v)*100*np.sqrt(max(a['chi'],1)),6) for v in F_[:,2]],exp_h=float(np.hypot(.49,bw)),bg=[[float(x),float(y),int(z)] for x,y,z in zip(g_.g,g_.c,g_.n)]))
json.dump(J,open('/home/claude/marion/kep2/vet3/fpp_in.json','w')); print([(j['name'],round(j['R'],2),round(j['plx'],2),sum(b[2] for b in j['bg'])) for j in J])
t=time.time(); p=subprocess.run([sys.executable,'/home/claude/marion/fpp/fpp_run2.py','/home/claude/marion/kep2/vet3/fpp_in.json','/home/claude/marion/kep2/vet3/fpp_out.json','2e5','2','3'],capture_output=True,text=True,cwd='/home/claude/marion/fpp'); print(p.returncode,round(time.time()-t),'s'); print(p.stdout[-900:]); print(p.stderr[-600:])
O_=json.load(open('/home/claude/marion/kep2/vet3/fpp_out.json')); lse=lambda v:(lambda m:m+np.log(np.sum(np.exp(np.array(v)-m))))(max(v)) if len(v) else -np.inf; R_=[]
for nm,seed,L,NB,share,rp,sec in O_:
    kk=lambda *a:[L[x] for x in a if x in L and np.isfinite(L[x])]; tot=lse(list(v for v in L.values() if np.isfinite(v)))
    R_.append(dict(name=nm,seed=seed,TP=np.exp(lse(kk('TP'))-tot),PTP=np.exp(lse(kk('PTP','DTP'))-tot),STP=np.exp(lse(kk('STP'))-tot),BTP=np.exp(lse(kk('BTP'))-tot),EB=np.exp(lse(kk('EB','EBx2P','PEB','PEBx2P','DEB','DEBx2P'))-tot),SEB=np.exp(lse(kk('SEB','SEBx2P'))-tot),BEB=np.exp(lse(kk('BEB','BEBx2P'))-tot),share=share,rp=rp))
FP=pd.DataFrame(R_); FP['fpp']=1-FP.TP-FP.PTP; print(FP.round(3).to_string()); g3=FP.groupby('name',sort=False).agg(fpp=('fpp','mean'),lo=('fpp','min'),hi=('fpp','max'),TP=('TP','mean'),PTP=('PTP','mean'),STP=('STP','mean'),BTP=('BTP','mean'),EB=('EB','mean'),SEB=('SEB','mean'),BEB=('BEB','mean'),share=('share','first'),rp=('rp','mean')); print(g3.round(3).to_string()); g3.to_csv('/home/claude/marion/kep2/vet3/fpp_table.csv')


# -------------------- Known planets of the nine host stars and their distance from our signals
import io
def nasa(q): r=requests.get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync',params=dict(query=q,format='csv'),timeout=90); return pd.read_csv(io.StringIO(r.text))
H9={7604328:41.0783,12116380:8.2219,10120548:11.9516,10468885:3.0609,7047824:8.4662,10064256:11.1852,10904004:3.2104,5962262:12.1835,9811915:3.4841}
koi=nasa("select kepid,kepoi_name,kepler_name,koi_disposition,koi_pdisposition,koi_period,koi_prad,koi_time0bk,koi_depth,koi_model_snr,koi_score from cumulative where kepid in (%s)"%','.join(map(str,H9))); print(koi.sort_values(['kepid','koi_period']).to_string())
ps=nasa("select pl_name,hostname,pl_orbper,pl_rade,pl_bmasse,disc_refname,disc_year,sy_pnum,st_rad,st_mass,st_teff,sy_dist from pscomppars where hostname in ('Kepler-1245','Kepler-1123','Kepler-1284','Kepler-1353','Kepler-1692','Kepler-1966','Kepler-1966 A')"); print(ps.to_string())
mr=lambda R: np.where(R<1.23,.9718*R**3.58,1.436*R**1.70) # Chen & Kipping 2017 style, rough
st_=st
for k,P in H9.items():
    M=st_.loc[k].M; mine=None
    for r in koi[(koi.kepid==k)&(koi.koi_disposition!='FALSE POSITIVE')].itertuples():
        a=lambda p:(M*(p/365.25)**2)**(1/3); R_me=1.0; m1,m2=float(mr(np.array(r.koi_prad))),float(mr(np.array(1.2))); a1,a2=sorted((a(P),a(r.koi_period))); hill=((m1+m2)*3.003e-6/(3*M))**(1/3)*(a1+a2)/2; print(k,r.kepoi_name,r.kepler_name,r.koi_disposition,round(r.koi_period,5),r.koi_prad,'period ratio',round(max(P,r.koi_period)/min(P,r.koi_period),4),'distance in Hill radii',round((a2-a1)/hill,1))


# -------------------- All checks of the 17 signals above the limit in one table
import json,numpy as np,pandas as pd
from scipy.stats import chi2 as X2
rdj=lambda f:{d['id']:d for d in map(json.loads,open(f))}
MA,NA=rdj('/home/claude/skeptic/kep/measurements.jsonl'),rdj('/home/claude/skeptic/kep/final_noise.jsonl'); MB,NB2=rdj(Fb+'measurements.jsonl'),rdj(Fb+'final_noise.jsonl')
order=[7604328,10468885,8821780,8883231,10120548,7047824,10064256,12116380,10904004,8522745,8111356,9894073,10974176,9811915,10190873,8801761,5962262]
Lf={}
for f in ('/home/claude/marion/kep2/vet2/fit.0.jsonl','/home/claude/marion/kep2/vet2/fit.1.jsonl','/home/claude/marion/kep2/vet3/fit.0.jsonl'):
    for l in open(f): a=json.loads(l); Lf[(a['kepid'],round(a['P'],2))]=a
R1i=R1.set_index('id'); B2i=B2.set_index('id'); rows=[]
for k in order:
    o=O[O.kepid==k].iloc[0]; i=o['first'] or o.second; M_=(MA if o['first'] else MB)[i]; V=(R1i if o['first'] else B2i).loc[i]; odd,ev=M_['odd'],M_['even']; f=[a for (kk,p),a in Lf.items() if kk==k and abs(p/o.P-1)<5e-3][0]
    rows.append(dict(kic=k,id=i,P=f['P'],lo=V.lo,mean=V['mean'],first=V['first'],second=V.second,d1=M_['first'][0],e1=M_['first'][1],d2=M_['second'][0],e2=M_['second'][1],half_diff=(M_['first'][0]-M_['second'][0])/np.hypot(M_['first'][1],M_['second'][1]),odd=odd[0],even=ev[0],oe=(odd[0]-ev[0])/np.hypot(odd[1],ev[1]),season_p=X2.sf(M_['season_chi2'],max(M_['season_dof'],1)),quarter_p=X2.sf(M_['quarter_chi2'],max(M_['quarter_dof'],1)),event_p=X2.sf(M_['event_chi2'],max(M_['event_dof'],1)),off=V.off,e=M_['pix']['e'],n=M_['pix']['n'],err=M_['pix']['err'],top2=M_['top2_share'],nq=M_['n_quarters'],nd=M_['n_dips'],half_way=V.half_way,Rp=f['Rp'][0],lo_=f['Rp'][1],hi_=f['Rp'][2],crowd=f['crowd'][0],ups=(NA if o['first'] else NB2)[i]['upside_down'][0]))
T17=pd.DataFrame(rows); pd.set_option('display.width',260,'display.max_columns',60); print(T17.drop(columns=['id','d1','e1','d2','e2','odd','even']).round(2).to_string()); print(T17[['kic','d1','e1','d2','e2','odd','even']].round(0).to_string())
T17.to_csv('/home/claude/marion/kep2/vet3/table17_checks.csv',index=False)


# -------------------- Count real and upside-down signals by strength, year and planet hosts
from scipy.stats import binom,poisson
Eph=pd.read_parquet('/home/claude/marion/kep2/data/kep_ephem.parquet'); s1=pd.read_parquet('/home/claude/marion/kep2/data/stars.parquet'); s2=pd.read_parquet('/home/claude/marion/kep/data/stars.parquet').reset_index(); allk=set(s1.kepid)|set(s2.kepid); koi_=Eph[Eph.src=='koi'].copy(); koi_['kind']=koi_.kind.str.lower(); hosts=set(koi_[koi_.kind.isin(['confirmed','candidate'])&koi_.kepid.isin(allk)].kepid); p_=len(hosts)/29188
print('hosts',len(hosts),'share',round(p_,4)); print('of our 17:',sum(k in hosts for k in order),'expected',round(17*p_,2),'chance',binom.sf(sum(k in hosts for k in order)-1,17,p_))
iv=B2[B2.kind=='inv']; print('upside down in round 2:',len(iv),'on hosts',iv.kepid.isin(hosts).sum(),'those that stand',iv[iv.lo>=6][['kepid','P','lo','verdict']].assign(host=lambda t:t.kepid.isin(hosts)).to_string())
print('upside down first limit all years',len(inv),'on hosts',inv.kepid.isin(hosts).sum()); print('real 59 on hosts',O.kepid.isin(hosts).sum()); 
new56=O[~O.kepid.isin([6382044,11350118])&~((O.kepid==9136993)&(abs(O.P-10.074)<.01))].copy(); new56['q1']=[('one' if (r.v1 or r.v2)=='DOUBTFUL' and r.lo>=6 else '') for r in new56.itertuples()]; print('new',len(new56),new56[new56.q1=='one'][['kepid','P','lo']].to_string())
good=new56[new56.q1=='']; 
for lim in (0,4.7,5,5.5,6,6.5,7,7.5,8,9): print(lim,'real new',(new56.lo>=lim).sum(),'more than one quarter',(good.lo>=lim).sum(),'upside down',(iv.lo>=lim).sum())
yb=[0,5,20,100]; 
for lo_,hi_ in ((0,5),(5,6),(6,7),(7,20)): print((lo_,hi_),'real',np.histogram(good[(good.lo>=lo_)&(good.lo<hi_)].P,yb)[0],'upside down',np.histogram(iv[(iv.lo>=lo_)&(iv.lo<hi_)].Pk,yb)[0])
print('hosts among real by strength',[(a,int(((good.lo>=a)&(good.lo<b)&good.kepid.isin(hosts)).sum()),int(((good.lo>=a)&(good.lo<b)).sum())) for a,b in ((0,5),(5,6),(6,7),(7,20))],'upside down',[(a,int(((iv.lo>=a)&(iv.lo<b)&iv.kepid.isin(hosts)).sum()),int(((iv.lo>=a)&(iv.lo<b)).sum())) for a,b in ((0,5),(5,6),(6,7),(7,20))])
print('false signals of round 1 (own):',R1[R1.id.isin(K1[~K1.truth.isin(['ours','koi'])].id)].merge(K1[['id','truth']],on='id')[['id','kic','P','lo','verdict','truth']].sort_values('lo',ascending=False).head(24).to_string())


# -------------------- Full table of the 17 candidates with their Maxwell numbers
T20=pd.read_csv('/home/claude/marion/kep2/nb/table20.csv').set_index('kic'); g4a=pd.read_csv('/home/claude/marion/kep2/workup/out/stars.csv').set_index('star'); g4b=pd.read_csv('/home/claude/marion/kep2/workup3/out/stars.csv').set_index('star'); g4=pd.concat([g4a,g4b]); stx=pd.read_parquet('/home/claude/marion/kep2/data/stars.parquet').set_index('kepid')
fp=pd.concat([pd.read_csv('/home/claude/marion/kep2/nb/fpp_table.csv'),pd.read_csv('/home/claude/marion/kep2/vet3/fpp_table.csv')]); fp['kic']=fp.name.str.split(':').str[0].astype(int); fp=fp.set_index('kic'); 
kep={7604328:('Kepler-1245','d'),10468885:('Kepler-1284','c'),10120548:('KOI-4451','b'),7047824:('Kepler-1353','c'),10064256:('Kepler-1692','c'),12116380:('Kepler-1123','c'),10904004:('KOI-2957','b'),9811915:('KOI-7232','b'),5962262:('Kepler-1966','c')}
out=[]
for i,k in enumerate(order):
    a=[v for (kk,p),v in Lf.items() if kk==k and abs(p/T17[T17.kic==k].P.iloc[0]-1)<5e-3][0]; s=stx.loc[k]; g=g4.loc[f'k{k}']; c=T17[T17.kic==k].iloc[0]; P=a['P']; au=(a['M']*(P/365.25)**2)**(1/3); S=a['R']**2*(a['Teff']/5772)**4/au**2; h=kep.get(k,('','b'))
    v=(R1i if c.id in R1i.index and c.id.startswith('K') else B2i).loc[c.id]
    out.append(dict(name=f'Maxwell-{134+i} {h[1]}',kic=k,known_as=h[0],tic=str(g.ids).split('TIC ')[-1],ra=s.ra,dec=s.dec,kepmag=s.kepmag,dist_pc=1000/s.parallax,R=a['R'],M=a['M'],Teff=a['Teff'],P=P,eP=a['eP'],T0=a['T0_bkjd'],eT0=a['eT0'],eT0_fit=a['eT0_fit'],T14=a['T14_h'][0],depth=a['depth'][0],k=a['k'][0],Rp=a['Rp'][0],Rlo=a['Rp'][1],Rhi=a['Rp'][2],b=a['b'][0],graz=a['graz'],au=au,S=S,ndips=a['ndips'],own1=v.own1,own2=v.own2,own3=v.own3,lo=v.lo,first=c['first'],second=c.second,off=c.off,off_err=c.err,nq=c.nq,fpp=fp.loc[k].fpp,hidden=fp.loc[k].STP,ruwe=g.ruwe,ipd=g.ipd_frac_multi_peak,sb2=g.rv_assumed_sb2,plx4=g.parallax,crowd=a['crowd'][0],first_id=c.id))
C17=pd.DataFrame(out); pd.set_option('display.width',280,'display.max_columns',70); print(C17.drop(columns=['ra','dec','M','eP','eT0_fit','k','graz']).round(3).to_string()); C17.to_csv('/home/claude/marion/maxwell/candidates17.csv',index=False)
print('ly',(C17.dist_pc.min()*3.26156).round(0),(C17.dist_pc.max()*3.26156).round(0),'Kp',C17.kepmag.min(),C17.kepmag.max(),'Teff',C17.Teff.min().round(0),C17.Teff.max().round(0),'R',C17.Rp.min().round(2),C17.Rp.max().round(2),'P',C17.P.min(),C17.P.max(),'S',C17.S.min().round(1),C17.S.max().round(0),'sum fpp',C17.fpp.sum().round(2),'depth',C17.depth.min().round(0),C17.depth.max().round(0)); print('smaller than Earth',(C17.Rp<1).sum(),'below 0.8',(C17.Rp<.8).sum())


# -------------------- Table of the signals set aside
s2x=pd.read_parquet('/home/claude/marion/kep/data/stars.parquet').reset_index().drop_duplicates('kepid').set_index('kepid'); print([c for c in s2x.columns][:30]); rowsA=[]
for k,P in sa if 'sa' in globals() else []: pass
sa=[(7009179,2.9079),(7983449,3.3726),(8564020,11.7409),(6715368,2.7679),(6366817,1.673),(6224166,.872),(9174862,3.2966),(9701450,11.0655),(3534089,42.898),(11393970,5.632),(9136993,3.243),(8702130,4.753)]
for k,P in sa:
    o=O[(O.kepid==k)&(abs(O.P/P-1)<3e-3)].iloc[0]; i=o['first'] or o.second; m=(MA if o['first'] else MB)[i]; fit=[v for (kk,p),v in Lf.items() if kk==k and abs(p/P-1)<3e-3]; s=stx.loc[k] if k in stx.index else s2x.loc[k]
    rowsA.append(dict(kic=k,ra=round(float(s.ra),5),dec=round(float(s.dec),5),kepmag=float(s.kepmag),kind='orange' if k in stx.index else 'red',P=round(m['P1'],5),T0=round(m['t1'],3),length_h=round(m['length_best_h'],2),depth_ppm=round(m['depth_ppm']),depth_err=round(m['err_ppm']),n_dips=m['n_dips'],quarters=m['n_quarters'],weakest=round(o.lo,2),host=k in hosts,Rp=round(fit[0]['Rp'][0],2) if fit else None))
SA=pd.DataFrame(rowsA).sort_values('weakest',ascending=False); print(SA.to_string()); SA.to_csv('/home/claude/marion/maxwell/set_aside.csv',index=False)


# -------------------- Known planets of the same stars, sized with our star radii
kk_=nasa("select kepid,kepoi_name,koi_disposition,koi_period,koi_ror,koi_prad,koi_model_snr from cumulative where koi_disposition in ('CONFIRMED','CANDIDATE')"); al=pd.concat([stx[['R','M','Teff']],s2x.loc[[k for k in s2x.index if k not in stx.index],['R','M','Teff']]]); kk_=kk_[kk_.kepid.isin(al.index)].copy(); kk_=kk_.join(al,on='kepid'); kk_['Rp']=kk_.koi_ror*kk_.R/0.0091577; kk_['au']=(kk_.M*(kk_.koi_period/365.25)**2)**(1/3); kk_['S']=kk_.R**2*(kk_.Teff/5772)**4/kk_.au**2; print(len(kk_),kk_.kepid.nunique()); q=kk_[(kk_.Rp<3)&(kk_.Rp>0)]; print('known below 3 Earth radii',len(q),'below 1',(kk_.Rp<1).sum(),'below 0.8',(kk_.Rp<.8).sum(),'S range',q.S.quantile([.02,.5,.98]).round(1).tolist()); print(kk_.koi_disposition.value_counts().to_dict())
kk_[['kepid','kepoi_name','koi_disposition','koi_period','Rp','S']].to_csv('/home/claude/marion/maxwell/known_planets_same_stars.csv',index=False)
# which light do the 17 get, and the inner edge of the habitable zone for comparison
print(C17[['name','Rp','S','Teff']].round(2).to_string())


# -------------------- Which pictures of the 17 stars are drawn out, and how faint they reach
rowsP=[]
for f in FN+FN3:
    d=pickle.load(open(f,'rb')); k=int(d['star'][1:])
    if k not in order: continue
    if 'cut3' in f:
        s_=[]
        for r in d['refs'][:160]:
            im=r[3].astype(float)-d['sky']
            if im.shape!=(111,111) or not np.isfinite(im[45:66,45:66]).all(): continue
            c=im[45:66,45:66]; yy,xx=np.mgrid[-10:11,-10:11]; w=np.clip(c,0,None)*(np.hypot(xx,yy)<9); w[w<.03*w.max()]=0; mx,my=(w*xx).sum()/w.sum(),(w*yy).sum()/w.sum(); s_.append([(w*(xx-mx)**2).sum()/w.sum(),(w*(yy-my)**2).sum()/w.sum(),(w*(xx-mx)*(yy-my)).sum()/w.sum()])
        a,b_,c_=np.median(s_,0); t=np.sqrt((a-b_)**2/4+c_*c_); sh=(len(s_),round(float(np.sqrt(a/2+b_/2+t)),2),round(float(np.sqrt(max(a/2+b_/2-t,0))),2))
    else: sh=shape(d)
    zp=rn.zero_point(d['frame']); p,reach,_=rn.peaks(d,zp); star=[TT for TT in [rn.f146_ab(*JHk[d['star']])] ][0] if d['star'] in JHk else None
    rowsP.append(dict(kic=k,frame=d['frame'],date='Oct 9' if '0108701' in d['frame'] else 'Nov 3',n=sh[0],along=sh[1],across=sh[2],ratio=round(sh[1]/sh[2],2),zp=zp,star=star,**{f'r{x}':v for x,v in reach.items()}))
PF=pd.DataFrame(rowsP); tm=pd.read_csv('/home/claude/marion/kep2/nb/tmass.csv'); tm['sid']=tm.source_id.astype(str); Sg=pd.read_csv('/home/claude/marion/kep2/workup/out/stars.csv',dtype={'gaia':str}).set_index('star')
def t146(k):
    if f'k{k}' in JHk: return rn.f146_ab(*JHk[f'k{k}'])
    x=tm[tm.sid==Sg.gaia[f'k{k}']].iloc[0]; return rn.f146_ab(x.j_m,x.h_m)
PF['star']=[t146(k) for k in PF.kic]
for x in (0.5,1,1.5,2,3,4): PF[f'c{x}']=PF[f'r{x}']-PF.star
print(PF[['kic','frame','date','n','along','across','ratio','star']+[f'c{x}' for x in (0.5,1,1.5,2,3,4)]].round(2).to_string()); g=PF[~PF.frame.str.contains('0108702031001001023_0002')]; print('pictures',len(PF),PF.date.value_counts().to_dict(),'stars',PF.kic.nunique()); print('median reach',{x:round(float(g[f'c{x}'].median()),1) for x in (0.5,1,1.5,2,3,4)}); print('ratio Oct',PF[PF.date=='Oct 9'].ratio.min(),PF[PF.date=='Oct 9'].ratio.max(),'Nov',PF[PF.date=='Nov 3'].ratio.min(),PF[PF.date=='Nov 3'].ratio.max()); PF.to_csv('/home/claude/marion/maxwell/roman_pictures.csv',index=False)


# -------------------- Compare all our signals with the strongest periods of Caceres et al. (2019)
SA=pd.read_csv('/home/claude/marion/maxwell/set_aside.csv'); C17=pd.read_csv('/home/claude/marion/maxwell/candidates17.csv'); rowsV=[]
for k,P,n in [(r.kic,r.P,r.name) for r in C17.itertuples()]+[(r.kic,r.P,'aside') for r in SA.itertuples()]:
    try:
        r=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':'J/AJ/158/58/table3','-out.max':'5','-out':'KIC,PerTCF,TCF-S/N,TCF-Dep,TCF-Har,RF-Prob,PerKOI','KIC':str(k)},timeout=60); L_=[x for x in r.text.split('\n') if x and not x.startswith('#')]; d=[x for x in L_ if x.strip().startswith(str(k)) or x.strip().split('\t')[0].strip()==str(k)]; v=[y.strip() for y in d[0].split('\t')] if d else None
        rowsV.append((n,k,round(P,5),v,round(float(v[1])/P,4) if v and v[1] else None))
    except Exception as e: rowsV.append((n,k,round(P,5),repr(e)[:80],None))
for x in rowsV: print(x)


# -------------------- What the neighbor of Maxwell-134 would be as a companion of the star
rows_=[l.split() for l in open('/home/claude/marion/known/raw/zen/24851371/data__EEM_dwarf_UBVIJHK_colors_Teff.txt') if l[:1] in 'KM' and len(l.split())>30 and l.split()[0].endswith('V')]
g=lambda x: float(x) if x.strip('.') not in ('',) else np.nan
D_=pd.DataFrame([dict(sp=r[0],T=g(r[1]),R=g(r[6]),MG=g(r[13]),JH=g(r[19]),HK=g(r[20]),MJ=g(r[21]),MK=g(r[22])) for r in rows_]).dropna(); D_['MH']=D_.MK+D_.HK; D_['AB']=[rn.f146_ab(a,b) for a,b in zip(D_.MJ,D_.MH)]
p0=D_.iloc[(D_['T']-5071.9).abs().argmin()]; M_=D_[D_['T']<4000].sort_values('AB'); t=p0.AB+3.78; f_=lambda c: float(np.interp(t,M_.AB,M_[c])); dG=f_('MG')-p0.MG; print(p0.to_dict()); print('neighbor as a companion: T',round(f_('T')),'R',round(f_('R'),3),'dG',round(dG,2))
for dk in (dG,dG+.2,dG+.4): need=411.8e-6*10**(.4*dk); print('needed dimming',round(100*need,1),'%','planet radius',round(np.sqrt(need)*f_('R')*109.2,1))
print('if it has the color of the star:',round(100*411.8e-6*10**(.4*3.78),2),'%')
# phase against Kepler-16
Pk,Tk=41.077587,132.65763; a=C17.iloc[0]; n=np.round((a['T0']-Tk)/Pk); print('days after the eclipse',round((a['T0']-Tk)%Pk,2),'difference of the years in minutes',round((a.P-Pk)*1440,1),'+-',round(a.eP*1440,1))


# ==================== Part 2: the final list of 11 candidates


# -------------------- Count signals above the limit under the three outlier rules
rows=[json.loads(l) for f in glob.glob('/home/claude/skeptic/kep_sym/out.*.jsonl') for l in open(f)]; T_=[]
for o in rows:
    d={'id':o['id'],'rd':o['rd']}
    for m in ('asis','swapped','even'):
        v=[o[m][x][2] for x in ('mine','photometer','weighted')]; d[m]=min(v); d[m+'_mean']=float(np.mean(v)); d[m+'_out']=o[m+'_out']; d[m+'_sp']=o[m]['mine'][3]
    T_.append(d)
T_=pd.DataFrame(T_).merge(s2.rename(columns={'round':'rd'}),on=['rd','id'],how='left'); T_['pub']=T_.strength_weakest
fg=T_[(T_.kind.isin(['new signal of the search','signal in the light turned upside down']))&(T_.quarters>1)]; print(len(fg), fg.tag.value_counts().to_dict())
for m in ('pub','asis','swapped','even'):
    a_=fg[fg.tag=='real'][m]; b_=fg[fg.tag=='inv'][m]; print(m,'| real >=7:',(a_>=7).sum(),' 6.5-7:',((a_>=6.5)&(a_<7)).sum(),' 6-6.5:',((a_>=6)&(a_<6.5)).sum(),'| upside down >=7:',(b_>=7).sum(),' 6.5-7:',((b_>=6.5)&(b_<7)).sum(),' 6-6.5:',((b_>=6)&(b_<6.5)).sum(),' strongest',np.sort(b_.values)[::-1][:5].round(2))
print('ratio even/asis: real 17',(fg[fg.maxwell_name.notna()].even/fg[fg.maxwell_name.notna()].asis).median().round(3),' real others',(fg[(fg.tag=='real')&fg.maxwell_name.isna()].even/fg[(fg.tag=='real')&fg.maxwell_name.isna()].asis).median().round(3),' upside down',(fg[fg.tag=='inv'].even/fg[fg.tag=='inv'].asis).median().round(3))
print('ratio swapped/asis: real 17',(fg[fg.maxwell_name.notna()].swapped/fg[fg.maxwell_name.notna()].asis).median().round(3),' real others',(fg[(fg.tag=='real')&fg.maxwell_name.isna()].swapped/fg[(fg.tag=='real')&fg.maxwell_name.isna()].asis).median().round(3),' upside down',(fg[fg.tag=='inv'].swapped/fg[fg.tag=='inv'].asis).median().round(3))
print('asis/pub scatter',(fg.asis/fg['pub']).std().round(3),(fg.asis/fg['pub']).median().round(3))
print(fg[fg.tag=='real'].sort_values('even',ascending=False)[['star_kic','period_d','maxwell_name','nasa_planet_or_candidate_at_star','pub','asis','swapped','even','even_mean','asis_out','even_out']].head(34).round(2).to_string())


# -------------------- What is known about the two stars behind the five left-out signals; signals by length of the year
kk=pd.read_csv('/home/claude/marion/kep2/data/kep_known2.csv'); ep=pd.read_parquet('/home/claude/marion/kep2/data/kep_ephem.parquet')
for k in (10002261,9838975): print(k); print(kk[kk.kepid==k].to_string()); print(ep[ep.kepid==k][['kepid','P','T0','depth','snr','src','kind']].to_string())
lst=[(10002261,12.71),(9838975,18.69),(9838975,9.35)]; print([((li.kepid==k)&(np.abs(li.P/p-1)<.01)).any() for k,p in lst])
print('mirrored <100 d in second check by years:',np.histogram(fg[fg.tag=='inv'].period_d,[0,5,20,60,100])[0],' real:',np.histogram(fg[(fg.tag=='real')&(fg.period_d<100)].period_d,[0,5,20,60,100])[0],' twelve:',np.histogram(r12.period_d,[0,5,20,60,100])[0]); x=fg[(fg.tag=='inv')&(fg.period_d<5)]; print(x[['kic_true','period_d','f_weak','strength_weakest']].to_string()); x=fg[(fg.tag=='real')&(fg.period_d<5)]; print(x.sort_values('f_weak',ascending=False)[['kic_true','period_d','f_weak','maxwell_name']].to_string())


# -------------------- All counts for the text from the final measurement
time.sleep(5); print(open('/home/claude/marion/maxwell/neighbor134.log').read()[-3000:])
C17=pd.read_csv('/home/claude/marion/maxwell/candidates17.csv'); G2=fin2(); print(len(G2)); s2=pd.read_csv(R_+'data_release_1/second_check_1.csv')
s2['kic_true']=np.where(s2.star_kic>1e8,s2.star_kic-100000000,s2.star_kic); s2['tag']=np.where(s2.kind.str.contains('upside'),'inv','real'); ho=set(kk[kk.kind.isin(['confirmed','candidate'])].kepid)
B_=s2.rename(columns={'round':'rd'}).merge(G2,on=['rd','id'],how='left'); B_['host']=B_.kic_true.isin(ho); assert B_.g_weak.notna().sum()==160
own=[]
for r in B_.itertuples(): own.append(get(r.kic_true,r.period_d,r.tag)[2])
B_['own1st']=own
H_=B_[(B_.kind.isin(['new signal of the search','signal in the light turned upside down']))&(B_.quarters>1)&(B_.period_d<100)]; R54=H_[H_.tag=='real'].sort_values('g_weak',ascending=False); I75=H_[H_.tag=='inv'].sort_values('g_weak',ascending=False); print(len(R54),len(I75))
F11=R54[R54.g_weak>=7]; M15=R54[(R54.g_weak>=6)&(R54.g_weak<7)]; L28=R54[R54.g_weak<6]; print('real',len(F11),len(M15),len(L28),'hosts',F11.host.sum(),M15.host.sum(),L28.host.sum()); print('upside down',(I75.g_weak>=7).sum(),((I75.g_weak>=6)&(I75.g_weak<7)).sum(),(I75.g_weak<6).sum(),'hosts',I75.host.sum(),I75[I75.host][['kic_true','period_d','g_weak']].values)
print('strongest upside down',I75.g_weak.head(6).round(3).tolist()); print('by years: upside down <5 d',(I75.period_d<5).sum(),'11 <5 d',(F11.period_d<5).sum(),(F11.period_d.between(5,20)).sum(),(F11.period_d>20).sum())
from scipy.stats import binom; p_=904/29188; print('expected of 11',round(11*p_,2),'chance of 5 or more',binom.sf(4,11,p_),'| of 15',round(15*p_,2),binom.sf(3,15,p_))
for n,x in (('11',F11),('15',M15),('28',L28),('75',I75)): print(n,'first program',x.own1st.min().round(2),x.own1st.median().round(2),x.own1st.max().round(2),'| final',x.g_weak.min().round(2),x.g_weak.median().round(2),x.g_weak.max().round(2),'| ratio median',(x.g_weak/x.own1st).median().round(2))
x=B_[B_.star_kic.isin(r17.star_kic)&(B_.maxwell_name.notna())]; print('the 17: change of the weakest value, median',(x.g_weak/x.strength_weakest).median().round(3),'range',(x.g_weak/x.strength_weakest).min().round(3),(x.g_weak/x.strength_weakest).max().round(3),'| upside down',(I75.g_weak/I75.strength_weakest).median().round(3))
x=B_[B_.kind.str.contains('NASA')]; print('NASA six',x.g_weak.round(2).tolist()); x=B_[B_.kind.str.startswith('false')]; print('false of round 1',x.g_weak.max().round(2))
B_.to_pickle('/home/claude/marion/maxwell/final160.pkl')


# -------------------- How likely is the faint star next to Maxwell-134 as the source of the dips?
code='''import sys,json,numpy as np; sys.path.insert(0,'/home/claude/marion/fpp'); import fpp_run2 as F
J=json.load(open('/home/claude/marion/kep2/nb/fpp_in.json')); c=[x for x in J if x['name'].startswith('7604328')][0]; print({k:(v if not isinstance(v,list) else len(v)) for k,v in c.items()})
fr=10**(-.4*(20.11316-15.380137)); print('share of the light',round(fr,5))
def run(M,R,T,scale,N,seed):
    np.random.seed(seed); t=np.array(c['h'],float)/24; f=1+np.array(c['d'],float)/100/scale; s=float(np.median(c['e']))/100/scale
    A=(t,f,s,c['P'],M,R,T); k=dict(N=N,parallel=True,mission='Kepler',exptime=float(c['exp_h'])/24,nsamples=9); r=F.ml.lnZ_TTP(*A,0.,**k); e=F.ml.lnZ_TEB(*A,0.,**k)
    return float(r['lnZ']),float(e[0]['lnZ']),float(e[1]['lnZ']),float(np.ravel(r['R_p'])[0])
N=300000
for sd in (1,2,3):
    a=run(c['M'],c['R'],c['Teff'],1.,N,sd); print('the star itself: planet, pair, pair with twice the year',np.round(a,2),flush=True)
    for M,R,T in ((.6,.6,4000),(.8,.77,5000),(1.,1.05,5700)):
        b=run(M,R,T,fr,N,sd+10); q=np.exp(np.array(b[:3])-a[0]); print('  neighbor with mass',M,'lnZ',np.round(b,2),'| odds against a planet of the star: planet of the neighbor',f'{q[0]:.2e}','pair',f'{q[1]:.2e}','pair twice the year',f'{q[2]:.2e}','| sum times the place (2.2 sigma)',f'{q.sum()*np.exp(-2.2**2/2):.2e}',flush=True)
'''
open('/home/claude/marion/maxwell/code/neighbor_odds_134.py','w').write(code); subprocess.Popen(f'nice -n 5 {sys.executable} /home/claude/marion/maxwell/code/neighbor_odds_134.py > /home/claude/marion/maxwell/neighbor134.log 2>&1',shell=True,start_new_session=True)
od=pd.read_csv(R_+'data_release_1/odds_1.csv'); print(od.round(4).to_string()); time.sleep(8); print(open('/home/claude/marion/maxwell/neighbor134.log').read()[-1500:]); print([l for l in open('/home/claude/marion/maxwell/gaia4.log').read().split('\n') if l[:1].isdigit() or 'DONE' in l][-3:])


# -------------------- All neighbors of the 11 stars from Gaia DR4 and Roman, tested against the place of the dips
g4=pd.read_csv('/home/claude/marion/maxwell/gaia_dr4_neighbors.csv',low_memory=False); print(sorted(g4.kic.unique()), len(g4))
NM={7604328:'Maxwell-134 d',10120548:'Maxwell-135 b',10468885:'Maxwell-136 c',8883231:'Maxwell-137 b',8821780:'Maxwell-138 b',9894073:'Maxwell-139 b',7047824:'Maxwell-140 c',10904004:'Maxwell-141 b',8801761:'Maxwell-142 b',8111356:'Maxwell-143 b',8522745:'Maxwell-144 b'}
print(F11[['kic_true','g_weak']].round(4).to_string()); assert F11.kic_true.tolist()==list(NM)
P9=B_[B_.maxwell_name.notna()].set_index('kic_true'); nr=pd.read_csv(R_+'data_release_1/roman_neighbors_1.csv'); rows=[]
for k in NM:
    x=g4[g4.kic==k].copy(); t=x.iloc[np.hypot(x.east,x.north).argmin()]; p=P9.loc[k]; e0,n0,er=p.place_east_arcsec,p.place_north_arcsec,p.place_error_arcsec; own=np.hypot(e0,n0)/er; dep=p.g_depth
    used=set()
    for s in x.itertuples():
        if s.source_id==t.source_id: continue
        E,N=s.east-t.east,s.north-t.north; sep=np.hypot(E,N)
        if sep>9: continue
        dG=s.phot_g_mean_mag-t.phot_g_mean_mag; ro=nr[(nr.star_kic==k)]; j=None
        if len(ro):
            d=np.hypot(ro.east_arcsec-E,ro.north_arcsec-N); j=d.idxmin() if d.min()<.45 else None
        if j is not None: used.add(j)
        dpm=np.hypot(s.pmra-t.pmra,s.pmdec-t.pmdec); epm=np.hypot(np.hypot(s.pmra_error,s.pmdec_error),.03) if np.isfinite(s.pmra) else np.nan
        rows.append(dict(name=NM[k],star_kic=k,distance_arcsec=sep,east_arcsec=E,north_arcsec=N,gaia_dr4=str(s.source_id),fainter_by_mag_g=dG,fainter_by_mag_f146=nr.fainter_by_mag_f146[j] if j is not None else np.nan,seen_by='Gaia and Roman' if j is not None else 'Gaia',dplx_sigma=(s.parallax-t.parallax)/np.hypot(s.parallax_error,t.parallax_error),dpm=dpm,dpm_sigma=dpm/epm,need=dep*1e-6/10**(-.4*dG)*100,excl=np.sqrt(max(np.hypot(e0-E,n0-N)**2/er**2-own**2,0))))
    for j,q in nr[nr.star_kic==k].iterrows():
        if j in used: continue
        rows.append(dict(name=NM[k],star_kic=k,distance_arcsec=q.distance_arcsec,east_arcsec=q.east_arcsec,north_arcsec=q.north_arcsec,gaia_dr4='',fainter_by_mag_g=np.nan,fainter_by_mag_f146=q.fainter_by_mag_f146,seen_by='Roman',dplx_sigma=np.nan,dpm=np.nan,dpm_sigma=np.nan,need=dep*1e-6/10**(-.4*q.fainter_by_mag_f146)*100,excl=np.sqrt(max(np.hypot(e0-q.east_arcsec,n0-q.north_arcsec)**2/er**2-own**2,0))))
N11=pd.DataFrame(rows).sort_values(['star_kic','distance_arcsec']); N11['o']=N11.name; N11=N11.sort_values(['o','distance_arcsec']).drop(columns='o').reset_index(drop=True); print(N11.round(2).to_string()); print(N11.seen_by.value_counts().to_dict(),'within 5″',(N11.distance_arcsec<=5).sum(), N11[N11.distance_arcsec<=5].seen_by.value_counts().to_dict(),'stars with Roman neighbors',N11[N11.seen_by.str.contains('Roman')].name.nunique(),'weakest exclusions',N11.excl.sort_values().head(5).round(2).tolist())


# -------------------- The table of the 11 candidates with their new numbers
def pe(v,e,mind=0):
    e=float(e); d=max(mind,int(-np.floor(np.log10(e)))+1); q=int(round(e*10**d))
    if q>=100: d-=1; q=int(round(e*10**d))
    return f'{v:.{d}f}({q})'
F_=B_.set_index('id'); k11=list(NM); BK=F11.set_index('kic_true')
C11=C17.loc[k11].reset_index(); C11['name']=[NM[k] for k in C11.kic]; C11['num']=C11.name.str.extract(r'(\d+)')[0].astype(int)
for a,b_ in (('own1','g_own'),('own2','g_nasa'),('own3','g_wt'),('lo','g_weak')): C11[a]=[BK.loc[k,b_] for k in k11]
C11['h1']=[BK.loc[k,'h1'] for k in k11]; C11['e1']=[BK.loc[k,'e1'] for k in k11]; C11['h2']=[BK.loc[k,'h2'] for k in k11]; C11['e2']=[BK.loc[k,'e2'] for k in k11]; C11['host']=C11.kic.isin(ho); C11['evidence']=np.where(C11.host,'fair','thin'); C11['known_as']=C11.known_as.fillna('')
C11['half_diff']=(C11.h2-C11.h1)/np.hypot(C11.e1,C11.e2)
print(C11[['name','kic','known_as','P','Rp','Rlo','Rhi','S','lo','evidence','fpp','ndips','nq','h1','e1','h2','e2','half_diff','off','off_err','ruwe','dist_pc','kepmag','Teff']].round(2).to_string())
print('Rp',C11.Rp.min().round(2),C11.Rp.max().round(2),'smaller than Earth',(C11.Rp<1).sum(),'P',C11.P.min(),C11.P.max(),'S',C11.S.min().round(1),C11.S.max().round(0),'fpp',C11.fpp.min().round(3),C11.fpp.max().round(3),'sum',C11.fpp.sum().round(2),'ly',(C11.dist_pc*3.26156).min().round(0),(C11.dist_pc*3.26156).max().round(0),'offset max',C11.off.max().round(2),'err',C11.off_err.min().round(2),C11.off_err.max().round(2),'depth',C11.depth.min().round(0),C11.depth.max().round(0),'ruwe max',C11.ruwe.max())
o11=od[od.star_kic.isin(k11)]; print('companion planet',o11.planet_of_the_unseen_companion.sum().round(2),'star with companion',o11.planet_of_the_star_with_unseen_companion.sum().round(2),'pairs max',(o11.eclipsing_pair+o11.eclipsing_pair_companion+o11.eclipsing_pair_background).max().round(4))
t20=pd.read_csv('/home/claude/marion/kep2/nb/table20.csv'); print('first look-up covered',sorted(t20.kic.tolist())); print('set aside',M15.kic_true.tolist(),'not covered',[k for k in M15.kic_true if k not in t20.kic.tolist() and k not in C17.index])
C11.to_csv('/home/claude/marion/maxwell/candidates11.csv',index=False)


# -------------------- Write the tables of candidates and of signals set aside
import shutil
DR=R_+'data_release_1/'; os.makedirs('/home/claude/marion/maxwell/old17',exist_ok=True)
for f in glob.glob(DR+'*')+[R_+'candidates.csv',R_+'signals_set_aside.csv']: shutil.copy(f,'/home/claude/marion/maxwell/old17/')
tic=pd.read_csv('/home/claude/marion/maxwell/old17/candidates.csv').assign(kic=lambda d:d.star.str.extract(r'(\d+)')[0].astype(int)).set_index('kic').tic
note={134:'a star 1.0 arcsec away is excluded as the source of the dips at 1.9 sigma only; Gaia DR4 has it 4.7 mag fainter and moving in another way; year agrees with the eclipses of Kepler-16 within a minute, probably by chance',135:'the other candidate of the star is not confirmed by NASA',138:'no Roman picture',139:'light is lost 1.0 +- 0.4 arcsec from the star; Caceres et al. (2019, VizieR J/AJ/158/58) have the same year as strongest period of the star, but not as a candidate',141:'the other candidate of the star is not confirmed by NASA; one moment near BKJD 200.5 is far too bright and widens the scatter of the single dips',142:'light is lost 0.8 +- 0.4 arcsec from the star; both neighbors within 3.2 arcsec are excluded at 4.3 and 8.3 sigma',144:'no Roman picture'}
def cand_table(C): 
    return pd.DataFrame(dict(name=C.name,list='main',data_release='Maxwell 1',star='KIC '+C.kic.astype(str),also_known_as=C.known_as,tic=[tic[k] for k in C.kic],telescope='Kepler',ra_deg=C.ra.round(6),dec_deg=C.dec.round(6),position_epoch=2016.0,magnitude=C.kepmag,distance_pc=C.dist_pc.round(1),star_radius_sun=C.R.round(3),star_mass_sun=C.M.round(3),star_teff_k=C.Teff.round(0).astype(int),gaia_dr4_ruwe=C.ruwe.round(3),period_d=C.P.round(7),period_err_d=C.eP.round(7),t0_bjd_tdb=(C['T0']+2454833).round(4),t0_err_d=C.eT.round(4),transit_length_h=C.T14.round(2),depth_ppm=C.depth.round(1),planet_radius_earth=C.Rp.round(3),radius_err_up=(C.Rhi-C.Rp).round(3),radius_err_down=(C.Rp-C.Rlo).round(3),impact_parameter=C.b.round(2),light_earth=C.S.round(2),habitable_zone='no',transits_measured=C.ndips,quarters=C.nq,strength_weakest=C.lo.round(2),strength_own_pixels=C.own1.round(2),strength_nasa_pixels=C.own2.round(2),strength_weighted=C.own3.round(2),strength_first_half=(C.h1/C.e1).round(2),strength_second_half=(C.h2/C.e2).round(2),place_offset_sigma=C.off.round(2),place_error_arcsec=C.off_err.round(2),odds_not_a_planet_of_this_star=C.fpp.round(3),odds_hidden_companion=C.hidden.round(3),nasa_planet_or_candidate_at_star=np.where(C.host,'yes','no'),evidence=C.evidence,new_as_far_as_we_know='yes',status='candidate, not confirmed',note=[note.get(n,'') for n in C.num]))
cand=cand_table(C11); cand.to_csv(R_+'candidates.csv',index=False); cand.to_csv(DR+'maxwell_candidates_1.csv',index=False)
# signals set aside
so=pd.read_parquet('/home/claude/marion/kep2/data/stars.parquet').set_index('kepid'); sr=pd.read_parquet('/home/claude/marion/kep/data/stars.parquet'); sr=sr.set_index('kepid' if 'kepid' in sr else 'tid'); os_=pd.read_csv('/home/claude/marion/maxwell/set_aside.csv').set_index('kic')
KA_={12116380:'Kepler-1123',5962262:'Kepler-1966',10064256:'Kepler-1692',9811915:'KOI-7232'}
why={9811915:'below 7 sigma; planet star, probably real; nine quarters of light',12116380:'below 7 sigma; planet star, but the dips in the second half of the four years are more than twice as deep as in the first (3.6 sigma)',7009179:'below 7 sigma; close double star (Gaia RUWE 10)',10190873:'below 7 sigma; three other stars have clocks that agree in part',7983449:'below 7 sigma; the year is a fifth of the 16.9 days in which the star turns',10064256:'below 7 sigma; planet star, probably real',8564020:'below 7 sigma',5962262:'below 7 sigma; planet star, probably real; the star is probably a close double (Gaia RUWE 2.67, LAMOST)',10974176:'below 7 sigma',9174862:'below 7 sigma',6366817:'below 7 sigma; only NASA\'s lists and Caceres et al. (2019) were searched for earlier reports',6715368:'below 7 sigma; Roman shows a faint star 1.0 arcsec away',11393970:'below 7 sigma; only NASA\'s lists and Caceres et al. (2019) were searched for earlier reports',9701450:'below 7 sigma',6224166:'below 7 sigma; Caceres et al. (2019, VizieR J/AJ/158/58) have the same year as strongest period of the star; only NASA\'s lists and that table were searched for earlier reports',9136993:'light from a single quarter only; star of Marion-G31',8702130:'light from a single quarter only; set aside in the first Marion paper too'}
one=B_[(B_.kind=='new signal of the search')&(B_.quarters==1)]; print(one[['kic_true','period_d','g_weak']].to_string()); rows=[]
for r in pd.concat([M15,one]).itertuples():
    k=r.kic_true; s=so.loc[k] if k in so.index else sr.loc[k]; mag=s.kepmag if 'kepmag' in s and np.isfinite(s.kepmag) else os_.loc[k].kepmag
    if k in C17.index: c=C17.loc[k]; P,T0,L,Rp,eP,eT=c.P,c['T0'],c.T14,c.Rp,c.eP,c.eT
    else: a=os_.loc[k]; a=a.iloc[0] if isinstance(a,pd.DataFrame) else a; P,T0,L,eP,eT=a.P,a['T0'],a.length_h,np.nan,np.nan; Rp=np.sqrt(max(r.g_depth,0)*1e-6)*s.R*109.08
    rows.append(dict(kic=k,known_as=KA_.get(k,''),ra=s.ra,dec=s.dec,mag=mag,typ='orange dwarf' if k in so.index else 'red dwarf',P=P,eP=eP,T0=T0,eT=eT,L=L,depth=r.g_depth,err=r.g_err,Rp=Rp,n=r.g_n,q=r.quarters,weak=r.g_weak,host='yes' if k in ho else 'no',why=why[k]))
SA=pd.DataFrame(rows); print(SA.drop(columns='why').round(4).to_string())
pd.DataFrame(dict(star='KIC '+SA.kic.astype(str),also_known_as=SA.known_as,ra_deg=SA.ra.round(5),dec_deg=SA.dec.round(5),magnitude=SA.mag.round(3),star_type=SA.typ,period_d=SA.P.round(6),period_err_d=SA.eP.round(6),t0_bjd_tdb=(SA['T0']+2454833).round(3),t0_err_d=SA.eT.round(4),transit_length_h=SA.L.round(2),depth_ppm=SA.depth.round(0).astype(int),depth_err_ppm=SA.err.round(0).astype(int),planet_radius_earth_about=SA.Rp.round(2),dips=SA.n,quarters=SA.q,strength_weakest=SA.weak.round(2),nasa_planet_or_candidate_at_star=SA.host,why=SA.why)).to_csv(R_+'signals_set_aside.csv',index=False); shutil.copy(R_+'signals_set_aside.csv',DR+'signals_set_aside_1.csv'); SA.to_csv('/home/claude/marion/maxwell/set_aside17.csv',index=False)


# -------------------- Draw the strengths and the folded dips of the final list
import os,sys
try:
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    print("figure helpers not loaded"); apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}
import matplotlib.pyplot as plt
os.chdir('/home/claude/results')
b=np.arange(3.5,9.01,.5); w=.42; c=b[:-1]+.25; a=np.histogram(R54[R54.host].g_weak,b)[0]; o=np.histogram(R54[~R54.host].g_weak,b)[0]; u=np.histogram(I75.g_weak,b)[0]; print('bins',b[:-1]); print('planet stars',a,a.sum()); print('other stars',o,o.sum()); print('upside down',u,u.sum()); assert a.sum()+o.sum()==54 and u.sum()==75
apply_figure_style(sizes=(9,8,7.2)); fig,ax=plt.subplots(figsize=(6.5,3.35)); m=o>0; ax.bar(c[m],o[m],width=w,color='#8FB4D9',edgecolor='#2F5F8F',lw=.7,label='real signal, star without known planets'); m=a>0; ax.bar(c[m],a[m],width=w,bottom=o[m],color='#C9623F',edgecolor='#6E2510',lw=.7,hatch='///',label='real signal, star with a known planet or candidate'); m=u>0; ax.bar(c[m],-u[m],width=w,color='#D9D9D9',edgecolor='#6B6B6B',lw=.7,label='signal in the light turned upside down')
top=max((a+o).max(),16); ax.axhline(0,color='#222222',lw=.8); ax.plot([7,7],[-29,12.0],color='#222222',lw=1,ls=(0,(4,3))); ax.text(7.07,-24.4,'limit for a Maxwell number',fontsize=7.6,ha='left',va='bottom'); ax.set_xlim(3.4,9.1); ax.set_ylim(-29,22); ax.set_yticks([-20,-10,0,10,20]); ax.set_yticklabels(['20','10','0','10','20'])
ax.set_xlabel("Strength of the dips in the star's own noise (σ), weakest of three measurements"); ax.set_ylabel('Number of signals'); ax.legend(loc='upper right',fontsize=7.4,handlelength=1.4,borderaxespad=.2)
# Shows: Strength of Kepler signals: mirrored histogram, strength across, number of signals up (real) and down (upside down). Above 7 sigma stand 11 real signals, 5 of them at stars with known planets, and none from the light turned upside down.
# Changed: all values come from the final measurement, which treats bright and dark exposures alike and cuts out the dips of known planets.
# Methods:
# 1. Both groups come from the same search and passed the same first limits in the raw pixels, with years below 100 days.
# 2. A second program measured every signal in three ways of adding up the pixels and compared it with 10,000 false clocks in the light of the same star.
# 3. The figure uses the smallest of the three values for each signal.
# 4. Two real signals seen in one quarter only, two that others had reported and one Marion candidate are left out.
# 5. Bars are half a sigma wide.
fig.savefig('maxwell_strengths.png'); check_figure(fig,'maxwell_strengths.png',final_width_in=6.5,min_pt=7); plt.close(fig)
sys.path.insert(0,'/home/claude/marion/maxwell/code'); import importlib,fig_folds; importlib.reload(fig_folds)
FF=fig_folds.fits(['/home/claude/marion/kep2/vet2/fit.0.jsonl','/home/claude/marion/kep2/vet2/fit.1.jsonl','/home/claude/marion/kep2/vet3/fit.0.jsonl']); T_f=C11[['name','kic','P','Rp']]
# Shows: Folded dips of the 11 Maxwell candidates: one panel each, hours from mid-transit across, change in brightness in parts per million up, with the fitted transit as a line.
# Changed: only the 11 candidates of the final list, with their new numbers.
# Methods:
# 1. Light comes from Kepler's raw pixels, added up in our own apertures.
# 2. Slow changes were taken out with a straight line through the light on both sides of each dip.
# 3. All transits were laid on top of each other with the fitted year and averaged in 21 steps of time.
# 4. Error bars are one sigma, widened where the points scatter more than their errors.
# 5. The line is the best transit model with the star's density as a guide, averaged over the exposure time of 29.4 minutes.
fig=fig_folds.draw(T_f,FF,'maxwell_dips.png',ncol=4,w=6.9,h=1.35); check_figure(fig,'maxwell_dips.png',final_width_in=6.9,min_pt=6.8); plt.close(fig)


# -------------------- Draw the strengths once more, and size against light for the 11 candidates
apply_figure_style(sizes=(9,8,7.2)); fig,ax=plt.subplots(figsize=(6.5,3.35)); m=o>0; ax.bar(c[m],o[m],width=w,color='#8FB4D9',edgecolor='#2F5F8F',lw=.7,label='real signal, star without known planets'); m=a>0; ax.bar(c[m],a[m],width=w,bottom=o[m],color='#C9623F',edgecolor='#6E2510',lw=.7,hatch='///',label='real signal, star with a known planet or candidate'); m=u>0; ax.bar(c[m],-u[m],width=w,color='#D9D9D9',edgecolor='#6B6B6B',lw=.7,label='signal in the light turned upside down')
ax.axhline(0,color='#222222',lw=.8); ax.plot([7,7],[-27,12.0],color='#222222',lw=1,ls=(0,(4,3))); ax.text(7.07,-22.4,'limit for a Maxwell number',fontsize=7.6,ha='left',va='bottom'); ax.set_xlim(3.4,9.1); ax.set_ylim(-27,25); ax.set_yticks([-20,-10,0,10,20]); ax.set_yticklabels(['20','10','0','10','20'])
ax.set_xlabel("Strength of the dips in the star's own noise (σ), weakest of three measurements"); ax.set_ylabel('Number of signals'); ax.legend(loc='upper right',fontsize=7.4,handlelength=1.4,borderaxespad=.2)
# Shows: Strength of Kepler signals: mirrored histogram, strength across, number of signals up (real) and down (upside down). Above 7 sigma stand 11 real signals, 5 of them at stars with known planets, and none from the light turned upside down.
# Changed: more room between the legend and the line of the limit.
# Methods:
# 1. Both groups come from the same search and passed the same first limits in the raw pixels, with years below 100 days.
# 2. A second program measured every signal in three ways of adding up the pixels and compared it with 10,000 false clocks in the light of the same star.
# 3. The figure uses the smallest of the three values for each signal.
# 4. Two real signals seen in one quarter only, two that others had reported and one Marion candidate are left out.
# 5. Bars are half a sigma wide.
fig.savefig('maxwell_strengths.png'); check_figure(fig,'maxwell_strengths.png',final_width_in=6.5,min_pt=7); plt.close(fig)
q=pd.read_csv('/home/claude/marion/maxwell/known_planets_same_stars.csv'); print(q.columns.tolist(),len(q)); cs=[x for x in q.columns if x.lower() in ('s','rp')]; print(cs)
hm=C11.host.values; apply_figure_style(sizes=(9,8,7.4)); fig,ax=plt.subplots(figsize=(6.5,3.8)); sc_=ax.scatter(q.S if 'S' in q else q.light_earth,q.Rp if 'Rp' in q else q.planet_radius_earth,s=6,color='#C9CFD6',lw=0,zorder=1,label='planets and candidates that NASA lists around the same stars')
t=C11[~hm]; ax.errorbar(t.S,t.Rp,yerr=[t.Rp-t.Rlo,t.Rhi-t.Rp],fmt='s',ms=7,mfc='none',mec='#1F5C99',mew=1.3,ecolor='#1F5C99',elinewidth=.8,zorder=3,label='Maxwell candidate, star without known planets')
t=C11[hm]; ax.errorbar(t.S,t.Rp,yerr=[t.Rp-t.Rlo,t.Rhi-t.Rp],fmt='o',ms=4.2,color='#B4431F',elinewidth=.8,zorder=4,label='Maxwell candidate, star with a known planet or candidate')
pos={134:(6.0,1.93),135:(26.5,1.33),136:(222,1.02),137:(66,1.45),138:(17.3,1.0),139:(500,1.05),140:(39,1.62),141:(104,.52),142:(265,.49),143:(136,.88),144:(580,.86)}
for r in C11.itertuples():
    n=int(r.num); ax.annotate(str(n),(r.S,r.Rp),xytext=pos[n],textcoords='data',fontsize=7.6,ha='center',va='center',zorder=5,arrowprops=dict(arrowstyle='-',lw=.5,color='#444444',shrinkA=1,shrinkB=3.4),bbox=dict(boxstyle='square,pad=.08',fc='white',ec='none',alpha=.85))
ax.set_xscale('log'); ax.set_xlim(2000,.3); ax.set_ylim(.4,3.0); ax.set_xticks([1000,100,10,1]); ax.set_xticklabels(['1,000','100','10','1']); ax.set_xlabel('Light that the planet gets (Earth = 1)'); ax.set_ylabel('Radius (Earth = 1)'); h,l=ax.get_legend_handles_labels(); ax.legend(h,l,loc='lower left',bbox_to_anchor=(0,1.005),fontsize=7.4,handletextpad=.4,borderaxespad=.1,labelspacing=.3)
# Shows: Size and light of the 11 Maxwell candidates: scatter plot, light from the star across (falling to the right), radius up, against known planets of the same stars. Six of the 11 are smaller than Earth; the smallest has 0.63 and the largest 1.83 Earth radii.
# Changed: only the 11 candidates of the final list, with their new numbers.
# Methods:
# 1. Light follows from the star's radius and temperature and the size of the orbit.
# 2. Radii of the 11 come from transit fits to Kepler's raw pixels; the bars hold 68% and include 4% for the star's radius.
# 3. Known planets and candidates come from NASA's Kepler table of December 2026, with NASA's radius ratios and our star radii. Larger ones than 3 Earth radii lie outside the plot.
# 4. The numbers are Maxwell numbers.
fig.savefig('maxwell_sizes.png'); check_figure(fig,'maxwell_sizes.png',final_width_in=6.5,min_pt=7); plt.close(fig)


# -------------------- Draw Roman's pictures with the final numbers
src2=cell("Draw Roman's pictures again"); print([v for v in ('d1','d2','c1','c2','rn') if v in globals()]); i=src2.index("fig,ax=plt.subplots(1,3"); print(src2[i-200:i+40])
exec(src2[:src2.index("i_=5;")])
i_=5; ref=d2['refs'][i_]; imr=ref[3].astype(float); cr=rn.center(np.where(np.isfinite(imr),imr-d2['sky'],np.nan),55,55); print('stars',d1.get('star'),d2.get('star'),'comparison star',i_,ref[:3],np.round(cr,2))
apply_figure_style(sizes=(9,8,7.4)); fig,ax=plt.subplots(1,3,figsize=(6.5,2.35))
show(ax[0],d1['im'],d1['sky'],c1,d1['M'],[(.68,-.85,'1.1″',(15,9))],'Maxwell-134'); show(ax[1],d2['im'],d2['sky'],c2,d2['M'],[(1.19,.03,'1.2″',(17,-4)),(-1.75,-2.60,'3.1″',(19,2))],'Maxwell-142'); show(ax[2],imr,d2['sky'],cr,d2['M'],[],'Another star, same picture')
fig.subplots_adjust(.005,.01,.995,.90,.04)
# Shows: Roman pictures of two candidates and a comparison star: three square pictures 9 arcseconds wide, bright is dark. Maxwell-134 has a faint neighbor 1.1 arcseconds away, Maxwell-142 has neighbors at 1.2 and 3.1 arcseconds.
# Changed: the second candidate has its final number, Maxwell-142.
# Methods:
# 1. The pictures are single 28.5-second exposures of the Roman Space Telescope in the filter F146 from October 9, 2026, cut out around the stars.
# 2. Neighbors were found by turning each picture by 180 degrees about the star and subtracting it.
# 3. The third panel is a star of like brightness in the same picture as Maxwell-142. Its second image left of the center shows that the telescope moved during the exposure.
# 4. Brightness is on a logarithmic scale; white centers are overexposed.
fig.savefig('maxwell_roman.png'); check_figure(fig,'maxwell_roman.png',final_width_in=6.5,min_pt=7); plt.close(fig)


# -------------------- Shared clocks, wheel unloading and seasons for the 11 candidates
E=pd.read_parquet('/home/claude/marion/kep2/data/kep_ephem.parquet'); E=E[(E.P>0)&E.T0.notna()].copy(); E['T']=np.where(E['T0']>50000,E['T0']-54833.,E['T0']); kp=E.kepid.values; EP=E.P.values; ET=E['T'].values; RAT=(1,2,.5,3,1/3,4,.25,1.5,2/3); print(len(E),E.kepid.nunique())
rng=np.random.default_rng(7); tot_h=0; tot_c=0.
for r in C11.itertuples():
    k,P,eP,T0,du=r.kic,r.P,r.eP,r.T0,r.T14/24; tolt=max(.04,.5*du); ms=match(k,P,eP,T0,du,tolt); h={x[0] for x in ms}; c=[]
    for _ in range(200):
        P_=P*(1+rng.uniform(.002,.03)*rng.choice([-1,1])); c.append(len({x[0] for x in match(k,P_,eP,T0+rng.uniform(0,P_),du,tolt)}))
    tot_h+=len(h); tot_c+=np.mean(c); print(r.name,k,'others with this clock',len(h),ms[:3],'by chance',round(np.mean(c),2))
print('sum',tot_h,'by chance',round(tot_c,1))
x=T17[T17.kic.isin(k11)] if 'T17' in globals() else pd.read_csv('/home/claude/marion/kep2/vet3/table17_checks.csv'); T17=pd.read_csv('/home/claude/marion/kep2/vet3/table17_checks.csv'); x=T17[T17.kic.isin(k11)]; print('odd-even max',x.oe.abs().max().round(2),'half way max',x.half_way.abs().max().round(2),'top2',x.top2.max(),'final half way',BK.g_half.abs().max().round(2))
# test of the wheel-unloading moments and the seasons for the 11
D0=json.load(open('/home/claude/marion/maxwell/dumps.json')); se=[json.loads(json.dumps(y)) for p in (0,1) for y in json.load(open(f'/home/claude/marion/maxwell/season.{p}.json'))]; se={y['name']:y for y in se}; kk17=dict(zip(C17.name,C17.index)); rows=[]
for o in D0:
    if o['kic'] not in NM: continue
    y=se[o['name']]; ev=o['ev']; q=np.array([int(e[4]) for e in ev])%4; s4=[cb([e for e,g in zip(ev,q) if g==j]) for j in range(4)]
    rows.append(dict(name=NM[o['kic']],star_kic=o['kic'],dips=len(ev),share_within_6_h_of_an_unloading=round(y['share_near'],3),share_by_chance=round(y['share_chance'],3),strength_without_these_dips=round(y['far_formal'],2),strength_all=round(y['strength_formal'],2),near_minus_far_sigma=round(y['near_far_own'],2),**{f'season_{j+1}_ppm':round(s4[j][0],1) for j in range(4)},**{f'season_{j+1}_err':round(s4[j][1],1) for j in range(4)},chance_of_such_seasons=round(y['p_season'],3)))
TC=pd.DataFrame(rows).sort_values('name'); print(TC.to_string()); TC.to_csv(DR+'telescope_clock_and_seasons_1.csv',index=False)


# -------------------- Write the other tables of the data release for the final list
new_name=lambda k: NM.get(int(k),'')
# second check: all 160
S=pd.read_csv('/home/claude/marion/maxwell/old17/second_check_1.csv'); S['kic']=np.where(S.star_kic>1e8,S.star_kic-100000000,S.star_kic).astype(int); S=S.merge(B_[['rd','id','g_own','g_nasa','g_wt','g_weak','g_depth','g_err','g_n','g_half','own1st','cut']].rename(columns={'rd':'round'}),on=['round','id'],how='left'); assert S.g_weak.notna().all()
S['star_kic']=S.kic; S['nasa_planet_or_candidate_at_star']=np.where(S.kic.isin(ho),'yes','no'); ours=(S.kind=='new signal of the search'); S['maxwell_name']=[new_name(k) if o and k in NM and not (k==9136993) else '' for k,o in zip(S.kic,ours)]; assert (S.maxwell_name!='').sum()==11
S=S.rename(columns={'strength_own_pixels':'first_strength_own_pixels','strength_nasa_pixels':'first_strength_nasa_pixels','strength_weighted':'first_strength_weighted','strength_weakest':'first_strength_weakest','strength_mean':'first_strength_mean','strength_first_half':'first_strength_first_half','strength_second_half':'first_strength_second_half','depth_ppm':'first_depth_ppm','depth_err_ppm':'first_depth_err_ppm'})
S['strength_own_pixels']=S.g_own.round(2); S['strength_nasa_pixels']=S.g_nasa.round(2); S['strength_weighted']=S.g_wt.round(2); S['strength_weakest']=S.g_weak.round(2); S['depth_ppm']=S.g_depth.round(1); S['depth_err_ppm']=S.g_err.round(1); S['half_way_sigma']=S.g_half.round(2); S['strength_in_our_first_program']=S.own1st.round(2); S['known_planets_cut_out_d']=[' '.join(str(v) for v in c) if isinstance(c,list) else '' for c in S.cut]
cols=['round','id','star_kic','kind','maxwell_name','nasa_planet_or_candidate_at_star','period_d','t0_bkjd','dips','quarters','depth_ppm','depth_err_ppm','strength_weakest','strength_own_pixels','strength_nasa_pixels','strength_weighted','half_way_sigma','known_planets_cut_out_d','strength_in_our_first_program','first_strength_weakest','first_strength_own_pixels','first_strength_nasa_pixels','first_strength_weighted','first_strength_mean','first_strength_first_half','first_strength_second_half','first_depth_ppm','first_depth_err_ppm','dip_half_way_sigma','place_east_arcsec','place_north_arcsec','place_error_arcsec','place_offset_sigma','verdict','why']
print([c for c in S.columns if c not in cols]); S=S[cols].rename(columns={'dip_half_way_sigma':'first_half_way_sigma'}); S.to_csv(DR+'second_check_1.csv',index=False); print(S.head(3).T.to_string())
# counts by score: signals with the clock of a known object of the same star are left out on both sides
CS=pd.DataFrame([dict(light='real, not on NASA\'s lists',score_6_6=353,score_6_8=154,score_7_0=64,score_7_5=13,score_8_0=5,score_9_0=0),dict(light='upside down',score_6_6=421-5,score_6_8=162-5,score_7_0=63-5,score_7_5=16-5,score_8_0=6-4,score_9_0=4-4)]); CS.to_csv(DR+'counts_by_score_1.csv',index=False); print(CS.to_string())
print(rp[rp.kind=='upside down'].shape, rp[(rp.kind=='upside down')&(rp['list']=='score 7 or more')].shape)
# folded dips
fd=pd.read_csv('/home/claude/marion/maxwell/old17/folded_dips_1.csv'); mp={C17.loc[k,'name']:NM[k] for k in NM}; fd=fd[fd.name.isin(mp)].copy(); fd['name']=fd.name.map(mp); fd=fd.sort_values(['name','hours']); fd.to_csv(DR+'folded_dips_1.csv',index=False)
rpc=pd.read_csv('/home/claude/marion/maxwell/old17/roman_pictures_1.csv'); rpc['name']=[new_name(k) for k in rpc.star_kic]; rpc=rpc.sort_values(['name','star_kic','picture'],key=lambda c:c.replace('','~') if c.name=='name' else c); rpc.to_csv(DR+'roman_pictures_1.csv',index=False)
n1=N11.copy().rename(columns=dict(dpm='moves_relative_to_the_star_mas_per_year',dpm_sigma='motion_differs_sigma',dplx_sigma='parallax_differs_sigma',need='needed_dimming_percent',excl='excluded_sigma')).round(2); n1.to_csv(DR+'neighbors_1.csv',index=False); 
if os.path.exists(DR+'roman_neighbors_1.csv'): os.remove(DR+'roman_neighbors_1.csv')
o1=pd.read_csv('/home/claude/marion/maxwell/old17/odds_1.csv'); o1['name']=[new_name(k) for k in o1.star_kic]; o1=o1.sort_values(['name','star_kic'],key=lambda c:c.replace('','~') if c.name=='name' else c); o1.to_csv(DR+'odds_1.csv',index=False)
cc=pd.read_csv('/home/claude/marion/maxwell/old17/compared_with_caceres_2019.csv'); print(cc.columns.tolist()); nmcol=[c for c in cc.columns if 'name' in c]; kc=[c for c in cc.columns if 'kic' in c.lower()][0]
for c in nmcol: cc[c]=[new_name(k) for k in cc[kc]]
cc.to_csv(DR+'compared_with_caceres_2019.csv',index=False); print(cc.head(3).to_string())
for f in glob.glob(R_+'light_curves/*'):
    k=int(re.search(r'kic_(\d+)',f).group(1)); t=R_+'light_curves/'+(f'maxwell_{NM[k].split("-")[1].split()[0]}_kic_{k}.csv.gz' if k in NM else f'set_aside_kic_{k}.csv.gz')
    if f!=t: os.rename(f,t+'.tmp')
for f in glob.glob(R_+'light_curves/*.tmp'): os.rename(f,f[:-4])
print(sorted(os.listdir(R_+'light_curves'))); print(sorted(os.listdir(DR)))


# -------------------- Facts for the text: Roman's reach, Kepler-16, scores of the 11
x=rpc[rpc.name!='']; print(len(x),x.name.nunique(),x.date.value_counts().to_dict(),'missing',sorted(set(C11.name)-set(x.name))); c_=['reach_mag_at_0.5_arcsec','reach_mag_at_1_arcsec','reach_mag_at_1.5_arcsec','reach_mag_at_2_arcsec']; print(x.groupby('date')[c_].agg(['min','median','max']).round(1).T.to_string()); print('drawn out',x.groupby('date').drawn_out.agg(['min','max']).to_string()); print(x[['name','date','drawn_out']+c_].round(1).to_string())
# transit times known to? step; uncertainties of T0 for Kepler-16 comparison
k16=E[E.kepid==12644769][['P','T0','src','kind','depth']]; print(k16.to_string()); r=C11.iloc[0]; print('Maxwell-134 d',r.P,r.eP,r['T0'],r.eT)
for p0,t0,nm in ((41.077588,None,''),):
    for q in k16.itertuples():
        n=round((r['T0']-q.T0)/r.P); print(q.src,q.kind,round(q.P,5),'our dip comes',round((r['T0']-q.T0)%q.P,2),'d after')
print('scores of the 11 in the search: 7 or more:',[NM[k] for k in NM if ((rp.star_kic==k)&(rp['list']=='score 7 or more')&(np.abs(rp.period_d/C11.set_index('kic').P[k]-1)<.002)).any()]); print('dips of known planets that fall on ours', [ (o_['kic'],np.round(o_['share_on_known'],2)) for f in glob.glob('/home/claude/skeptic/kep_sym/masked.*.jsonl') for o_ in map(json.loads,open(f)) if o_['kic'] in NM and o_['known']])
print('three times strengths: scatter',[(NM[o_['kic']],np.round(o_['scatter'],2).tolist()) for f in glob.glob('/home/claude/skeptic/kep_sym/masked.*.jsonl') for o_ in map(json.loads,open(f)) if o_['kic'] in NM])


# -------------------- Facts for the text: known planets of the stars, limits of the sample, halves of KIC 12116380
for c in Cc:
    if str(c['metadata'].get('run',{}).get('description')).startswith('Known planets of the nine host'):
        for o_ in c['outputs']: print(''.join(o_.get('text',''))[:5200])
print(open('/home/claude/marion/kep2/code/make_sample.py').read()[600:2600])
x=B_[B_.kic_true.isin([12116380,9811915,10064256,5962262])&(B_.kind=='new signal of the search')]; print(x[['kic_true','h1','e1','h2','e2','g_weak']].round(1).to_string()); y=x[x.kic_true==12116380].iloc[0]; print('halves differ',round((y.h2-y.h1)/np.hypot(y.e1,y.e2),2),'ratio',round(y.h2/y.h1,2)); print(T17[T17.kic==12116380][['d1','e1','d2','e2']])


# -------------------- Which limits did the sample of orange dwarfs have?
sO=pd.read_parquet('/home/claude/marion/kep2/data/stars.parquet'); print(len(sO),'kepmag',sO.kepmag.min(),sO.kepmag.max(),'median',sO.kepmag.median(),'parallax min',sO.parallax.min(),'nq min',sO.nq.min(),'Teff',sO.Teff.min(),sO.Teff.max(),'R',sO.R.min(),sO.R.max())
ps_=pd.read_parquet('/home/claude/marion/kep2/data/presel.parquet'); print(len(ps_),ps_.columns.tolist()[:40]); 
for c in ('kepmag','teff','logg','jmag'): 
    if c in ps_: print(c,ps_[c].min(),ps_[c].max())
gx=pd.concat([pd.read_csv(f) for f in sorted(glob.glob('/home/claude/marion/kep2/data/gx/*.csv'))],ignore_index=True); m_=gx[gx.source_id.isin(sO.source_id)]; print(len(gx),'S/N of parallax min',(m_.parallax/m_.parallax_error).min()); print(open('/home/claude/marion/kep2/code/match_rev.py').read()[:1800])


# ==================== Part 3: tests and corrections after a fresh reader had checked the text


# -------------------- Recompute the numbers behind the reader's points
s=sc.copy(); s['gain']=s.strength_weakest/s.strength_in_our_first_program-1
real=s[(s.kind=='new signal of the search')|(s.maxwell_name.notna())]; print(s.kind.value_counts().to_dict())
ud=s[s.kind.str.contains('upside')&(s['round']==2)]; print('upside down round 2',len(ud))
new=s[s.kind.str.startswith('new signal')]; print(len(new), new.quarters.min(), new.period_d.max()); n54=new[(new.quarters>1)&(new.period_d<100)]; print('54?',len(n54))
g=lambda q: (len(q),round(100*q.gain.median(),1),q.gain.isna().sum())
print('11',g(s[s.maxwell_name.notna()]),'54',g(n54),'weaker <6',g(n54[n54.strength_weakest<6]),'6-7',g(n54[(n54.strength_weakest>=6)&(n54.strength_weakest<7)]),'ud',g(ud),'ud>=6',g(ud[ud.strength_weakest>=6]))
from scipy.stats import mannwhitneyu, poisson, chi2
print(mannwhitneyu(n54.gain.dropna(),ud.gain.dropna(),alternative='greater'))
print('upside down top',ud.sort_values('strength_weakest',ascending=False)[['star_kic','period_d','strength_weakest','strength_in_our_first_program','gain']].head(9).to_string()); print('real around 6 and 7',n54.sort_values('strength_weakest',ascending=False)[['star_kic','period_d','strength_weakest','gain','nasa_planet_or_candidate_at_star']].iloc[8:32].to_string())
ci=lambda k:(chi2.ppf(.025,2*k)/2 if k else 0,chi2.ppf(.975,2*k+2)/2); print('95% for 4:',ci(4),'for 0:',chi2.ppf(.95,2)/2)
rx1=pd.read_csv(D+'raw_pixels_1.csv'); print(rx1.columns.tolist()); 
print(open(D+'telescope_clock_and_seasons_1.csv').read())


# -------------------- Base rate of planet stars among similar stars, ratios of years, and shares of fake planets
st1=pd.read_parquet('/home/claude/marion/kep2/data/stars.parquet'); st0=pd.read_parquet('/home/claude/marion/kep/data/stars.parquet'); print(st1.columns.tolist()); print(st0.columns.tolist())
KN=pd.read_csv('/home/claude/marion/kep2/data/kep_known2.csv'); H=set(KN[KN.kind.isin(['confirmed','candidate'])].kepid)
a=pd.concat([st1,st0[~st0.kepid.isin(st1.kepid)] if 'kepid' in st0 else st0.reset_index()],ignore_index=True); print(len(a)); a['host']=a.kepid.isin(H)
mg='kepmag' if 'kepmag' in a else 'kmag'; print(a[[mg]].describe().T.to_string()); print('all',a.host.mean().round(4),a.host.sum())
q=[c for c in a.columns if re.search('(?i)quart|nq|obs|nqtr',c)]; print(q)
sel=a[a[mg].between(14.4,16.0)]; print('mag 14.4-16.0',len(sel),sel.host.mean().round(4))
for c in q:
    try: s2=sel[sel[c]>=14]; print(c,len(s2),s2.host.mean().round(4))
    except Exception as e: print(c,e)
# ratios of the five years to the years of the known planets
for r in C11[C11.known_as!=''].itertuples():
    for k in KN[(KN.kepid==r.kic)&KN.kind.isin(['confirmed','candidate'])].itertuples():
        x=max(r.P,k.P)/min(r.P,k.P); print(r.name,r.P,k.name,k.P,'ratio',round(x,4),'drift over 1400 d in units of P_known',round(abs(x-round(x))/x,4))
# shares of Table 2 at the size and year of each candidate
F_={'0.5-0.7':[20,8,3,1,0],'0.7-1.0':[53,32,17,6,2],'1.0-1.4':[76,66,50,29,10],'1.4-2.0':[85,77,67,53,26],'2.0-3.0':[88,79,73,64,35]}
rb=[.5,.7,1.,1.4,2.,3.]; pb=[.8,3,10,30,100,400]; T2=np.array(list(F_.values()))
for r in C11.itertuples(): print(r.name,round(r.Rp,2),round(r.P,2),T2[np.digitize(r.Rp,rb)-1,np.digitize(r.P,pb)-1])


# -------------------- Does Maxwell-134 d meet the transits of the known planets of its star?
k=KN[(KN.kepid==7604328)&KN.kind.isin(['confirmed','candidate'])]; print(k.to_string())
r=C11.iloc[0]; P,T0=r.P,r.T0; print(P,T0,r.T14)
n=np.arange(-20,20); t=T0+n*P; t=t[(t>131)&(t<1591)]; print(len(t),'predicted dips of d in the four years')
for q in k.itertuples():
    d=(t-q.T0+q.P/2)%q.P-q.P/2; print(q.name,'dips of d within reach of its transits:',(np.abs(d)<(q.dur if q.dur>1 else q.dur*24)/48+r.T14/48+.02).sum(), np.round(d*24,1))
# own check: how strong is d in our own light with and without those near transits of c
sys.path[:0]=['/home/claude/marion/kep/code','/home/claude/marion/kep2/code']
import ownnoise as O
L=O.light(7604328); sig=[(float(a_.P),float(a_.T0),max(float(a_.dur),1.)/24) for a_ in k.itertuples()]; e1=O.events(L,P,T0,r.T14/24,1.,None); e2=O.events(L,P,T0,r.T14/24,1.,O.mask(L,sig)); print('all',len(e1),[round(x,2) if x==x else x for x in O.comb(e1)[:2]],'known planets cut out',len(e2),[round(x,6) for x in O.comb(e2)[:2]])
cut={c[0] for c in e1}-{c[0] for c in e2}; print('dips lost to the cut',len(cut),sorted(cut)); print('those dips alone',[round(x,6) for x in O.comb([x for x in e1 if x[0] in cut])[:2]] if len(cut)>2 else '')


# -------------------- How often do random starting times meet the unloading moments as often as Maxwell-135 b?
x135=[x for x in DJ if x['kic']==10120548][0]; dm=np.sort(np.array(x135['dumps'])); ev=np.array([e[1] if not isinstance(e,dict) else e.get('t') for e in x135['ev']],float); print(len(dm),len(ev),np.median(np.diff(dm)))
near=lambda t: np.min(np.abs(t[:,None]-dm[None,:]),1)<.25
print('share real',near(ev).mean())
rng=np.random.default_rng(5); P=x135['P']; n=np.round((ev-x135['T0'])/P); sh=[]
for _ in range(20000):
    t=ev+rng.uniform(0,P); t=np.where(t>ev.max()+P/2,t-len(np.arange(n.min(),n.max()+1))*P,t); sh.append(near(t).mean())
sh=np.array(sh); print('random starts: share of 31% or more',(sh>=near(ev).mean()-1e-9).mean().round(3),'mean',sh.mean().round(3))
# look-elsewhere: the 11 candidates together
p11=[]
for x in DJ:
    if x['kic'] not in set(C11.kic): continue
    e_=np.array([e[1] for e in x['ev']],float); d_=np.sort(np.array(x['dumps'])); nr=lambda t:np.min(np.abs(t[:,None]-d_[None,:]),1)<.25; s0_=nr(e_).mean(); q=[]
    for _ in range(3000):
        t=e_+rng.uniform(0,x['P']); q.append(nr(t).mean())
    p11.append((x['kic'],round(s0_,3),round((np.array(q)>=s0_-1e-9).mean(),3)))
print(p11)
# distances of the dips of Maxwell-134 d near unloading moments
x134=[x for x in DJ if x['kic']==7604328][0]; print(len(x134['ev']), x134['ev'][:2])


# -------------------- Correct the table of signals set aside
# Table of the signals set aside: every radius from the depth of the same row
SA=pd.read_csv('/home/claude/marion/maxwell/set_aside17.csv'); SA['known_as']=SA.known_as.fillna(''); Rst=ast_.R
newR=np.array([109.08*float(Rst[k_])*np.sqrt(d_*1e-6) for k_,d_ in zip(SA.kic,SA.depth)]); print(pd.DataFrame(dict(kic=SA.kic,old=SA.Rp.round(2),new=newR.round(2))).to_string())
SA['Rp']=newR; SA['why']=[str(w).replace('(3.6 sigma)','(3.2 sigma)').replace('close double star (Gaia RUWE 10)','probably a close double star (Gaia RUWE 10)') for w in SA.why]; SA.to_csv('/home/claude/marion/maxwell/set_aside17.csv',index=False)
for f in (R_+'signals_set_aside.csv',D+'signals_set_aside_1.csv'):
    t=pd.read_csv(f); assert (t.star.str[4:].astype(int).values==SA.kic.values).all(); t['planet_radius_earth_about']=newR.round(2); t['why']=[w.replace('(3.6 sigma)','(3.2 sigma)').replace('; close double star (Gaia RUWE 10)','; probably a close double star (Gaia RUWE 10)') for w in t.why]; t.to_csv(f,index=False)
print(pd.read_csv(D+'signals_set_aside_1.csv')[['star','planet_radius_earth_about','why']].to_string()[:3000]); print(open(R_+'signals_set_aside.csv').read()==open(D+'signals_set_aside_1.csv').read())
# Roman pictures: at half an arcsecond the drawn-out pictures of October tell nothing
rp=pd.read_csv(D+'roman_pictures_1.csv'); print(rp.columns.tolist())


# -------------------- Correct the Roman table, add the chance column, and write the table of fake planets
rp.loc[rp.date=='2026-10-09','reach_mag_at_0.5_arcsec']=np.nan; rp.to_csv(D+'roman_pictures_1.csv',index=False); print(rp.groupby('date')['reach_mag_at_0.5_arcsec'].agg(['count','min','max']))
c11=rp[rp.name.notna()]; sharp=set(c11[c11.date=='2026-11-03'].name); allp=set(c11.name); print('sharp',sorted(sharp),'only October',sorted(allp-sharp),'none',sorted(set(C11.name)-allp))
v=c11[c11.date=='2026-11-03']['reach_mag_at_0.5_arcsec']; print('reach at half an arcsecond, November, 11 candidates',v.min(),v.max())
tc=pd.read_csv(D+'telescope_clock_and_seasons_1.csv'); pm=dict((k_,p_) for k_,_,p_ in p11); 
if 'chance_of_such_a_share' not in tc: tc.insert(tc.columns.get_loc('share_by_chance')+1,'chance_of_such_a_share',[float(pm[k_]) for k_ in tc.star_kic])
tc.to_csv(D+'telescope_clock_and_seasons_1.csv',index=False); print(tc.iloc[:,:9].to_string())
rows=[]; found=[[.32,.19,.09,.02,.00],[.69,.52,.33,.12,.04],[.92,.87,.68,.49,.25],[.97,.95,.89,.84,.68],[.99,.99,.97,.99,.97]]; strict=[[.20,.08,.03,.01,.00],[.53,.32,.17,.06,.02],[.76,.66,.50,.29,.10],[.85,.77,.67,.53,.26],[.88,.79,.73,.64,.35]]; num=[[224,225,182,215,215],[251,229,223,221,210],[269,210,179,195,208],[250,219,201,214,214],[284,282,236,255,264]]
for i_ in range(5):
    for j_ in range(5): rows.append(dict(radius_from=rb[i_],radius_to=rb[i_+1],year_from_d=pb[j_],year_to_d=pb[j_+1],fake_planets=num[i_][j_],share_found=found[i_][j_],share_within_all_limits=strict[i_][j_]))
fk=pd.DataFrame(rows); print(fk.fake_planets.sum(),(fk.share_found*fk.fake_planets).sum()/fk.fake_planets.sum(),(fk.share_within_all_limits*fk.fake_planets).sum()/fk.fake_planets.sum(), (np.array(strict)*100).round().astype(int).tolist()==T2.tolist()); fk.to_csv(D+'fake_planets_1.csv',index=False)
