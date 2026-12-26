# How likely is the faint star next to Maxwell-134 as an eclipsing pair and the source of the dips? TRICERATOPS with that star alone
import sys,json,numpy as np; sys.path.insert(0,'/home/claude/marion/fpp'); import fpp_run2 as F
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
