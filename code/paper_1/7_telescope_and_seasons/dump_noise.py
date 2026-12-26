# Is the light noisier near the moments when the telescope unloaded its wheels? The same dip measurement at false times, near them and far from them
import sys,json; sys.path[:0]=['/home/claude/marion/kep/code','/home/claude/marion/kep2/code']
import numpy as np,pandas as pd,ownnoise as O
D=json.load(open('/home/claude/marion/maxwell/dumps.json')); K=O.K; R=[]
for o in D:
    L=O.light(o['kic']); td=np.array(o['dumps']); du=o['du']; kn=K[(K.kepid==o['kic'])&K.kind.isin(['confirmed','candidate','eclipsing_binary','false_positive'])&K['dur'].notna()&K.T0.notna()]
    sig=[(float(a.P),float(a.T0),max(float(a.dur),1.)/24) for a in kn.itertuples()]+[(o['P'],o['T0'],du)]; bad=O.mask(L,sig)
    # false dips at every place 0.6 of a length apart, one long comb with random starts: window depth and error, then near/far
    rng=np.random.default_rng(o['kic']); z={'n':[],'f':[]}
    for k in range(12):
        P=max(1.9*du+.05,.35)*(1+rng.uniform(0,.2)); ev=O.events(L,P,rng.uniform(0,P),du,1.,bad)
        for e in ev:
            h=np.abs(td-e[1]).min()*24
            if abs(e[2])<.05 and 0<e[3]<.05: z['n' if h<6 else 'f'].append((e[2]*1e6,e[3]*1e6))
    n=np.array(z['n']); f=np.array(z['f']); g=lambda a:(np.sum(a[:,0]/a[:,1]**2)/np.sum(1/a[:,1]**2),(a[:,0]/a[:,1]).std(),1.4826*np.median(np.abs(a[:,0]/a[:,1]-np.median(a[:,0]/a[:,1]))))
    R.append((o['name'],len(n),len(f))+tuple(np.round(g(n),2))+tuple(np.round(g(f),2))); print(*R[-1],flush=True)
print('DONE')
