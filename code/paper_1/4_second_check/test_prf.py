import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from keplib import *
sig, stars, gaia = load_inputs()
for kic in [int(a) for a in sys.argv[1:]]:
    t=time.time()
    qs=load_star(kic); mean_images(qs)
    st=gaia[kic]; ratio=np.array([10**(-0.4*(s['g']-st[0]['g'])) for s in st])
    for Q in qs: Q.pos=star_pixels(Q,st,None)
    print('KIC',kic,'n gaia',len(st),'G',st[0]['g'],'bright neighbours',[(round(s['e'],1),round(s['n'],1),round(s['g'],1)) for s in st[1:] if s['g']<st[0]['g']+4])
    for sn in sorted(set(Q.season for Q in qs)):
        g=[Q for Q in qs if Q.season==sn]
        r=fit_season(g,st,ratio)
        for Q in g:
            pk=Q.model_t.max()
            sky=Q.M@Q.dxy
            print(f"  s{sn} q{Q.q:2d} n{Q.x.size} rms/peak {np.sqrt(np.mean(Q.resid**2))/pk:.4f} max {np.abs(Q.resid).max()/pk:.4f} shift E {sky[0]:+.2f} N {sky[1]:+.2f} flux {Q.flux[0]:.0f} const/peak {Q.const/pk:+.4f} neigh share in opt {Q.model_n[Q.opt].sum()/max(1,(Q.model_n+Q.model_t)[Q.opt].sum()):.3f} posx {Q.pos[0][0]+Q.dxy[0]:.2f} y {Q.pos[0][1]+Q.dxy[1]:.2f}")
        print('    shape', np.round(g[0].shape,3).tolist(), 'nfev', r.nfev, 'cost', round(r.cost,3))
    print('  time',round(time.time()-t,1))
