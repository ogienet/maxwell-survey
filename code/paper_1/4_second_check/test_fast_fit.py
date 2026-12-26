"""Checks the fast window fit against direct sums and times both."""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from keplib import *
sig, stars, gaia = load_inputs()
qs=load_star(7604328); mean_images(qs); fit_images(qs, gaia[7604328])
for Q in qs[:4]:
    w=Q.good.astype(np.uint8); pick_aperture(Q,w,2.6/24,9.0,2); light_curve(Q)
    for (h,wd,od) in ((2.6,13,3),(1.1,4.5,1),(1.3,9,2)):
        T,X,H=template(h/24,wd,od)
        a=ses_slow(Q.f,w,T,X,H,MININ,MINSIDE); t=time.time(); a=ses_slow(Q.f,w,T,X,H,MININ,MINSIDE); t1=time.time()-t
        b=ses(Q.f,w,T,X,H,MININ,MINSIDE); t=time.time(); b=ses(Q.f,w,T,X,H,MININ,MINSIDE); t2=time.time()-t
        same=np.array_equal(np.isfinite(a[0]),np.isfinite(b[0])); k=np.isfinite(a[0])&np.isfinite(b[0])
        print(Q.q,h,wd,od,'same cadences',same,int(np.isfinite(a[0]).sum()),int(np.isfinite(b[0]).sum()),'max diff ppm',np.abs(a[0][k]-b[0][k]).max()*1e6,'var ratio',np.abs(a[1][k]/b[1][k]-1).max(),'ms',round(t1*1e3,1),round(t2*1e3,1))
