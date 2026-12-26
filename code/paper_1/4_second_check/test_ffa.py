"""Plants dips in the light curve of a real star and looks whether the search finds them again."""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from keplib import *
import check as C
sig, stars, gaia = load_inputs()
s=[q for q in sig if q["id"]=="K37"][0]
qs=load_star(s["kic"]); mean_images(qs); fit_images(qs, gaia[s["kic"]])
half=0.75*s["dur"]+0.03
for Q in qs:
    w=(Q.good&~in_dip(Q.t,s["P"],s["t0"],half)).astype(np.uint8); pick_aperture(Q,w,s["dur"],9.0,2); light_curve(Q)
S=Star(qs); ex=[(s["P"],s["t0"],half)]
base=[Q.f.copy() for Q in qs]
for P,t0,h,want in ((0.7431,500.3,1.2,12),(1.7321,500.41,1.6,12),(4.917,501.0,2.4,11),(9.8765,507.7,2.0,11),(37.31,520.2,3.0,11),(131.3,555.0,5.0,12)):
    for Q,f in zip(qs,base): Q.f=f
    D,W,_,_=S.series(h/24,max(9.0,3*h),2,ex)
    _,er,n=clock(D,W,S.grid.t0,P,t0)
    dep=want*er
    for Q,f in zip(qs,base):
        ta=(Q.t-t0+0.5*P)%P-0.5*P; Q.f=f*(1-dep*transit_shape(ta,h/24))
    t=time.time(); res=[]
    for (hh,mult,pmin,pmax,me) in C.SEARCH:
        D,W,_,_=S.series(hh/24,max(9.0,3*hh),2,ex)
        pk=C.peaks(D,W,S.grid.t0,hh,mult,pmin,pmax,me,12,3.0)
        res+=[(round(p[0],1),round(p[1],4),hh) for p in pk[:1]]
    t=time.time()-t
    t2=time.time(); found,singles,notes,ceil=C.find_dips(S,ex); t2=time.time()-t2
    print('planted P',P,'h',h,'strength',want,'n',n,'depth ppm',round(dep*1e6),'-> peaks',res,round(t,1),'s | full search',[(round(f[0],4),round(f[3],1),f[4]) for f in found],'ceiling',{k:round(v[0],1) for k,v in ceil.items()},round(t2,1),'s',flush=True)
