# Maxwell-141 b: is its year 3.2104 days, or half of that (1.6052 days, as the project PlanetFinder has it)?
# With the short year there would be a second, equally deep dip halfway between two of ours.
# use: python half_a_year_later.py   (reads the light curve in ../../../light_curves)
import gzip, os, numpy as np
f=os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../../light_curves/maxwell_141_kic_10904004.csv.gz')
a=np.genfromtxt(gzip.open(f,'rt'),delimiter=',',names=True); t=a['time_bkjd']; y=a['change_ppm'].astype(float)
P,T0,D=3.2104252,2455678.7864-2454833,1.83/24          # year, mid-transit (BJD - 2,454,833) and length of the dips, in days
PK,T0K=4.64490141,133.67436                             # the known candidate of the star, KOI-2957.01: its dips are left out
mask=np.abs((t-T0K+PK/2)%PK-PK/2)<0.09
def dips(t0):
    out=[]
    for i in np.arange(np.floor((t.min()-t0)/P),np.ceil((t.max()-t0)/P)+1):
        c=t0+i*P; w=(np.abs(t-c)<0.42)&~mask
        if w.sum()<20: continue
        x,v=t[w]-c,y[w]; inn=np.abs(x)<D/2*.9; o=np.abs(x)>D/2*1.3
        if inn.sum()<2 or (o&(x<0)).sum()<6 or (o&(x>0)).sum()<6: continue
        g=o.copy()
        for _ in range(4):                               # a parabola through the light before and after the dip
            r=v-np.polyval(np.polyfit(x[g],v[g],2),x); s=1.4826*np.median(np.abs(r[g]-np.median(r[g]))); g=o&(np.abs(r)<4*s)
        out.append((-np.mean(r[inn]),s/np.sqrt(inn.sum())*1.15))
    return np.array(out)
def mean(o):
    d,e=o.T; g=np.abs(d-np.median(d))<5*1.4826*np.median(np.abs(d-np.median(d))); w=1/e[g]**2
    m=(w*d[g]).sum()/w.sum(); chi=((d[g]-m)**2*w).sum()/(g.sum()-1); return m,np.sqrt(1/w.sum())*max(1,np.sqrt(chi)),g.sum()
for name,shift in (('at the dips',0),('halfway between them',.5),('a quarter of a year later',.25),('three quarters later',.75)):
    m,e,n=mean(dips(T0+shift*P)); print(f'{name:26s} depth {m:6.1f} +- {e:4.1f} parts per million, {n} places')
