# Maxwell paper I: folded dips of all candidates (one panel each), from the fits of kfit.py
import json,os,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def fits(files):
    d={}
    for f in files:
        for x in open(f): a=json.loads(x); d[(a['kepid'],round(a['P'],2))]=a
    return d
def draw(T,F,out,ncol=5,w=7.2,h=1.22):
    """T: table with name, kic, P, Rp in the order of the panels"""
    n=len(T); nr=int(np.ceil(n/ncol)); fig,ax=plt.subplots(nr,ncol,figsize=(w,h*nr+.45),squeeze=False)
    for i,(a,r) in enumerate(zip(ax.flat,T.itertuples())):
        f=F[(r.kic,round(r.P,2))]; z=np.array(f['fold']); x=z[:,0]*24; y=z[:,1]*1e6; e=z[:,2]*1e6*np.sqrt(max(f['chi'],1.)); mx=np.array(f['mx'][1] if isinstance(f['mx'],tuple) else f['mx'])*24; mm=np.array(f['mm'])*1e6; D=-mm.min(); lim=2.6*D
        a.axhline(0,color='#BBBBBB',lw=.6,zorder=0); a.errorbar(x,y,e,fmt='o',ms=2.3,lw=.6,color='#222222',zorder=3); a.plot(mx,mm,color='#C0392B',lw=1.3,zorder=2); X=x.max(); a.set_xlim(-X*1.05,X*1.05); a.set_ylim(-lim,lim*.78); a.tick_params(labelsize=7,length=2,pad=1.5)
        a.text(.03,.965,r.name,transform=a.transAxes,ha='left',va='top',fontsize=7.4,fontweight='bold'); a.text(.97,.045,f'{r.P:.2f} d',transform=a.transAxes,ha='right',va='bottom',fontsize=7); a.text(.03,.045,f'{r.Rp:.2f}',transform=a.transAxes,ha='left',va='bottom',fontsize=7)
        a.set_xticks([-4,-2,0,2,4] if X<5 and X>4.2 else [-4,0,4] if X>=5 else [-2,0,2]); st=next(v for v in (50,100,200,250,500,1000) if v>=.95*D); a.set_yticks([-st,0,st] if .78*lim>st*1.02 else [-st,0])
    for a in ax.flat[n:]: a.axis('off')
    fig.supxlabel('Hours from the middle of the transit',fontsize=8.5,y=.004); fig.supylabel('Change in brightness (parts per million)',fontsize=8.5,x=.004); fig.subplots_adjust(left=.075,right=.995,top=.992,bottom=.085 if nr>3 else .12,wspace=.40,hspace=.16); fig.savefig(out,dpi=300); return fig
