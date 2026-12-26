"""Two further tests with the even rule.
1. Known planets: their dips (NASA's list) are cut out of the light, and the strength of our signal is measured again.
2. Do the single dips of a signal agree with each other? Their scatter against the scatter of the dips of 400 false clocks in the same light.
Usage: python masked.py round"""
import sys,os,json,math,time
src=open('/home/claude/skeptic/kep_sym/final_even.py').read(); sys.argv=[sys.argv[0],sys.argv[1],'0','1']; exec(src[:src.index("out=f'/home/claude/skeptic/kep_sym/final.")])
import pandas as pd
KN=pd.read_csv('/home/claude/marion/kep2/data/kep_known2.csv'); KN=KN[KN.kind.isin(['confirmed','candidate'])&KN.T0.notna()&KN['dur'].notna()]
want=[7604328,10468885,10120548,8883231,8821780,9894073,7047824,10904004,8801761,8111356,8522745,9811915,12116380,7009179,10190873,5962262,7983449,10064256,8564020,10974176,9174862,6366817,6715368,11393970,9701450,6224166]
out=f'/home/claude/skeptic/kep_sym/masked.{rd}.jsonl'; open(out,'w').close()
for s0 in sig:
    if int(s0['kic']) not in want: continue
    i=s0['id']; r=R[i]; t=time.time(); qs=K.load_star(s0['kic']); K.mean_images(qs); K.fit_images(qs,gaia[s0['kic']]); P,t0,dur,win,order=r['P1'],r['t1'],r['dur1_h']/24,r['window_h'],r['order']; half0=.75*s0['dur']+.03
    for Q in qs:
        w=(Q.good&~K.in_dip(Q.t,s0['P'],s0['t0'],half0)).astype(np.uint8); K.pick_aperture(Q,w,s0['dur'],min(max(9.,72*s0['dur']),(s0['P']-s0['dur'])*24),2); light_curve(Q)
    oth,singles,_,_=json.load(open(os.path.join(HOME,'cache',f'search_{i}.json'))); own=(P,t0,half0); rng=np.random.default_rng(20261226+1000*rd+int(i[1:])); Pf,tf=C.false_clocks(rng,P,t0,10000)
    kn=[(float(a.P),float(a.T0),.5*float(a.dur)/24+.04) for a in KN[KN.kepid==int(s0['kic'])].drop_duplicates('P').itertuples()]
    S=K.Star(qs); grid=S.grid; S.others=[(q['P'],q['t0'],.6*q['dur_h']/24+.02) for q in r['others'] if not q['own_wing']]+[tuple(q) for q in singles]+kn; sav=[(Q.ap,Q.f,Q.w0,Q.fmed) for Q in qs]; o=dict(id=i,kic=int(s0['kic']),rd=rd,P=P,known=[(round(a,4),round(b,3),round(c*24,2)) for a,b,c in kn],others=[(round(q['P'],4),round(q['mes'],1) if 'mes' in q else None) for q in r['others'] if not q['own_wing']])
    # how many of our dips fall on a dip of a known planet?
    e0=np.arange(math.ceil((min(Q.t[0] for Q in qs)-t0)/P),math.floor((max(Q.t[-1] for Q in qs)-t0)/P)+1); tc=t0+e0*P; o['share_on_known']=[float(np.mean(np.abs((tc-b+a/2)%a-a/2)<c+dur/2)) for a,b,c in kn]
    for name in ('mine','photometer','weighted'):
        for Q,v in zip(qs,sav): Q.ap,Q.f,Q.w0,Q.fmed=v
        if name=='photometer':
            for Q in qs:
                if Q.opt.any(): Q.ap=Q.opt.copy(); light_curve(Q)
        if name=='weighted': weighted(S,qs,dur,win,order,own)
        dm=S.series(dur,win,order,[own]); du=S.series(dur,win,order,noise=dm[2]); a,b,k1=K.clock(du[0],du[1],grid.t0,P,t0); d,s,k=K.clocks(dm[0],dm[1],grid.t0,Pf,tf); ok=k>=.6*k1; z=d[ok]/s[ok]; sp=float(np.std(z)); o[name]=[a*1e6,sp*b*1e6,a/b/sp,int(k1)]
        if name=='mine':
            def scat(D,W,P,t0):
                e,ix=K.events(grid,D,W,P,t0); x,w=D[ix],W[ix]; m=(x*w).sum()/w.sum(); return ((x-m)**2*w).sum()/max(len(x)-1,1),len(x)
            c0,n0=scat(du[0],du[1],P,t0); cf=np.array([scat(dm[0],dm[1],Pf[j],tf[j])[0] for j in range(400)]); o['scatter']=[float(c0),int(n0),float(cf.mean()),float(cf.std()),float((cf>=c0).mean())]
    open(out,'a').write(json.dumps(o,default=float)+chr(10)); print(i,s0['kic'],[round(o[x][2],2) for x in ('mine','photometer','weighted')],'known',o['known'],'on known',np.round(o['share_on_known'],3),'scatter',np.round(o['scatter'],3),round(time.time()-t),'s',flush=True)
print('DONE')
