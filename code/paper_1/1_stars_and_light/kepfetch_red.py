# the 3,959 red dwarfs of Data Release 1 once more, with all their light (the first run lost the second piece of a star in a 30-day stretch) and the stiffer spline for long years
import sys,os,time,pickle,pandas as pd,concurrent.futures as cf; sys.path.insert(0,'/home/claude/marion/kep2/code'); import kepfetch2 as F
if __name__=='__main__':
    p,n=int(sys.argv[1]),int(sys.argv[2]); s=pd.read_parquet('/home/claude/marion/kep/data/stars.parquet',columns=['kepid','R','M']).iloc[p::n]; B=100; t0=time.time(); tot=0
    with cf.ThreadPoolExecutor(12) as ex, cf.ThreadPoolExecutor(4) as sx:
        for a in range(0,len(s),B):
            fn=f'{F.O}r{p}_{a//B:03d}.pkl'
            if os.path.exists(fn): tot+=B; continue
            def one(x):
                try: return int(x.kepid),F.prep(F.KL.star(int(x.kepid),ex),float(x.R),float(x.M))
                except Exception as e: return int(x.kepid),repr(e)[:150]
            L=list(sx.map(one,s.iloc[a:a+B].itertuples())); pickle.dump(L,open(fn+'.t','wb')); os.replace(fn+'.t',fn); tot+=len(L); print(p,a//B,tot,'stars',sum(len(x[1])==0 for x in L),'empty',sum(isinstance(x[1],str) for x in L),'errors',round(time.time()-t0),'s',flush=True)
    print('DONE',flush=True)
