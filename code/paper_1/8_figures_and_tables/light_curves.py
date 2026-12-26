import sys,gzip,os; sys.path[:0]=['/home/claude/marion/kep/code','/home/claude/marion/kep2/code','/home/claude/marion/k2e/code']
import numpy as np,pandas as pd,ownnoise as O
C=pd.read_csv('/home/claude/marion/maxwell/candidates17.csv'); out='/home/claude/marion/maxwell/repo/light_curves/'; os.makedirs(out,exist_ok=True)
for r in C.itertuples():
    L=O.light(r.kic); n=0; fn=f"{out}maxwell_{r.num}_kic_{r.kic}.csv.gz"
    with gzip.GzipFile(fn,'wb',9,mtime=0) as g:
        g.write(b'time_bkjd,quarter,change_ppm\n')
        for q,t,y in L:
            for a,b in zip(t,y): g.write(f'{a:.5f},{int(q)},{(b-1)*1e6:.0f}\n'.encode()); n+=1
    print(r.name,r.kic,len(L),n,os.path.getsize(fn)//1024,'kB',flush=True)
print('DONE')
