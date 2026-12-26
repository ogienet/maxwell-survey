# Kepler field, orange and red dwarfs together: put the cleaned pieces of all stars into one file per 30-day stretch, in the format of the TESS search.
# Better than in the first Kepler run: a stretch that holds the end of one quarter and the start of the next keeps both parts (the second goes to file 100+n),
# moments when a whole detector is restless are found detector by detector (84 channels), and the files are split into four groups of stars and compressed for sending.
import sys,os,glob,pickle,time,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/pc'); import mdata as X
W='/home/claude/marion/kep2/'; I=W+'lc/'; O=W+'pack/'; NG=4; DROP='drop' in sys.argv
for g in range(NG): os.makedirs(f'{O}{"abcd"[g]}',exist_ok=True)
s=pd.concat([pd.read_parquet(W+'data/stars.parquet',columns=['kepid','kepmag']),pd.read_parquet('/home/claude/marion/kep/data/stars.parquet',columns=['kepid','kepmag'])]).drop_duplicates('kepid').set_index('kepid'); ids=np.sort(s.index.values); cut=ids[np.linspace(0,len(ids),NG+1).astype(int)[1:-1]]
B={}; t0=time.time(); n=0; no=[]; F=sorted(glob.glob(I+'[pr]*.pkl')); print(len(F),'files',len(ids),'stars',flush=True)
for j,f in enumerate(F):
    for k,L in pickle.load(open(f,'rb')):
        if isinstance(L,str) or not L: no.append((k,L if isinstance(L,str) else 'no data')); continue
        n+=1; seen={}
        for c,t,m,a,sg,cr,q,nz,kn,ns,ch in L:
            i=np.zeros(9,'f4'); i[0],i[1],i[2],i[3]=nz,kn,ns,q; i[8]=1/max(cr,.03); z=seen.get(c,0); seen[c]=z+1; B.setdefault(c+100*z,[]).append((k,t,m,a.astype('f2'),sg.astype('f2'),i,int(ch)))
    if DROP: os.remove(f)
    if j%40==0: print(j,'of',len(F),'files',n,'stars',round(time.time()-t0),'s',flush=True)
print(n,'stars',len(no),'without data',len(B),'stretches',round(time.time()-t0),'s',flush=True); pickle.dump(no,open(W+'data/no_data.pkl','wb')); tmp=O+'full.npz'; tot=0; dn={}
for c in sorted(B):
    R=[(k,t,0.0204335981,m,a.astype('f4'),sg.astype('f4'),i) for k,t,m,a,sg,i,ch in B[c]]; C=np.array([x[6] for x in B[c]]); dn[c]=X.save(tmp,c,R,C,np.array([s.kepmag[r[0]] for r in R])); B[c]=None; del R
    z=dict(np.load(tmp)); g=np.searchsorted(cut,z['tid'],side='right'); off=z['off']
    for h in range(NG):
        r=np.where(g==h)[0]
        if not len(r): continue
        nn=z['n'][r]; o=np.concatenate([[0],np.cumsum(nn)]).astype('i8'); ix=np.repeat(off[r]-o[:-1],nn)+np.arange(o[-1]); q=z['q'][ix]; b=q.view('u1').reshape(-1,2); d={k:z[k][r] for k in ('tid','t0','dt','n','cc','crowd','tmag','step','info')}
        fn=f'{O}{"abcd"[h]}/s{c:03d}.npz'; np.savez_compressed(fn[:-4]+'.tmp.npz',lo=b[:,0],hi=b[:,1],code=z['code'][ix],off=o,**d); os.replace(fn[:-4]+'.tmp.npz',fn); tot+=os.path.getsize(fn)
    if c%10==0: print(c,len(z['tid']),'pieces; steps down-weighted',dn[c],round(tot/1e6),'MB so far',round(time.time()-t0),'s',flush=True)
os.remove(tmp); print('PACKED',len(glob.glob(O+'?/s*.npz')),'files',round(tot/1e6),'MB',round(time.time()-t0),'s',flush=True)
