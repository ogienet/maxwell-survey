# fast reader of Roman L2 frames over HTTP + C photometry wrapper
import requests,numpy as np,ctypes,re,time,os
H=os.path.dirname(os.path.abspath(__file__)); L=ctypes.CDLL(H+'/ph.so'); L.unlz4.restype=ctypes.c_int64
P=lambda a:a.ctypes.data_as(ctypes.c_void_p); BASE='https://stpubdata.s3.amazonaws.com/roman/public/'; N=4088
def rng(S,u,h,tries=8):
    for k in range(tries):
        try:
            r=S.get(u,headers={'Range':h},timeout=120)
            if r.status_code==206: return r
            if r.status_code==404: raise FileNotFoundError(u)
        except requests.RequestException: pass
        time.sleep(min(20,0.4*2**k))
    raise IOError('failed '+u)
def index(S,u):
    r=rng(S,u,'bytes=-1200'); t=r.content; i=t.rfind(b'#ASDF BLOCK INDEX'); size=int(r.headers['Content-Range'].split('/')[1])
    if i<0: raise IOError('no block index '+u)
    return [int(q) for q in re.findall(rb'^- (\d+)',t[i:],re.M)] or [int(q) for q in re.findall(rb'\d+',t[i+17:].split(b'---')[1])],size
def body(raw,off):
    hs=int.from_bytes(raw[off+4:off+6],'big'); us=int.from_bytes(raw[off+22:off+30],'big'); a=off+6+hs; return a,us
def fetch(G,u,dumo=True,head=False):
    # G: fastget.Get object; u: full url
    pth=u.replace('https://stpubdata.s3.amazonaws.com',''); t,cr=G.range(pth,'bytes=-1200'); t=bytes(t); i=t.rfind(b'#ASDF BLOCK INDEX'); size=int(cr.split('/')[1])
    if i<0: raise IOError('no block index '+u)
    ix=[int(q) for q in re.findall(rb'\d+',t[i:].split(b'---',1)[1])]
    out={'raw':G.range(pth,f'bytes={ix[9]}-{ix[11]-1}')[0],'o_dq':ix[10]-ix[9]}
    if dumo: out['dumo']=G.range(pth,f'bytes={ix[15]}-{(ix[16] if len(ix)>16 else size)-1}')[0]
    if head: out['head']=bytes(G.range(pth,'bytes=0-90000')[0])
    return out
class Buf:
    def __init__(s): s.d=np.empty((N,N),'<f4'); s.q=np.empty((N,N),'<u4'); s.h=np.empty((N,N),'<u2'); s.s=np.empty((N,N),'<f4')
def decode(f,B):
    raw=np.frombuffer(f['raw'],np.uint8); 
    for off,arr in ((0,B.d),(f['o_dq'],B.q)):
        a,us=body(f['raw'],off); n=L.unlz4(P(raw[a:]),ctypes.c_int64(us),P(arr),ctypes.c_int64(arr.nbytes)); assert n==arr.nbytes,('lz4',n)
    if 'dumo' in f:
        r=np.frombuffer(f['dumo'],np.uint8); a,us=body(f['dumo'],0); n=L.unlz4(P(r[a:]),ctypes.c_int64(us),P(B.h),ctypes.c_int64(B.h.nbytes)); assert n==B.h.nbytes; L.comb(P(B.d),P(B.h),P(B.q),P(B.s),ctypes.c_int64(N*N))
def phot(im,dq,x,y,R=(1.5,2.5,3.5),G=(1.0,1.5)):
    x=np.ascontiguousarray(x,'f8');y=np.ascontiguousarray(y,'f8');R=np.array(R,'f4');G=np.array(G,'f4'); o=np.empty((len(x),len(R)+len(G)),'f4');a=np.empty((len(x),6),'f4')
    L.phot(P(im),P(dq),len(x),P(x),P(y),len(R),P(R),len(G),P(G),P(o),P(a)); return o,a
if __name__=='__main__':
    import sys; sys.path.insert(0,H); import l2read
    import fastget; S=requests.Session(); G=fastget.Get(); u=BASE+'1018/L2/r0101801003001001001_0001_wfi01_f146_cal.asdf'; t=time.time(); c=time.process_time(); f=fetch(G,u,head=True); t1=time.time(); c1=time.process_time(); B=Buf(); decode(f,B); t2=time.time()
    print('fetch %.2fs (cpu %.2f) decode %.2fs cpu %.3f'%(t1-t,c1-c,t2-t1,time.process_time()-c1)); o=l2read.planes(S,u); print('identical data',np.array_equal(o['data'],B.d,equal_nan=True),'dq',np.array_equal(o['dq'],B.q),'sum',np.nanmax(np.abs(B.s-(o['data']+o['dumo'].astype('f4')))[(o['dq']&2)==0]),'sat pixels keep data',np.array_equal(B.s[(o['dq']&2)!=0],o['data'][(o['dq']&2)!=0],equal_nan=True))
    x=np.random.uniform(20,4060,100000); y=np.random.uniform(20,4060,100000); t=time.time(); phot(B.s,B.q,x,y); print('phot of 100k stars %.2fs'%(time.time()-t))
