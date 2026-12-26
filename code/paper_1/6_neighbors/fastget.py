# lean HTTPS range reader that receives into one preallocated buffer
import http.client,ssl,os,time
HOST='stpubdata.s3.amazonaws.com'
CA=os.environ.get('SSL_CERT_FILE') or os.environ.get('REQUESTS_CA_BUNDLE') or os.path.expanduser('~/.ccr/ca-bundle.crt')
class Get:
    def __init__(s): s.c=None; s.ctx=ssl.create_default_context(cafile=CA if os.path.exists(CA) else None)
    def conn(s):
        s.c=http.client.HTTPSConnection(HOST,context=s.ctx,timeout=90,blocksize=1<<20)
    def range(s,path,rg,tries=9):
        for k in range(tries):
            try:
                if s.c is None: s.conn()
                s.c.request('GET',path,headers={'Range':rg}); r=s.c.getresponse()
                if r.status==404: r.read(); raise FileNotFoundError(path)
                if r.status!=206: r.read(); raise OSError(f'status {r.status}')
                n=int(r.headers['Content-Length']); b=bytearray(n); m=memoryview(b); p=0
                while p<n:
                    j=r.readinto(m[p:p+(4<<20)])
                    if not j: raise OSError('short read')
                    p+=j
                r.read(); return b,r.headers.get('Content-Range')
            except FileNotFoundError: raise
            except (OSError,http.client.HTTPException) as e:
                try: s.c.close()
                except Exception: pass
                s.c=None; time.sleep(min(20,.4*2**k)); err=e
        raise IOError(f'failed {path}: {err}')
