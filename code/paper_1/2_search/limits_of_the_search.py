# The limits that a signal of the search has to meet, and the match with NASA's lists of known signals.
# Put together from the recorded steps of the search. KA holds the signals of the real light, KI those of the light turned upside down.
import pickle,numpy as np,pandas as pd
def loadp(f):
    out=[]
    with open(f,'rb') as h:
        while True:
            try: out.append(pickle.load(h))
            except EOFError: break
            except Exception: break
    return out
def ktab(L):
    """one row for each signal; eS is the score: the strength of the dips in units of the star's own noise on that time scale"""
    out=[]
    for a in L:
        for z in a.get('rec',[]): out.append(dict(kid=int(a['tid']),P=z['P'],T_0=z['T0'],dur=z['dur']*24,S=z['S'],eS=z['S']/z['beta'],eS1=z['S1']/z['beta'],smax=z['smax'],ntr=z['ntr'],chi=z['chi'],Rp=z['Rp'],depth=z['depth']*1e6,oe=z.get('oe',np.nan),S2=z.get('S2',np.nan),sde=z.get('sde',np.nan),d1=z['d1']*1e6,d2=z['d2']*1e6,nrec=len(a['rec']),nlone=len(a.get('lone',[])),nrot=len(a.get('rot',[])),Tb=a.get('Tb',np.nan)))
    return pd.DataFrame(out)
def shape(t,st):
    """length of the dip as a share of the longest transit of a planet with this year; st: table of the stars, by KIC number, with R and M"""
    for c in ('R','M'): t[c]=t.kid.map(st[c])
    a_=4.2083*t.M**(1/3)*t.P**(2/3)/t.R; t['T14c']=24*t.P/np.pi*np.arcsin(np.minimum(1,(1+t.Rp*.009168/t.R)/a_)); t['fd']=t.dur/t.T14c; return t
def cuts(t,s): return t[(t.eS>=s)&(t.eS1>=.6*t.eS)&(t.smax<.62*t.S)&(t.ntr>=3)&(t.chi<2.5)&(t.Rp<8)]
def cut2(t,s):
    """all limits of the paper at a score of s"""
    t=cuts(t,s); return t[t.fd.between(.35,1.35)&(t.chi<1.6)&(t.smax<.55*t.S)&(t.nrot==0)&(t.nlone<=1)&(t.oe.abs()<3)&(t.P>.8)&(t.S2<.3*t.S)]
RAT=(1,2,.5,3,1/3,1.5,2/3,4,.25)
def kmatch(byk,kid,P,tol=3e-3):
    """3: a planet or candidate on NASA's list, 2: a false alarm or a pair of eclipsing stars, 1: only a signal of the pipeline, 0: not on the lists; byk: known signals grouped by star"""
    g=byk.get(kid)
    if g is None: return '',0
    best=('',0)
    for r in g.itertuples():
        for q in RAT:
            if abs(P/(r.P*q)-1)<tol:
                s=f'{r.src}:{r.kind}:{q:g}'
                if r.kind in ('confirmed','candidate','CONFIRMED','CANDIDATE'): return s,3
                if r.kind in ('false_positive','FALSE POSITIVE','eclipsing_binary'): best=max(best,(s,2),key=lambda x:x[1])
                else: best=max(best,(s,1),key=lambda x:x[1])
    return best
