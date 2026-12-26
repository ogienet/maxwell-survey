# verdicts of the second blind round, by the same rule as in the first round (assemble.py), without the hand-written remarks
import json,math,numpy as np,pandas as pd
def rows(folder):
    rd=lambda f:{d['id']:d for d in map(json.loads,open(folder+f))}; R,N=rd('measurements.jsonl'),rd('final_noise.jsonl'); out=[]
    for i in sorted(R):
        r=R[i]
        if 'error' in r or i not in N: out.append(dict(id=i,kic=r.get('kic'),verdict='ERROR',why=str(r.get('error'))[:80])); continue
        n=N[i]; p=r['pix']; ph=n['phot']; m=ph['mine']; own=[r['sigma']/m['spread'],ph['photometer']['sigma_own'],ph['weighted']['sigma_own']]; lo,hi,mean=min(own),max(own),sum(own)/3
        cal=math.sqrt(-2*math.log(p['gain_p'])) if p['gain_p']>=.005 else max(3.26,p['sig_gain']); off=min(p['sig_pos'],cal); hw=[ph[k]['half']/ph[k]['half_err'] for k in ('mine','photometer','weighted')]
        v='FAILS' if off>5 or mean<4.7 else 'DOUBTFUL' if r['n_quarters']==1 or lo<6 or min(hw)>=3 else 'STANDS'; why='elsewhere' if off>5 else 'weak' if mean<4.7 else 'one quarter' if r['n_quarters']==1 else 'under 6 sigma in one way' if lo<6 else 'dip half way' if min(hw)>=3 else ''
        out.append(dict(id=i,kic=r['kic'],P=r['P1'],t0=r['t1'],depth=r['depth_ppm'],err=r['err_ppm'],n_dips=r['n_dips'],n_quarters=r['n_quarters'],own1=own[0],own2=own[1],own3=own[2],lo=lo,mean=mean,first=r['first'][0]/r['first'][1],second=r['second'][0]/r['second'][1],off=off,east=p['e'],north=p['n'],off_err=p['err'],half_way=min(hw),length_h=r['length_best_h'],tmax_h=r['tmax_h'],verdict=v,why=why))
    return pd.DataFrame(out)
if __name__=='__main__':
    import sys; a=rows('/home/claude/skeptic/kep/'); o=pd.read_csv('/home/claude/skeptic/kep/results.csv').set_index('id').verdict; print('first round: same verdicts as before',(a.set_index('id').verdict==o).sum(),'of',len(a)); d=a.set_index('id'); print(d[d.verdict!=o][['kic','verdict','why']])
