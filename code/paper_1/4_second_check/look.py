"""Prints halves, seasons, stretches, period multiples and lengths of the stronger signals."""
import json, os, sys, math
HERE=os.path.dirname(os.path.abspath(__file__)); R={}
for l in open(os.path.join(HERE,'measurements.jsonl')):
    d=json.loads(l); R[d['id']]=d
for i in sorted(R):
    r=R[i]
    if r['sigma']<4.5: continue
    a,b=r['first'],r['second']; dz=(b[0]-a[0])/math.hypot(a[1],b[1]) if a[1] and b[1] else float('nan')
    print(f"{i} P{r['P1']:.4f} dep {r['depth_ppm']:.0f}+-{r['err_ppm']:.0f} | half {a[0]:.0f}+-{a[1]:.0f} {b[0]:.0f}+-{b[1]:.0f} d{dz:+.1f} | sea "+" ".join(f"{v[0]:.0f}+-{v[1]:.0f}" for v in r['season_corr'].values())+f" chi {r['season_chi2']:.1f} | stretch "+" ".join(f"{s[0]:.1f}/{s[3]:.1f}@{s[2]:+.3f}" for s in r['stretches'])+f" | mult2 {r['multiples']['2']} 3 {r['multiples']['3']} 4 {r['multiples']['4']} frac {r['fractions']} | given {r['dur0_h']:.1f}h used {r['dur1_h']:.2f} best {r['length_best_h']:.1f} tmax {r['tmax_h']:.1f} | posshare {r['positive_share']:.2f} top2 {r['top2_share']:.2f} clip {r['sigma_clipped']:.1f}/{r['n_clipped']}")
