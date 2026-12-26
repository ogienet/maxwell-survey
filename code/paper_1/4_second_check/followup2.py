"""followup2: K06 (dip half way) and K28 (depth of the two halves) for every window and polynomial, and by season."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from keplib import *
import check as C
from followup import weighted_curves
sig, stars, gaia = load_inputs()
R = {}
for l in open(os.path.join(HERE, "measurements.jsonl")):
    d = json.loads(l); R[d["id"]] = d
for i in ("K06", "K28"):
    s0 = [s for s in sig if s["id"] == i][0]; r = R[i]
    qs = load_star(s0["kic"]); mean_images(qs); fit_images(qs, gaia[s0["kic"]])
    P, t0, dur = r["P1"], r["t1"], r["dur1_h"] / 24
    half0 = 0.75 * s0["dur"] + 0.03; own = (P, t0, half0); hp = (P, t0 + P / 2, half0)
    for Q in qs:
        w = (Q.good & ~in_dip(Q.t, s0["P"], s0["t0"], half0)).astype(np.uint8)
        pick_aperture(Q, w, s0["dur"], min(max(9.0, 72 * s0["dur"]), (s0["P"] - s0["dur"]) * 24), 2); light_curve(Q)
    S = Star(qs); grid = S.grid
    oth, singles, _, _ = json.load(open(os.path.join(HERE, "cache", f"search_{i}.json")))
    S.others = [(o["P"], o["t0"], 0.6 * o["dur_h"] / 24 + 0.02) for o in r["others"] if not o["own_wing"]] + [tuple(q) for q in singles]
    tm = 0.5 * (min(Q.t[0] for Q in qs) + max(Q.t[-1] for Q in qs))
    rng = np.random.default_rng(3); Pf, tf = C.false_clocks(rng, P, t0, 3000)
    for name in ("mine", "weighted"):
        if name == "weighted": weighted_curves(S, qs, dur, r["window_h"], r["order"], own)
        for (wh, od, _) in r["window_table"]:
            if wh < 4.4: continue
            dm = S.series(dur, wh, od, [own, hp]); D, W, _, _ = S.series(dur, wh, od, noise=dm[2])
            d, s, k = clocks(dm[0], dm[1], grid.t0, Pf, tf); ok = k > 0.6 * np.median(k); sp = np.std(d[ok] / s[ok])
            a, b, _ = clock(D, W, grid.t0, P, t0); ah, bh, _ = clock(D, W, grid.t0, P, t0 + P / 2)
            e, ix = events(grid, D, W, P, t0); u = grid.u[ix]; f = lambda m: (float((D[ix][m] * W[ix][m]).sum() / W[ix][m].sum()), 1 / math.sqrt(W[ix][m].sum()))
            x, y = f(u < tm), f(u >= tm)
            print(i, name, f"window {wh} order {od} spread {sp:.2f} | dip {a*1e6:.0f}+-{b*1e6:.0f} ({a/b/sp:.1f}) | half way {ah*1e6:.0f}+-{bh*1e6:.0f} ({ah/bh/sp:.1f}) | halves {x[0]*1e6:.0f} {y[0]*1e6:.0f} apart {(y[0]-x[0])/math.hypot(x[1],y[1])/sp:.1f}")
        if i == "K06":
            D, W, _, _ = S.series(dur, r["window_h"], r["order"])
            e, ix = events(grid, D, W, P, t0 + P / 2); q = np.array([qs[k].season for k in grid.qi[ix]])
            print(i, name, "half way by season:", [(k, round(float((D[ix][q == k] * W[ix][q == k]).sum() / W[ix][q == k].sum() * 1e6)), round(1e6 / math.sqrt(W[ix][q == k].sum()))) for k in range(4)],
                  "odd/even:", [(round(float((D[ix][e % 2 == k] * W[ix][e % 2 == k]).sum() / W[ix][e % 2 == k].sum() * 1e6)), round(1e6 / math.sqrt(W[ix][e % 2 == k].sum()))) for k in (0, 1)])
            sh = np.arange(-24, 25) * DU; z = [clock(D, W, grid.t0, P, t0 + P / 2 + h) for h in sh]
            print(i, name, "strength around half way (hours: sigma):", [(round(h * 24, 1), round(v[0] / v[1], 1)) for h, v in zip(sh, z)][::3])
