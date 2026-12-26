"""final_noise: steadier noise numbers for every signal, at the period, time and length found by check.py.
  * 5000 false clocks in three kinds of photometry (my aperture, the photometer's, noise-optimal weights)
  * the signal's strength for every window and polynomial, not only for the chosen one
  * the dip half way between the dips in the three kinds of photometry
  * the strongest periodic "dip" that a search (0.4 to 120 days) finds in the same light curve turned upside down
Usage: python final_noise.py part n_parts
"""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from keplib import *
import check as C
from followup import weighted_curves

sig, stars, gaia = load_inputs()
R = {}
for l in open(os.path.join(HERE, "measurements.jsonl")):
    d = json.loads(l); R[d["id"]] = d
part, n = int(sys.argv[1]), int(sys.argv[2])
have = {json.loads(l)['id'] for l in open(os.path.join(HERE, 'final_noise.jsonl'))} if os.path.exists(os.path.join(HERE, 'final_noise.jsonl')) else set(); sig = [q for q in sig if q['id'] not in have]
for s0 in sig[part::n]:
    t = time.time(); i = s0["id"]; r = R[i]
    qs = load_star(s0["kic"]); mean_images(qs); fit_images(qs, gaia[s0["kic"]])
    P, t0, dur, win, order = r["P1"], r["t1"], r["dur1_h"] / 24, r["window_h"], r["order"]
    half0 = 0.75 * s0["dur"] + 0.03
    for Q in qs:
        w = (Q.good & ~in_dip(Q.t, s0["P"], s0["t0"], half0)).astype(np.uint8)
        pick_aperture(Q, w, s0["dur"], min(max(9.0, 72 * s0["dur"]), (s0["P"] - s0["dur"]) * 24), 2); light_curve(Q)
    S = Star(qs); grid = S.grid
    oth, singles, _, _ = json.load(open(os.path.join(HERE, "cache", f"search_{i}.json")))
    S.others = [(o["P"], o["t0"], 0.6 * o["dur_h"] / 24 + 0.02) for o in r["others"] if not o["own_wing"]] + [tuple(q) for q in singles]
    own = (P, t0, half0)
    rng = np.random.default_rng(int(i[1:]))
    Pf, tf = C.false_clocks(rng, P, t0, 5000)
    sav = [(Q.ap, Q.f, Q.w0, Q.fmed) for Q in qs]
    out = dict(id=i, phot={})
    # upside-down search with everything known masked
    top = (0.0, 0.0, 0)
    for (h, mult, pmin, pmax, me) in C.SEARCH[:2]:
        D, W, _, _ = S.series(h / 24, max(9.0, 3 * h), 2, [own])
        D = -D; st = DU / (0.5 * grid.n * DU)
        for (b0, p, tt, dln) in C.peaks(D, W, grid.t0, h, mult, pmin, min(pmax, 120.0), 4, 12, 3.0):
            q = math.ceil(1.5 * dln / st)
            dPs = p * np.arange(-q, q + 1) * st; dts = np.arange(-mult, mult + 1) * DU
            b, a, j = refine(D, W, grid.t0, p, tt, dPs, dts)
            e, ix = events(grid, D, W, p + dPs[a], tt + dts[j])
            if b > top[0] and C.consistent(D[ix], W[ix], b): top = (float(b), float(p + dPs[a]), int(ix.size))
    out["upside_down"] = top
    # every window
    tab = []
    for (wh, od, _) in r["window_table"]:
        dm = S.series(dur, wh, od, [own]); du = S.series(dur, wh, od, noise=dm[2])
        a, b, _ = clock(du[0], du[1], grid.t0, P, t0)
        d, s, k = clocks(dm[0], dm[1], grid.t0, Pf[:1000], tf[:1000]); ok = k >= 0.6 * np.median(k)
        if b <= 0 or ok.sum() < 100 or not float(np.std(d[ok] / s[ok])) > 0: print('  window left out', wh, od, 'dips', int(_), 'false clocks', int(ok.sum()), flush=True); continue          # a window that leaves no light at the dips (only for this side table)
        tab.append((wh, od, a * 1e6, a / b / float(np.std(d[ok] / s[ok]))))
    out["windows"] = tab
    for name in ("mine", "photometer", "weighted"):
        for Q, v in zip(qs, sav): Q.ap, Q.f, Q.w0, Q.fmed = v
        if name == "photometer":
            for Q in qs:
                if Q.opt.any(): Q.ap = Q.opt.copy(); light_curve(Q)
        if name == "weighted": weighted_curves(S, qs, dur, win, order, own)
        dm = S.series(dur, win, order, [own]); du = S.series(dur, win, order, noise=dm[2])
        a, b, k1 = clock(du[0], du[1], grid.t0, P, t0)
        d, s, k = clocks(dm[0], dm[1], grid.t0, Pf, tf); ok = k >= 0.6 * k1; z = d[ok] / s[ok]; sp = float(np.std(z))
        ah, bh, _ = clock(du[0], du[1], grid.t0, P, t0 + 0.5 * P)
        out["phot"][name] = dict(depth=a * 1e6, err=b * 1e6, sigma=a / b, n=int(k1), n_false=int(ok.sum()), spread=sp, sigma_own=a / b / sp,
                                 strongest=float(z.max()) / sp, own_ppm=sp * b * 1e6, half=ah * 1e6, half_err=bh * 1e6)
    out["seconds"] = time.time() - t
    with open(os.path.join(HERE, "final_noise.jsonl"), "a") as f: f.write(json.dumps(C.clean(out)) + "\n")
    print(i, round(out["seconds"]), flush=True)
