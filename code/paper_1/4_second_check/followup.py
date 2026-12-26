"""followup: closer look at single points that the main pass left open.
  half      K06: the weak dip half way between the dips: three kinds of photometry, halves, seasons, position
  halves    K28 (and all others): depth in the two halves of the mission in three kinds of photometry
  thirds    K38: is every third dip deeper?
  scan      all signals: strongest clock when period and time are free in a wide range around the stated ones
Usage: python followup.py ID [ID ...]
"""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from keplib import *
import check as C

sig, stars, gaia = load_inputs()
R = {}
for l in open(os.path.join(HERE, "measurements.jsonl")):
    d = json.loads(l); R[d["id"]] = d


def weighted_curves(S, qs, dur, win, order, mask):
    T, X, H = template(dur, win, order)
    for Q, w in zip(qs, S.masks([mask])):
        if Q.B.max() > SATURATED: continue
        A, v = pixel_ses(Q.F, w, T, X, H, 2, MININ, MINSIDE)
        k = np.isfinite(v)
        if k.sum() < 200: continue
        A = A[k] / np.sqrt(v[k])[:, None]
        z = A[:, Q.ap].sum(1); A = A[np.abs(z - np.median(z)) < 5 * mad(z)]
        A = np.clip(A, -6 * np.sqrt(Q.Vp), 6 * np.sqrt(Q.Vp))
        Cv = np.cov(A.T); Cv += 0.03 * np.diag(np.diag(Cv))
        wt = np.linalg.solve(Cv, Q.tgt)
        x = Q.F @ wt; m = np.median(x[Q.good]); g = 1 + (x - m) / (Q.tgt @ wt)
        i0 = np.arange(g.size); y = g.copy(); y[~Q.good] = np.interp(i0[~Q.good], i0[Q.good], g[Q.good])
        rr = y - C.median_filter(y, 13, mode="nearest"); sd = mad(rr[Q.good])
        Q.f, Q.w0 = g, Q.good & (rr < 4.5 * sd) & (rr > -12 * sd)


def main(i):
    s0 = [s for s in sig if s["id"] == i][0]; r = R[i]
    st = gaia[s0["kic"]]
    qs = load_star(s0["kic"]); mean_images(qs); fit_images(qs, st)
    P, t0, dur, win, order = r["P1"], r["t1"], r["dur1_h"] / 24, r["window_h"], r["order"]
    half0 = 0.75 * s0["dur"] + 0.03
    for Q in qs:
        w = (Q.good & ~in_dip(Q.t, s0["P"], s0["t0"], half0)).astype(np.uint8)
        pick_aperture(Q, w, s0["dur"], min(max(9.0, 72 * s0["dur"]), (s0["P"] - s0["dur"]) * 24), 2); light_curve(Q)
    S = Star(qs); grid = S.grid
    oth, singles, _, _ = json.load(open(os.path.join(HERE, "cache", f"search_{i}.json")))
    S.others = [(o["P"], o["t0"], 0.6 * o["dur_h"] / 24 + 0.02) for o in r["others"] if not o["own_wing"]] + [tuple(q) for q in singles]
    own = (P, t0, half0); hp = (P, t0 + 0.5 * P, half0)
    rng = np.random.default_rng(7)
    sav = [(Q.ap, Q.f, Q.w0, Q.fmed) for Q in qs]
    tm = 0.5 * (min(Q.t[0] for Q in qs) + max(Q.t[-1] for Q in qs))
    for name in ("mine", "photometer", "weighted"):
        for Q, v in zip(qs, sav): Q.ap, Q.f, Q.w0, Q.fmed = v
        if name == "photometer":
            for Q in qs:
                if Q.opt.any(): Q.ap = Q.opt.copy(); light_curve(Q)
        if name == "weighted": weighted_curves(S, qs, dur, win, order, own)
        D, W, sg, _ = S.series(dur, win, order, [own]); D1, W1, _, _ = S.series(dur, win, order, noise=sg)
        out = [name]
        for lab, tt in (("dip", t0), ("half way", t0 + 0.5 * P)):
            e, ix = events(grid, D1, W1, P, tt); d, w, u = D1[ix], W1[ix], grid.u[ix]
            m = lambda k: (round(float((d[k] * w[k]).sum() / w[k].sum() * 1e6)), round(float(1e6 / math.sqrt(w[k].sum()))), round(float((d[k] * w[k]).sum() / math.sqrt(w[k].sum())), 1)) if k.any() else None
            a, b = m(u < tm), m(u >= tm)
            out.append(f"{lab}: all {m(np.ones(d.size, bool))} first {a} second {b} apart {((b[0]-a[0])/math.hypot(a[1], b[1])):+.1f}")
            if lab == "dip": out.append("thirds " + str([m(e % 3 == k) for k in range(3)]))
        print(i, " | ".join(out), flush=True)
        if name == "mine":
            Dh, Wh, _, _ = S.series(dur, win, order, [own, hp], noise=sg)
            Pf, tf = C.false_clocks(rng, P, t0, 2000)
            a, b, k = clocks(Dh, Wh, grid.t0, Pf, tf); z = (a / b)[k >= 0.6 * np.median(k)]
            print(i, f"  false clocks without both: {z.size}, spread {z.std():.2f}, strongest {z.max():.2f}, share above 3: {(z > 3).mean():.4f}")
            # the same length scan and the place of the light loss half way
            res = []
            for h in (1.0, 1.5, 2.0, 2.7, 3.5, 4.5, 6.0):
                dm = S.series(h / 24, max(win, 0.75 * h + 3), order, [own, hp]); du = S.series(h / 24, max(win, 0.75 * h + 3), order, noise=dm[2])
                a, b, _ = clock(du[0], du[1], grid.t0, P, t0 + 0.5 * P); res.append((h, round(a * 1e6), round(a / b, 1)))
            print(i, "  half way, by length (h, ppm, sigma):", res)
            if r["half_phase"]["sigma"] > 2.5:
                p, _ = C.pixel_test(S, D1, W1, Dh, Wh, sg, P, t0 + 0.5 * P, dur, win, order, own, st, rng)
                print(i, "  half way, position:", {k: round(p[k], 2) for k in ("e", "n", "err", "sig_pos", "gain_p", "s_t", "s_best")}, [(q["e"], q["n"], round(q["g"], 1), round(q["s"], 1), q["p_target"], q["p_neigh"]) for q in p["nb"]][:4])
    for Q, v in zip(qs, sav): Q.ap, Q.f, Q.w0, Q.fmed = v


if __name__ == "__main__":
    for i in sys.argv[1:]: main(i)
