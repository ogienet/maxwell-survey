"""check: measure one periodic dip signal from the pixels and write every number to a line of measurements.jsonl.
Usage: python check.py ID [ID ...]      (all signals: python check.py all)
"""
import sys, os, json, time, math, traceback
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from numba import njit
from keplib import *
from scipy.ndimage import median_filter

NFALSE = 1000        # false clocks for the star's own noise
NFREF = 300          # false clocks that get the same small period/time/length search as the signal
NPIX = 200           # noise images for the position error
OUTFILE = os.environ.get("KEP_OUT", os.path.join(HERE, "measurements.jsonl"))


def false_clocks(rng, P, t0, n):
    Ps = P * (1 + rng.uniform(0.003, 0.03, n) * rng.choice([-1.0, 1.0], n))
    return Ps, t0 + rng.uniform(0, 1, n) * Ps


def tmax_hours(star, P, k):
    """Longest transit on a circular orbit (central crossing), in hours."""
    a = (star["mass_sun"] * (P / 365.25) ** 2) ** (1 / 3) * 215.03          # in solar radii
    x = min(1.0, star["radius_sun"] * (1 + k) / a)
    return P / math.pi * math.asin(x) * 24


def simple_ratio(a, b, tol=0.004):
    for n in range(1, 6):
        for m in range(1, 6):
            if math.gcd(n, m) == 1 and abs(a / b / (n / m) - 1) < tol:
                return f"{n}/{m}"
    return ""


# -------------------------------------------------------------------------------- other dips of the star
SEARCH = ((1.6, 4, 0.4, 25.0, 4), (3.2, 8, 0.4, 450.0, 3), (6.5, 16, 5.0, 450.0, 3))   # hours, step, periods, least dips


def peaks(D, W, t0, h, mult, pmin, pmax, me, top, low):
    """Strongest distinct periods of a depth series: strength, period, time, relative period step."""
    z = np.clip(D * np.sqrt(W), -8, 10)                       # one glitch must not make a period
    st = DU * mult
    P, S, J = ffa_search((z * np.sqrt(W))[::mult], W[::mult], max(8, int(pmin / st)), int(pmax / st), me, 8)
    out = []
    for k in np.argsort(S)[::-1][:8000]:
        if S[k] < low or len(out) >= top: break
        p = P[k] * st; dln = st / (D.size * DU)               # one step of drift over the series
        if any(abs(math.log(p / q[1])) < 8 * dln for q in out): continue
        out.append((float(S[k]), p, t0 + J[k] * st, dln))
    return out


def consistent(d, w, b):
    """Is a periodic dip shared by its events, or carried by one or two of them?"""
    n = d.size
    if n < 3: return False
    c = d * w; k = 1 if n <= 4 else 2
    keep = np.ones(n, bool); keep[np.argsort(c)[::-1][:k]] = False
    rest = (d[keep] * w[keep]).sum() / math.sqrt(w[keep].sum())
    if rest < 0.6 * b * math.sqrt((n - k) / n): return False
    D = c.sum() / w.sum(); ex = D * np.sqrt(w)                  # expected strength of each single dip
    big = ex > 4
    return not (big.sum() >= 3 and (d[big] < 0.4 * D).mean() > 0.3)


def single_dips(S, extra, z0=10.0, nmax=40):
    """Lone deep dips (glitches or transits of a body with a very long period): time, half width."""
    out = []
    for h in (3.2, 6.5, 1.6):
        while len(out) < nmax:
            D, W, _, _ = S.series(h / 24, max(9.0, 3 * h), 2, list(extra) + out)
            z = D * np.sqrt(W); got = False
            for _ in range(nmax):
                i = int(np.argmax(z))
                if z[i] < z0 or len(out) >= nmax: break
                t = S.grid.u[i]; half = 0.6 * h / 24 + 0.02
                out.append((1e6, t, half)); got = True
                z[np.abs(S.grid.u - t) < max(9.0, 3 * h) / 24 + half] = 0
            if not got: break
    return out


def find_dips(S, extra, thr=8.0, npass=5, nmax=8):
    """Search the light curve for other periodic dips; refine, mask, take out lone deep dips, search again."""
    found, singles, notes = [], [], []
    span = S.grid.n * DU
    for ip in range(npass):
        mask = lambda: list(extra) + [f[:3] for f in found] + singles
        cands, new = [], False
        for (h, mult, pmin, pmax, me) in SEARCH:
            D, W, _, _ = S.series(h / 24, max(9.0, 3.0 * h), 2, mask())
            cands += [(b, P, t, h, mult, dln) for (b, P, t, dln) in peaks(D, W, S.grid.t0, h, mult, pmin, pmax, me, 12, 0.8 * thr)]
        cands.sort(key=lambda c: -c[0])
        cache = {}
        for (b0, P, t0, h, mult, dln) in cands:
            if len(found) >= nmax: break
            if h not in cache: cache[h] = S.series(h / 24, max(9.0, 3.0 * h), 2, mask())[:2]
            D, W = cache[h]
            st = DU / (0.5 * span)
            q = math.ceil(1.5 * dln / st); dPs = P * np.arange(-q, q + 1) * st
            dts = np.arange(-mult, mult + 1) * DU
            b, i, j = refine(D, W, S.grid.t0, P, t0, dPs, dts)
            if b < thr: continue
            P1, t1 = P + dPs[i], t0 + dts[j]
            e, ix = events(S.grid, D, W, P1, t1)
            if not consistent(D[ix], W[ix], b):
                if len(notes) < 12: notes.append(dict(P=round(float(P1), 4), t0=round(float(t1), 3), mes=round(float(b), 1), n=int(ix.size)))
                continue
            bb = (-1,)
            for hh in (1.0, 1.5, 2.2, 3.2, 4.5, 6.5, 9.5):
                if hh / 24 > 0.25 * P1: continue
                D, W, _, _ = S.series(hh / 24, max(9.0, 3.0 * hh), 2, mask())
                b, i, j = refine(D, W, S.grid.t0, P1, t1, P1 * np.arange(-10, 11) * st, np.arange(-8, 9) * DU)
                if b > bb[0]:
                    Pb, tb = P1 + P1 * (i - 10) * st, t1 + (j - 8) * DU
                    dd, ss, kk = clock(D, W, S.grid.t0, Pb, tb)
                    bb = (b, Pb, tb, hh, dd, kk)
            b, Pb, tb, hh, dd, kk = bb
            found.append((Pb, tb, 0.6 * hh / 24 + 0.02, b, hh, dd, kk)); new = True; cache = {}
        n0 = len(singles)
        singles = singles + single_dips(S, mask())
        if not new and len(singles) == n0: break
    ceil = {}
    for name, sign in (("dips", 1.0), ("upside_down", -1.0)):
        top = (0.0, 0.0)
        for (h, mult, pmin, pmax, me) in SEARCH[:2]:
            D, W, _, _ = S.series(h / 24, max(9.0, 3.0 * h), 2, mask())
            D = sign * D
            st = DU / (0.5 * span)
            for (b0, P, t0, dln) in peaks(D, W, S.grid.t0, h, mult, pmin, pmax, me, 12, 3.0):
                q = math.ceil(1.5 * dln / st)
                dPs = P * np.arange(-q, q + 1) * st; dts = np.arange(-mult, mult + 1) * DU
                b, i, j = refine(D, W, S.grid.t0, P, t0, dPs, dts)
                e, ix = events(S.grid, D, W, P + dPs[i], t0 + dts[j])
                if b > top[0] and consistent(D[ix], W[ix], b): top = (float(b), float(P + dPs[i]))
        ceil[name] = top
    return found, singles, notes, ceil


# ------------------------------------------------------------------------------- the star's own variation
def variation(S, P, t0, dur):
    """Amplitude of a sine at the period of the signal (dips left out) against neighbouring periods."""
    tt, yy = [], []
    L = max(2.5 * P, 2.5)
    for Q, w in zip(S.qs, S.masks([(P, t0, 0.75 * dur + 0.03)])):
        k = w > 0
        if k.sum() < 200: continue
        t = Q.t[k]; f = Q.f[k]
        if L > 0.8 * (t[-1] - t[0]):
            x = (t - t.mean()) / (t[-1] - t[0]); tr = np.polyval(np.polyfit(x, f, 2), x)
        else:
            c = np.concatenate([[0], np.cumsum(f)])
            a = np.searchsorted(t, t - L / 2); b = np.searchsorted(t, t + L / 2)
            tr = (c[b] - c[a]) / (b - a)
        r = f / tr - 1
        s = mad(r); g = np.abs(r - np.median(r)) < 6 * s
        n = 4
        m = g.sum() // n * n
        tt.append(t[g][:m].reshape(-1, n).mean(1)); yy.append(r[g][:m].reshape(-1, n).mean(1))
    t = np.concatenate(tt); y = np.concatenate(yy); y = y - y.mean(); t = t - t.mean()
    amp = lambda f: 2 * np.abs(np.exp(-2j * np.pi * np.outer(f, t)) @ y) / t.size
    f0 = 1 / P
    df = 1 / 1470.0
    fr = f0 + np.arange(-60, 61) * 0.5 * df
    fr = fr[(fr > 0.6 * f0) & (fr < 1.4 * f0)]
    near = np.abs(fr - f0) > 2 * df
    a0 = float(amp(np.array([f0]))[0]); an = amp(fr[near]) if near.sum() > 3 else np.array([np.nan])
    a2 = float(amp(np.array([2 * f0]))[0])
    fr2 = 2 * f0 + np.arange(-60, 61) * 0.5 * df; fr2 = fr2[np.abs(fr2 - 2 * f0) > 2 * df]
    an2 = amp(fr2)
    # the strongest slow variation of the star, 0.4 to 45 days
    ff = np.arange(1 / 45.0, 2.5, 1 / 1470.0)
    aa = np.concatenate([amp(ff[k:k + 400]) for k in range(0, ff.size, 400)])
    return dict(amp_ppm=a0 * 1e6, near_med_ppm=float(np.nanmedian(an)) * 1e6, near_max_ppm=float(np.nanmax(an)) * 1e6,
                amp2_ppm=a2 * 1e6, near2_med_ppm=float(np.median(an2)) * 1e6, near2_max_ppm=float(an2.max()) * 1e6,
                rms_ppm=float(np.std(y)) * 1e6, peak_period=float(1 / ff[np.argmax(aa)]), peak_ppm=float(aa.max()) * 1e6)


# ---------------------------------------------------------------------------------------- pixel images
@njit(cache=True)
def prf_grid(x, y, xs, ys, p, out):
    tmp = np.zeros(x.size)
    for k in range(xs.size):
        prf_img(x, y, xs[k], ys[k], p, tmp)
        out[k] = tmp


def peak2d(Z, ax):
    """Maximum of each map (npos x nmaps) on a square grid, refined by a parabola."""
    n = ax.size; h = ax[1] - ax[0]
    k = np.argmax(Z, axis=0)
    iy, ix = np.unravel_index(k, (n, n))
    out = np.zeros((Z.shape[1], 2)); edge = np.zeros(Z.shape[1], bool)
    for m in range(Z.shape[1]):
        a, b = iy[m], ix[m]
        if a in (0, n - 1) or b in (0, n - 1):
            out[m] = ax[b], ax[a]; edge[m] = True; continue
        z = Z[:, m].reshape(n, n)[a - 1:a + 2, b - 1:b + 2]
        gx = (z[1, 2] - z[1, 0]) / 2; gy = (z[2, 1] - z[0, 1]) / 2
        hxx = z[1, 2] - 2 * z[1, 1] + z[1, 0]; hyy = z[2, 1] - 2 * z[1, 1] + z[0, 1]
        hxy = (z[2, 2] - z[2, 0] - z[0, 2] + z[0, 0]) / 4
        det = hxx * hyy - hxy ** 2
        if det > 0 and hxx < 0:
            dx = -(hyy * gx - hxy * gy) / det; dy = -(hxx * gy - hxy * gx) / det
            dx = float(np.clip(dx, -1, 1)); dy = float(np.clip(dy, -1, 1))
        else:
            dx = dy = 0.0
        out[m] = ax[b] + dx * h, ax[a] + dy * h
    return out, edge


def pixel_test(S, D, W, Dm, Wm, sg, P, t0, dur, win, order, sigmask, stars, rng, floor=0.10):
    qs, grid = S.qs, S.grid
    T, X, H = template(dur, win, order)
    e, idx = events(grid, D, W, P, t0)
    mk, mk0 = S.masks(), S.masks([sigmask])
    ax = np.arange(-12, 12.01, 0.5)
    ge, gn = np.meshgrid(ax, ax)                       # index: [north, east]
    pos = np.vstack([ge.ravel(), gn.ravel()])
    use, rows, y, Yn, Tg, season, dep = [], [], [], [], [], [], []
    st_pos, img = [], {}
    for iq, Q in enumerate(qs):
        i = idx[grid.qi[idx] == iq]
        if i.size == 0: continue
        cs, ms = grid.c[i].astype(np.int64), grid.m[i].astype(np.int64)
        om = W[i].copy(); iv = om.sum() * sg[iq] ** 2; om /= om.sum()
        WA = np.zeros(Q.t.size); WB = np.zeros(Q.t.size)
        stack_weights(mk[iq], T, X, H, cs, ms, om, WA, WB)
        Dq, Bq = WA @ Q.F, WB @ Q.F
        A, v = pixel_ses(Q.F, mk0[iq], T, X, H, 2, MININ, MINSIDE)
        k = np.isfinite(v)
        if k.sum() < 60: continue
        A = A[k] / np.sqrt(v[k])[:, None]
        Vp = np.array([mad(A[:, p]) for p in range(A.shape[1])]) ** 2
        Vp = np.maximum(Vp, 1e-3 * np.median(Vp))
        sd = np.sqrt(Vp / iv)
        sd[~Q.fit] = 1e12                                   # full pixels say nothing about the position
        # noise images: the same number of dips at random other times of the same quarter
        ok = np.flatnonzero((grid.qi == iq) & (Wm > 0))
        if ok.size < 200: continue
        Z = np.zeros((NPIX, Q.x.size))
        for r in range(NPIX):
            j = rng.choice(ok, i.size)
            o = Wm[j].copy(); o /= o.sum()
            a = np.zeros(Q.t.size); b = np.zeros(Q.t.size)
            stack_weights(mk0[iq], T, X, H, grid.c[j].astype(np.int64), grid.m[j].astype(np.int64), o, a, b)
            Z[r] = a @ Q.F
        off = Q.Mi @ pos
        G = np.zeros((pos.shape[1], Q.x.size))
        prf_grid(Q.x, Q.y, Q.xt + off[0], Q.yt + off[1], Q.shape, G)
        so = Q.Mi @ Q.rel.T
        GN = np.zeros((len(stars), Q.x.size))
        prf_grid(Q.x, Q.y, Q.xt + so[0], Q.yt + so[1], Q.shape, GN)
        F = Q.flux[0]
        use.append(iq); rows.append(G * F / sd); y.append(Dq / sd); Yn.append(Z / sd)
        Tg.append((Bq - Q.model_n - Q.const) / sd); st_pos.append(GN * F / sd)
        season += [Q.season] * Q.x.size; dep += [iq] * Q.x.size
        img[f"q{Q.q}"] = np.array([Q.x, Q.y, Dq, sd, Bq, Bq - Q.model_n - Q.const])
        img[f"q{Q.q}_pos"] = np.array([Q.xt, Q.yt, Q.season, i.size]); img[f"q{Q.q}_M"] = Q.M
    R = np.concatenate(rows, 1); y = np.concatenate(y); Yn = np.concatenate(Yn, 1); Tg = np.concatenate(Tg)
    RN = np.concatenate(st_pos, 1)
    season = np.array(season); dep = np.array(dep)

    def solve(sel):
        """Position of the missing light. On the target the template is the star's own observed image, so a
        flaw of the light profile does not count as an offset; dips planted in noise images calibrate it."""
        nr = np.sqrt((R[:, sel] ** 2).sum(1)); nr = np.maximum(nr, 0.05 * nr.max())
        nt = np.sqrt((RN[:, sel] ** 2).sum(1))
        tg = Tg[sel]; nT = math.sqrt((tg ** 2).sum())
        St = float(tg @ y[sel] / nT); amp = St / nT                 # relative depth if on the target
        S0 = np.maximum((R[:, sel] @ y[sel]) / nr, 0)
        inj = Yn[:, sel] + max(amp, 0) * tg[None, :]
        Si = np.maximum((R[:, sel] @ inj.T) / nr[:, None], 0)
        p0, e0 = peak2d(S0[:, None] ** 2, ax); pi, ei = peak2d(Si ** 2, ax)
        med = np.median(pi, 0)
        dd = pi - med
        r = np.hypot(dd[:, 0], dd[:, 1]); cut = 3.5 * max(np.median(r) / 1.1774, 0.02)
        g = r < cut
        C = np.cov(dd[g].T) if g.sum() > 20 else np.cov(dd.T)
        C = np.array(C) * 1.03 + np.eye(2) * floor ** 2
        o = p0[0] - med
        maha = float(math.sqrt(o @ np.linalg.solve(C, o)))
        # gain of a free position over the target, against the same gain for dips planted on the target
        Sti = (inj @ tg) / nT
        gain = float(S0.max() ** 2 - max(St, 0) ** 2)
        gi = Si.max(0) ** 2 - np.maximum(Sti, 0) ** 2
        base = float(np.median(gi)); sc = max(1.0, float(np.mean(np.clip(gi - gi.min(), 0, 30))) / 2.0)
        sg = math.sqrt(max(gain - base, 0) / sc)
        res = dict(e=float(o[0]), n=float(o[1]), err=float(math.sqrt(0.5 * np.trace(C))), sig=min(maha, sg) if S0.max() > 0 else 0.0,
                   sig_pos=maha, sig_gain=sg, gain=gain, gain_p=float((gi >= gain).mean()), edge=bool(e0[0]), far=float((~g).mean()),
                   s_best=float(S0.max()), depth_t=amp * 1e6, s_t=St, raw_e=float(p0[0][0]), raw_n=float(p0[0][1]),
                   bias_e=float(med[0]), bias_n=float(med[1]))
        noise_t = (Yn[:, sel] @ tg) / nT
        res["s_t_noise"] = float(np.std(noise_t)); res["s_t_noise_mean"] = float(np.mean(noise_t))
        res["chi2"] = float((y[sel] ** 2).sum() - St ** 2); res["npix"] = int(sel.sum())
        cf = (Yn[:, sel] ** 2).sum(1) - noise_t ** 2
        res["chi2_noise"] = float(np.median(cf)); res["chi2_p"] = float((cf >= res["chi2"]).mean())
        # each Gaia neighbour against the target, alone and both together
        nb = []
        for k in range(1, len(stars)):
            rk = RN[k, sel]
            if nt[k] < 0.03 * nt[0]: continue
            sk = float(rk @ y[sel] / nt[k]); ak = sk / nt[k]
            fr = 10 ** (-0.4 * (stars[k]["g"] - stars[0]["g"]))
            t = max(St, 0) ** 2 - max(sk, 0) ** 2
            ti = np.maximum(Sti, 0) ** 2 - np.maximum((inj @ rk) / nt[k], 0) ** 2
            inn = Yn[:, sel] + max(ak, 0) * rk[None, :]
            tn = np.maximum((inn @ tg) / nT, 0) ** 2 - np.maximum((inn @ rk) / nt[k], 0) ** 2
            A = np.array([tg, rk]); G = A @ A.T
            both = [None, None]
            if np.linalg.cond(G) < 1e6:
                x = np.linalg.solve(G, A @ y[sel]); xn = np.linalg.solve(G, A @ Yn[:, sel].T).std(1)
                both = [round(float(x[0] / xn[0]), 1), round(float(x[1] / xn[1]), 1)]
            nb.append(dict(sid=stars[k]["sid"], e=round(float(qs[use[0]].rel[k][0]), 2), n=round(float(qs[use[0]].rel[k][1]), 2),
                           g=stars[k]["g"], s=sk, dchi2=float(t), own_depth=ak / fr if fr > 0 else np.inf,
                           p_target=float((ti <= t).mean()), p_neigh=float((tn >= t).mean()), both=both))
        res["nb"] = nb
        return res

    allsel = np.ones(y.size, bool)
    out = solve(allsel)
    out["season"] = {int(s): {k: v for k, v in solve(season == s).items() if k in ("e", "n", "err", "sig", "sig_pos", "sig_gain", "gain_p", "s_best", "s_t", "depth_t", "edge")}
                     for s in sorted(set(season.tolist()))}
    qq = []
    for iq in use:
        sel = dep == iq
        r = solve(sel)
        qq.append(dict(q=S.qs[iq].q, e=round(r["e"], 2), n=round(r["n"], 2), err=round(r["err"], 2), s_t=round(r["s_t"], 2),
                       s_best=round(r["s_best"], 2), edge=r["edge"]))
    out["quarters"] = qq
    return out, img


# ----------------------------------------------------------------------------------------------- one signal
def check(sg0, star, stars):
    tt = time.time()
    rng = np.random.default_rng(1000 + int(sg0["id"][1:]))
    P0, t00, dur0 = sg0["P"], sg0["t0"], sg0["dur"]
    r = dict(id=sg0["id"], kic=sg0["kic"], P0=P0, t00=t00, dur0_h=dur0 * 24)
    qs = load_star(sg0["kic"]); mean_images(qs)
    pm, ratio = fit_images(qs, stars)
    r["n_quarters"] = len(qs)
    r["pm_arcsec_yr"] = [round(float(v), 3) for v in pm]
    r["prf_rms"] = float(np.median([np.sqrt(np.mean(Q.resid ** 2)) / Q.B.max() for Q in qs]))
    half0 = 0.75 * dur0 + 0.03                          # generous mask of the signal's own dips
    win0 = min(max(9.0, 72 * dur0), (P0 - dur0) * 24)
    for Q in qs:
        w = (Q.good & ~in_dip(Q.t, P0, t00, half0)).astype(np.uint8)
        pick_aperture(Q, w, dur0, win0, 2)
        light_curve(Q)
    r["ap_pixels"] = [int(Q.ap.sum()) for Q in qs]
    r["share"] = {int(Q.q): round(Q.share, 3) for Q in qs}
    r["flux"] = float(np.median([Q.fmed for Q in qs]))
    r["n_outliers"] = int(sum(Q.nout for Q in qs))
    S = Star(qs); grid = S.grid
    r["n_good"] = int(sum(Q.good.sum() for Q in qs))
    r["t_prep"] = time.time() - tt

    # --- other dips of this star (the signal's own dips masked)
    cf = os.path.join(HERE, "cache", f"search_{sg0['id']}.json")       # the slow search is kept between runs
    if os.path.exists(cf):
        oth, singles, notes, ceil = json.load(open(cf))
    else:
        oth, singles, notes, ceil = find_dips(S, [(P0, t00, half0)])
        json.dump(clean([oth, singles, notes, ceil]), open(cf, "w"))
    r["search_ceiling"] = ceil
    r["others"], r["others_skipped"] = [], notes
    r["single_dips"] = [round(float(q[1]), 3) for q in singles]
    keep = []
    for (P, t, half, b, hh, dd, kk) in oth:
        n0 = np.arange(math.ceil((grid.t0 - t00) / P0), math.floor((grid.u[-1] - t00) / P0) + 1)
        tev = t00 + n0 * P0
        hit = float(in_dip(tev, P, t, half + 0.5 * dur0).mean())
        rel = simple_ratio(P, P0)
        dphi = ((t - t00 + 0.5 * P0) % P0 - 0.5 * P0)
        selfw = (abs(P / P0 - 1) < 0.002 and abs(dphi) < 2.0 * dur0 + 0.05)
        r["others"].append(dict(P=P, t0=t, dur_h=hh, mes=b, depth_ppm=dd * 1e6, n=int(kk), ratio=rel, dt_from_signal=float(dphi),
                                signal_dips_hit=hit, own_wing=bool(selfw)))
        if not selfw: keep.append((P, t, half))
    S.others = keep + singles
    r["t_search"] = time.time() - tt

    # --- window and polynomial: the pair with the smallest scatter at false clocks (signal masked)
    sigm = (P0, t00, half0)
    Pf, tf = false_clocks(rng, P0, t00, 400)
    best = None; tab = []
    for wh in (3.0, 4.5, 6.5, 9.0, 13.0, 20.0):
        for od in (1, 2, 3):
            if wh < 18 * dur0 + (0.5 if od < 3 else 2.0) or wh > (P0 - dur0) * 24 or (od == 1 and wh > 9.1): continue
            D, W, sg, _ = S.series(dur0, wh, od, [sigm])
            d, s, k = clocks(D, W, grid.t0, Pf, tf)
            ok = k >= 0.6 * np.median(k)
            sc = float(np.std(d[ok]))
            tab.append((wh, od, round(sc * 1e6, 2)))
            if best is None or sc < best[0]: best = (sc, wh, od)
    _, win, order = best
    r["window_h"], r["order"], r["window_table"] = win, order, tab

    # --- small search in period, time and length, within the stated errors
    dPs = P0 * np.arange(-7, 8) * 7e-6; dts = np.arange(-5, 6) * DU
    facs = (0.67, 0.77, 0.88, 1.0, 1.15, 1.3, 1.5)
    ser, b1 = {}, (-1e9,)
    for f in facs:
        dm = S.series(dur0 * f, win, order, [sigm]); du = S.series(dur0 * f, win, order, noise=dm[2])
        ser[f] = (du, dm)
        b, i, j = refine(du[0], du[1], grid.t0, P0, t00, dPs, dts)
        if b > b1[0]: b1 = (b, P0 + dPs[i], t00 + dts[j], f, abs(i - 7) == 7, abs(j - 5) == 5)
    d0, s0, k0 = clock(ser[1.0][0][0], ser[1.0][0][1], grid.t0, P0, t00)
    r["given_sigma"], r["given_depth_ppm"] = d0 / s0, d0 * 1e6
    _, P1, t1, f1, eP, eT = b1
    dur1 = dur0 * f1
    r.update(P1=P1, t1=t1, dur1_h=dur1 * 24, at_period_edge=bool(eP), at_time_edge=bool(eT))
    (D, W, sg, _), (Dm, Wm, _, _) = ser[f1]
    d1, s1, k1 = clock(D, W, grid.t0, P1, t1)
    r.update(depth_ppm=d1 * 1e6, err_ppm=s1 * 1e6, sigma=d1 / s1, n_dips=int(k1))
    r["noise_per_dip_ppm"] = float(np.median(1 / np.sqrt(W[W > 0]))) * 1e6

    # --- is the dip really at the stated period and time, or stronger close by?
    wP = P0 * np.arange(-70, 71) * 7e-6; nt = int(min(0.5, 0.45 * P0) / DU); wt = np.arange(-nt, nt + 1) * DU
    b, i, j = refine(D, W, grid.t0, P0, t00, wP, wt)
    r["wide"] = dict(sigma=float(b), dP_over_P=float(wP[i] / P0), dt=float(wt[j]))
    # --- the same with the photometer's aperture
    sav = [(Q.ap, Q.f, Q.w0, Q.fmed) for Q in qs]
    for Q in qs:
        if Q.opt.any(): Q.ap = Q.opt.copy(); light_curve(Q)
    dm = S.series(dur1, win, order, [sigm]); du = S.series(dur1, win, order, noise=dm[2])
    a, b, _ = clock(du[0], du[1], grid.t0, P1, t1)
    r["other_aperture"] = dict(sigma=a / b, depth_ppm=a * 1e6, err_ppm=b * 1e6)
    for Q, v in zip(qs, sav): Q.ap, Q.f, Q.w0, Q.fmed = v
    # --- and with the pixel weights that give the least noise for a dip of the target (depth = share of its own light)
    T, X, H = template(dur1, win, order)
    Pw, tw = false_clocks(rng, P1, t1, 400)
    for Q, w in zip(qs, S.masks([sigm])):
        if Q.B.max() > SATURATED: continue
        A, v = pixel_ses(Q.F, w, T, X, H, 2, MININ, MINSIDE)
        k = np.isfinite(v)
        if k.sum() < 200: continue
        A = A[k] / np.sqrt(v[k])[:, None]
        z = A[:, Q.ap].sum(1); A = A[np.abs(z - np.median(z)) < 5 * mad(z)]
        A = np.clip(A, -6 * np.sqrt(Q.Vp), 6 * np.sqrt(Q.Vp))
        C = np.cov(A.T); C += 0.03 * np.diag(np.diag(C))
        wt = np.linalg.solve(C, Q.tgt)
        x = Q.F @ wt; m = np.median(x[Q.good])
        g = 1 + (x - m) / (Q.tgt @ wt)
        i0 = np.arange(g.size); y = g.copy(); y[~Q.good] = np.interp(i0[~Q.good], i0[Q.good], g[Q.good])
        rr = y - median_filter(y, 13, mode="nearest"); sd = mad(rr[Q.good])
        Q.f, Q.w0 = g, Q.good & (rr < 4.5 * sd) & (rr > -12 * sd)
    dm = S.series(dur1, win, order, [sigm]); du = S.series(dur1, win, order, noise=dm[2])
    a, b, _ = clock(du[0], du[1], grid.t0, P1, t1)
    d, s, k = clocks(dm[0], dm[1], grid.t0, Pw, tw); ok = k >= 0.6 * k1
    r["weighted"] = dict(sigma=a / b, depth_ppm=a * 1e6, err_ppm=b * 1e6, sigma_own=a / b / float(np.std(d[ok] / s[ok])))
    for Q, v in zip(qs, sav): Q.ap, Q.f, Q.w0, Q.fmed = v

    # --- the star's own noise
    Pf, tf = false_clocks(rng, P1, t1, NFALSE)
    d, s, k = clocks(Dm, Wm, grid.t0, Pf, tf)
    ok = (k >= 0.6 * k1)
    z = d[ok] / s[ok]
    spread = float(np.std(z))
    r.update(n_false=int(ok.sum()), false_spread=spread, false_mad=mad(z), false_mean=float(z.mean()),
             own_noise_ppm=spread * s1 * 1e6, sigma_own=d1 / s1 / spread, strongest_false=float(z.max()) / spread,
             deepest_neg_false=float(z.min()) / spread)
    # the same small search at false clocks
    Pf, tf = false_clocks(rng, P0, t00, NFREF)
    zr = np.full(NFREF, -9.0)
    for q in range(NFREF):
        for f in facs:
            dm = ser[f][1]
            b, i, j = refine(dm[0], dm[1], grid.t0, Pf[q], tf[q], Pf[q] / P0 * dPs, dts)
            zr[q] = max(zr[q], b)
    r.update(ref_false_median=float(np.median(zr)), ref_false_max=float(zr.max()), ref_false_std=float(zr.std()))

    # --- all other phases at exactly this period
    np_ = int(P1 / DU)
    ph = np.arange(np_) * DU
    d, s, k = clocks(D, W, grid.t0, np.full(np_, P1), t1 + ph)
    z = np.where(k >= 0.4 * k1, d / s, 0.0)
    far = np.minimum(ph, P1 - ph) > dur1 + 0.03
    if far.any():
        i = int(np.argmax(np.where(far, z, -99))); r["phase_best_other"] = dict(sigma=float(z[i]), phase=float(ph[i] / P1), days=float(ph[i]), depth_ppm=float(d[i] * 1e6))
        r["phase_std"] = float(np.std(z[far])); r["phase_min"] = float(z[far].min())
    hp = np.abs(ph / P1 - 0.5) * P1 < 0.5 * dur1 + 0.5 * DU
    if hp.any():
        i = np.flatnonzero(hp)[np.argmin(np.abs(ph[hp] / P1 - 0.5))]
        r["half_phase"] = dict(depth_ppm=float(d[i] * 1e6), sigma=float(z[i]), best_sigma=float(z[hp].max()))
    near = np.minimum(ph, P1 - ph) <= dur1 + 0.03
    i = int(np.argmax(np.where(near, z, -99))); x = ph[i] if ph[i] < P1 / 2 else ph[i] - P1
    r["best_time_shift_d"] = float(x)

    # --- event by event
    e, idx = events(grid, D, W, P1, t1)
    di, wi, qi, ui = D[idx], W[idx], grid.qi[idx], grid.u[idx]
    wm = lambda m: (float((di[m] * wi[m]).sum() / wi[m].sum() * 1e6), float(1e6 / math.sqrt(wi[m].sum()))) if m.any() else (float("nan"), float("nan"))
    odd = (e % 2) != 0
    r["odd"], r["even"] = wm(odd), wm(~odd)
    tm = 0.5 * (min(Q.t[0] for Q in qs) + max(Q.t[-1] for Q in qs))
    a, b = wm(ui < tm), wm(ui >= tm)
    r["first"], r["second"] = a, b
    sea = np.array([S.qs[q].season for q in qi])
    r["season"] = {int(k): wm(sea == k) + (int((sea == k).sum()),) for k in range(4)}
    shr = np.array([S.qs[q].share for q in qi])
    dc, wc = di / shr, wi * shr ** 2
    Dc = float((dc * wc).sum() / wc.sum()); r["depth_corr_ppm"] = Dc * 1e6
    chi = lambda g: float(sum(((dc[g == k] * wc[g == k]).sum() / wc[g == k].sum() - Dc) ** 2 * wc[g == k].sum() for k in set(g.tolist())))
    r["season_corr"] = {int(k): [float((dc[sea == k] * wc[sea == k]).sum() / wc[sea == k].sum() * 1e6), float(1e6 / math.sqrt(wc[sea == k].sum()))] for k in range(4) if (sea == k).any()}
    r["season_chi2"], r["season_dof"] = chi(sea), len(set(sea.tolist())) - 1
    r["quarter_chi2"], r["quarter_dof"] = chi(qi), len(set(qi.tolist())) - 1
    r["quarter_depths"] = {int(S.qs[k].q): [round(v, 1) for v in wm(qi == k)] + [int((qi == k).sum())] for k in sorted(set(qi.tolist()))}
    zi = di * np.sqrt(wi); con = di * wi / (di * wi).sum()
    r["event_chi2"], r["event_dof"] = float(((di - d1) ** 2 * wi).sum()), int(di.size - 1)
    o = np.argsort(con)[::-1]
    kp = np.ones(di.size, bool); kp[o[:2]] = False
    r["top2_share"] = float(con[o[:2]].sum()); r["sigma_wo_top2"] = float((di[kp] * wi[kp]).sum() / math.sqrt(wi[kp].sum())) if kp.any() else 0.0
    r["positive_share"] = float((di > 0).mean())
    cl = np.abs(di - d1) * np.sqrt(wi) < 3.5
    r["sigma_clipped"] = float((di[cl] * wi[cl]).sum() / math.sqrt(wi[cl].sum())); r["n_clipped"] = int((~cl).sum())
    if di.size <= 60:
        r["events"] = [[int(a), round(float(b), 3), int(S.qs[c].q), round(float(x) * 1e6), round(float(y), 2)] for a, b, c, x, y in zip(e, ui, qi, di, zi)]
    else:
        r["events_strongest"] = [[int(e[q]), round(float(ui[q]), 3), round(float(zi[q]), 2)] for q in o[:5]]
    # do the dips keep their time? four stretches of the mission, each with a free shift of the time
    edges = np.linspace(grid.t0 + 1, grid.u[-1] - 1, 5); dr = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (grid.u >= a) & (grid.u < b)
        Dm4, Wm4 = np.where(m, D, 0.0), np.where(m, W, 0.0)
        sh = np.arange(-12, 13) * DU; v = [clock(Dm4, Wm4, grid.t0, P1, t1 + q) for q in sh]
        z = np.array([q[0] / q[1] if q[2] else 0.0 for q in v]); i = int(np.argmax(z))
        dr.append([round(float(z[12]), 2), round(float(v[12][0] * 1e6), 1), round(float(sh[i]), 3), round(float(z[i]), 2)])
    r["stretches"] = dr
    # multiples and fractions of the period
    r["multiples"] = {n: [round(float((di[(e % n) == j] * wi[(e % n) == j]).sum() / math.sqrt(max(wi[(e % n) == j].sum(), 1e-30))), 2) for j in range(n)] for n in (2, 3, 4)}
    fr = {}
    for n in (2, 3):
        a, b, c = clock(D, W, grid.t0, P1 / n, t1); fr[n] = round(a / b, 2) if c else None
    r["fractions"] = fr

    # --- length of the dip
    hs = np.geomspace(max(0.7, 0.4 * dur1 * 24), min(3.2 * dur1 * 24, 0.35 * P1 * 24, 14.0), 13)
    zs = []
    for h in hs:
        wd = max(win, 0.75 * h + 3)
        dm = S.series(h / 24, wd, order, [sigm]); du = S.series(h / 24, wd, order, noise=dm[2])
        zs.append(max(clock(du[0], du[1], grid.t0, P1, t1 + j * DU)[k0 * 0] / clock(du[0], du[1], grid.t0, P1, t1 + j * DU)[1] for j in (-2, -1, 0, 1, 2)))
    zs = np.array(zs); i = int(np.argmax(zs)); ok = zs ** 2 > zs[i] ** 2 - 1.0
    r["length_scan"] = [[round(float(h), 2), round(float(q), 2)] for h, q in zip(hs, zs)]
    r["length_best_h"], r["length_range_h"] = float(hs[i]), [float(hs[ok].min()), float(hs[ok].max())]
    r["tmax_h"] = tmax_hours(star, P1, math.sqrt(max(r["depth_corr_ppm"], 1.0) * 1e-6 / 1.2))
    r["rp_earth"] = math.sqrt(max(r["depth_corr_ppm"], 0) * 1e-6 / 1.2) * star["radius_sun"] * 109.1

    # --- folded light curve
    T, X, H = template(dur1, win, order)
    half = min(H - 1, int(round(max(3 * dur1, 5 / 24) / DT))) + 0.5
    nb = int(2 * half * 2)
    num, den = np.zeros(nb), np.zeros(nb)
    for iq, (Q, w) in enumerate(zip(S.qs, S.masks())):
        k = grid.qi[idx] == iq
        if k.any():
            residual_profile(Q.f, w, T, X, H, grid.c[idx[k]].astype(np.int64), grid.m[idx[k]].astype(np.int64), np.full(k.sum(), 1 / sg[iq] ** 2), half, nb, num, den)
    tau = (np.arange(nb) + 0.5) / nb * 2 * half - half
    ok = den > 0
    r["fold"] = dict(h=[round(float(v), 3) for v in tau[ok] * DT * 24], ppm=[round(float(v), 1) for v in num[ok] / den[ok] * 1e6],
                     err=[round(float(v), 1) for v in 1e6 / np.sqrt(den[ok])])
    r["variation"] = variation(S, P1, t1, dur1)

    # --- does the method return the depth of a dip that was put in?
    Pi, ti = P1 * 1.0137, t1 + 0.37 * P1
    amp = max(d1, 8 * s1)
    a = clock(Dm, Wm, grid.t0, Pi, ti)[0]
    sav = [(Q.F, Q.f, Q.w0) for Q in qs]
    sub = (np.arange(11) - 5) / 11.0
    for Q in qs:
        ta = ((Q.t[:, None] + sub[None, :] * DT) - ti + 0.5 * Pi) % Pi - 0.5 * Pi
        Q.F = Q.F * (1 - amp * transit_shape(ta, dur1).mean(1))[:, None]
        light_curve(Q)
    dm = S.series(dur1, win, order, [sigm], noise=sg)
    r["recovered"] = float((clock(dm[0], dm[1], grid.t0, Pi, ti)[0] - a) / amp)
    for Q, v in zip(qs, sav): Q.F, Q.f, Q.w0 = v

    # --- where the light goes missing
    r["pix"], img = pixel_test(S, D, W, Dm, Wm, sg, P1, t1, dur1, win, order, sigm, stars, rng)
    np.savez(os.path.join(HERE, "cache", f"img_{sg0['id']}.npz"), **img)
    r["seconds"] = time.time() - tt
    return r


def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)): return None if not np.isfinite(o) else float(f"{float(o):.7g}") if abs(o) < 1e3 else round(float(o), 6)
    if isinstance(o, np.integer): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    return o


if __name__ == "__main__":
    sig, stars, gaia = load_inputs()
    want = sys.argv[1:]
    for s in sig:
        if want != ["all"] and s["id"] not in want: continue
        try:
            r = check(s, stars[s["kic"]], gaia[s["kic"]])
        except Exception as ex:
            r = dict(id=s["id"], kic=s["kic"], error=repr(ex), trace=traceback.format_exc()[-1500:])
        with open(OUTFILE, "a") as f:
            f.write(json.dumps(clean(r)) + "\n")
        if "error" in r: print(s["id"], "ERROR", r["trace"], flush=True)
        else: print(f"{r['id']} {r['kic']} sigma {r['sigma']:.1f} own {r['sigma_own']:.1f} strongest false {r['strongest_false']:.1f} offset {r['pix']['sig']:.1f} time {r['seconds']:.0f} s", flush=True)
