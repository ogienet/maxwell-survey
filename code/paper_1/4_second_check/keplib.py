"""keplib: measuring periodic dips in Kepler long-cadence target pixels (independent check).

Idea of the measurement
  * A dip of a given length is fitted at a given mid-time together with a low-order polynomial for the
    slow changes, in a window around that time (one linear least-squares fit). The dip is therefore never
    "flattened away". This gives, for every possible mid-time (step 7.4 min), a depth and its error.
  * Depths of a clock (period, time) are the weighted means of the single depths at its mid-times.
    The signal and all false clocks go through the same lines of code.
  * The very same linear weights, applied to every pixel instead of the summed light, give the image of
    the missing light (difference image).
"""
import os, csv, json, math, warnings
import numpy as np
from numba import njit
from scipy.optimize import least_squares
from scipy.ndimage import median_filter

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "cache")

DT = 29.4244 / 1440.0          # long cadence in days
NSUB = 4                       # mid-times per cadence
DU = DT / NSUB                 # step of the uniform grid of mid-times (days)
# attitude tweak, safe mode, coarse point, earth point, desaturation, argabrightening (2), manual exclude,
# detector anomaly, no fine point, no data
BAD = 1 | 2 | 4 | 8 | 32 | 64 | 256 | 4096 | 16384 | 32768 | 65536


# ----------------------------------------------------------------------------------------------- tables
def table(name):
    with open(os.path.join(HERE, name)) as f:
        return list(csv.DictReader(f))


def load_inputs():
    sig = [dict(id=r["id"], kic=int(r["kic"]), P=float(r["period_days"]), t0=float(r["t0_bkjd"]),
                dur=float(r["duration_hours"]) / 24) for r in table("signals.csv")]
    stars = {int(r["kic"]): {k: float(v) for k, v in r.items() if k != "kic"} for r in table("stars.csv")}
    gaia = {}
    for r in table("gaia_stars_within_20_arcsec.csv"):
        gaia.setdefault(int(r["kic"]), []).append(
            dict(sid=r["source_id"], ra=float(r["ra"]), dec=float(r["dec"]),
                 e=float(r["east_arcsec"]), n=float(r["north_arcsec"]), g=float(r["gmag"] or 21.0)))   # no magnitude in the list: taken as faint (21)
    for k in gaia:
        gaia[k].sort(key=lambda s: math.hypot(s["e"], s["n"]) + (0 if s["g"] < 17.2 else 5))
        gaia[k].sort(key=lambda s: 0 if math.hypot(s["e"], s["n"]) < 0.75 else 1)
    return sig, stars, gaia


def common_times():
    """Moments at which many of the stars dip or brighten together (written by common.py)."""
    f = os.path.join(HERE, "common_times.json")
    return json.load(open(f)) if os.path.exists(f) else []


class Quarter:
    pass


COMMON = common_times()


def load_star(kic):
    z = np.load(os.path.join(CACHE, f"{kic}.npz"))
    out = []
    for q in z["quarters"]:
        g = lambda k: z[f"q{q}_{k}"]
        t = g("time")
        fin = np.flatnonzero(np.isfinite(t))
        a, b = fin[0], fin[-1] + 1
        Q = Quarter()
        Q.q = int(q)
        Q.channel = int(g("channel"))
        t = t[a:b].copy()
        i = np.arange(t.size)
        ok = np.isfinite(t)
        t[~ok] = np.interp(i[~ok], i[ok], t[ok])
        Q.t = t
        F = g("flux")[a:b].astype(np.float64)
        Q.qual = g("qual")[a:b]
        Q.good = ok & ((Q.qual & BAD) == 0) & np.isfinite(F).all(axis=1)
        for (a0, b0, _) in COMMON:
            Q.good &= ~((t >= a0) & (t <= b0))
        F[~np.isfinite(F)] = 0.0
        Q.F = F
        Q.bkg = g("bkg")[a:b].astype(np.float64)
        Q.x = g("x").astype(float)
        Q.y = g("y").astype(float)
        Q.opt = g("opt")
        w = g("wcs")
        Q.crpix = np.array([w[0] - 1, w[1] - 1])
        Q.crval = np.array([w[2], w[3]])
        Q.M = np.array([[w[4] * w[6], w[4] * w[7]], [w[5] * w[8], w[5] * w[9]]]) * 3600.0  # arcsec per pixel
        Q.Mi = np.linalg.inv(Q.M)
        out.append(Q)
    ch1 = {Q.channel: Q.q % 4 for Q in out if Q.q > 0}
    for Q in out:
        Q.season = Q.q % 4 if Q.q > 0 else ch1.get(Q.channel, 0)   # quarter 0 shares the chip of quarter 1
    return out


# ------------------------------------------------------------------------------------- template and fits
def transit_shape(tau, dur, b=0.3, u=0.6):
    x = 2 * np.abs(tau) / dur
    mu = np.sqrt(np.clip((1 - b * b) * (1 - x * x), 0, None))
    s = (1 - u * (1 - mu)) / (1 - u * (1 - math.sqrt(1 - b * b)))
    return np.where(x < 1, s, 0.0)


def template(dur, half_hours, order):
    """Dip shape (depth 1 at mid-transit, limb darkened, averaged over the exposure) and polynomials."""
    H = max(3, int(round(half_hours / 24 / DT)))
    j = np.arange(-H, H + 1)
    T = np.zeros((NSUB, j.size))
    X = np.zeros((NSUB, j.size, order + 1))
    sub = (np.arange(21) - 10) / 21.0
    for m in range(NSUB):
        phi = m / NSUB
        T[m] = transit_shape(((j - phi)[:, None] + sub[None, :]) * DT, dur).mean(axis=1)
        for p in range(order + 1):
            X[m, :, p] = ((j - phi) / H) ** p
    return T, X, H


@njit(cache=True)
def _ok(w, T, H, c, m, minin, minside):
    """Enough good cadences in the dip and on both sides?"""
    n = w.size
    tin = 0.0; tall = 0.0; l = 0; r = 0; lt = 0; rt = 0
    for j in range(2 * H + 1):
        i = c + j - H
        tt = T[m, j]
        tall += tt
        if tt == 0.0:
            if j < H: lt += 1
            else: rt += 1
        if i < 0 or i >= n or w[i] == 0:
            continue
        if tt > 0: tin += tt
        elif j < H: l += 1
        else: r += 1
    need_l = max(2.0, minside * lt); need_r = max(2.0, minside * rt)
    return (tin >= minin * tall) and (l >= need_l) and (r >= need_r)


@njit(cache=True)
def _solve(S, TX, TT, FX, FT, nl, nr, tall, nl_all, nr_all, minin, minside, d, v):
    """Eliminate the polynomial for every mid-time; the last pivot gives depth and variance factor."""
    np1 = TX.shape[0]; K = np1 + 1
    N = np.zeros((K, K)); r = np.zeros(K)
    need_l = max(2.0, minside * nl_all); need_r = max(2.0, minside * nr_all)
    for c in range(TT.size):
        if TX[0, c] < minin * tall or nl[c] < need_l - 1e-6 or nr[c] < need_r - 1e-6: continue
        for a in range(np1):
            for b in range(np1): N[a, b] = S[a + b, c]
            N[a, np1] = -TX[a, c]; N[np1, a] = -TX[a, c]; r[a] = FX[a, c]
        N[np1, np1] = TT[c]; r[np1] = -FT[c]
        bad = False
        for a in range(np1):
            if N[a, a] <= 1e-12: bad = True; break
            for k in range(a + 1, K):
                q = N[k, a] / N[a, a]
                for b in range(a, K): N[k, b] -= q * N[a, b]
                r[k] -= q * r[a]
        if bad or N[np1, np1] <= 1e-9: continue
        d[c] = r[np1] / N[np1, np1]; v[c] = 1.0 / N[np1, np1]


def ses(f, w, T, X, H, minin, minside):
    """Depth and variance factor for every cadence c and sub-step m (mid-time = c + m/NSUB).
    All sums over the window are correlations, so gaps are treated exactly and the fit is fast."""
    n, ns, np1 = f.size, T.shape[0], X.shape[2]
    d = np.full((n, ns), np.nan); v = np.full((n, ns), np.nan)
    pad = np.zeros(H)
    wp = np.concatenate([pad, w.astype(float), pad])
    fp = np.concatenate([pad, np.where(w > 0, f - 1.0, 0.0), pad])
    j = np.arange(-H, H + 1)
    cor = lambda a, k: np.correlate(a, k, mode="valid")
    for m in range(ns):
        x = X[m, :, 1] if np1 > 1 else np.zeros(2 * H + 1)
        S = np.array([cor(wp, x ** k) for k in range(2 * np1 - 1)])
        TX = np.array([cor(wp, T[m] * x ** k) for k in range(np1)])
        FX = np.array([cor(fp, x ** k) for k in range(np1)])
        TT, FT = cor(wp, T[m] ** 2), cor(fp, T[m])
        lm, rm = ((T[m] == 0) & (j < 0)).astype(float), ((T[m] == 0) & (j >= 0)).astype(float)
        a, b = np.full(n, np.nan), np.full(n, np.nan)
        _solve(S, TX, TT, FX, FT, cor(wp, lm), cor(wp, rm), T[m].sum(), lm.sum(), rm.sum(), minin, minside, a, b)
        d[:, m] = a; v[:, m] = b
    return d, v


@njit(cache=True)
def ses_slow(f, w, T, X, H, minin, minside):
    """The same by direct sums; kept to check the fast version."""
    n = f.size; ns = T.shape[0]; J = 2 * H + 1; np1 = X.shape[2]; K = np1 + 1
    d = np.full((n, ns), np.nan); v = np.full((n, ns), np.nan)
    N = np.zeros((K, K)); r = np.zeros(K); row = np.zeros(K)
    for c in range(n):
        for m in range(ns):
            if not _ok(w, T, H, c, m, minin, minside):
                continue
            N[:] = 0.0; r[:] = 0.0
            for j in range(J):
                i = c + j - H
                if i < 0 or i >= n or w[i] == 0:
                    continue
                for p in range(np1): row[p] = X[m, j, p]
                row[np1] = -T[m, j]
                for a in range(K):
                    r[a] += row[a] * f[i]
                    for b in range(a, K): N[a, b] += row[a] * row[b]
            for a in range(K):
                for b in range(a): N[a, b] = N[b, a]
            bad = False
            for a in range(K - 1):
                if N[a, a] <= 1e-12: bad = True; break
                for k in range(a + 1, K):
                    q = N[k, a] / N[a, a]
                    for b in range(a, K): N[k, b] -= q * N[a, b]
                    r[k] -= q * r[a]
            if bad or N[K - 1, K - 1] <= 1e-9: continue
            d[c, m] = r[K - 1] / N[K - 1, K - 1]
            v[c, m] = 1.0 / N[K - 1, K - 1]
    return d, v


@njit(cache=True)
def coefs(w, T, X, H, c, m, g, b0):
    """Linear weights over cadences that give the depth (g) and the light at mid-time (b0) of one event."""
    n = w.size; J = 2 * H + 1; np1 = X.shape[2]; K = np1 + 1
    N = np.zeros((K, K)); row = np.zeros(K)
    for j in range(J):
        i = c + j - H
        if i < 0 or i >= n or w[i] == 0: continue
        for p in range(np1): row[p] = X[m, j, p]
        row[np1] = -T[m, j]
        for a in range(K):
            for b in range(K): N[a, b] += row[a] * row[b]
    I = np.linalg.inv(N)
    for j in range(J):
        i = c + j - H
        if i < 0 or i >= n or w[i] == 0:
            g[j] = 0.0; b0[j] = 0.0; continue
        for p in range(np1): row[p] = X[m, j, p]
        row[np1] = -T[m, j]
        s = 0.0; s0 = 0.0
        for a in range(K):
            s += I[K - 1, a] * row[a]; s0 += I[0, a] * row[a]
        g[j] = s; b0[j] = s0
    return I[K - 1, K - 1]


@njit(cache=True)
def stack_weights(w, T, X, H, cs, ms, om, WA, WB):
    """Sum of the event weights, each times om, into weights per cadence: WA for depth, WB for baseline."""
    n = w.size; J = 2 * H + 1
    g = np.zeros(J); b0 = np.zeros(J)
    for k in range(cs.size):
        coefs(w, T, X, H, cs[k], ms[k], g, b0)
        for j in range(J):
            i = cs[k] + j - H
            if 0 <= i < n:
                WA[i] += om[k] * g[j]; WB[i] += om[k] * b0[j]


@njit(cache=True)
def residual_profile(f, w, T, X, H, cs, ms, om, edges_half, nb, num, den):
    """Folded light curve: subtract the polynomial part of each event's fit and bin by time from mid-dip."""
    n = w.size; J = 2 * H + 1; np1 = X.shape[2]; K = np1 + 1; ns = T.shape[0]
    N = np.zeros((K, K)); r = np.zeros(K); row = np.zeros(K)
    for k in range(cs.size):
        c = cs[k]; m = ms[k]
        N[:] = 0; r[:] = 0
        for j in range(J):
            i = c + j - H
            if i < 0 or i >= n or w[i] == 0: continue
            for p in range(np1): row[p] = X[m, j, p]
            row[np1] = -T[m, j]
            for a in range(K):
                r[a] += row[a] * f[i]
                for b in range(K): N[a, b] += row[a] * row[b]
        s = np.linalg.solve(N, r)
        for j in range(J):
            i = c + j - H
            if i < 0 or i >= n or w[i] == 0: continue
            base = 0.0
            for p in range(np1): base += X[m, j, p] * s[p]
            tau = (j - H - m / ns)
            ib = int(math.floor((tau + edges_half) / (2 * edges_half) * nb))
            if 0 <= ib < nb:
                num[ib] += om[k] * (f[i] / base - 1.0); den[ib] += om[k]


# --------------------------------------------------------------------------------- uniform grid and clocks
class Grid:
    """Depth*weight and weight on a uniform grid of mid-times (step DU)."""
    def __init__(self, qs):
        self.t0 = min(Q.t[0] for Q in qs) - 1.0
        t1 = max(Q.t[-1] for Q in qs) + 1.0
        self.n = int((t1 - self.t0) / DU) + 2
        self.qi = np.full(self.n, -1, np.int16)
        self.c = np.zeros(self.n, np.int32)
        self.m = np.zeros(self.n, np.int8)
        u = self.t0 + np.arange(self.n) * DU
        self.u = u
        for iq, Q in enumerate(qs):
            s = (u >= Q.t[0] - 0.5 * DU) & (u <= Q.t[-1] + 0.5 * DU)
            x = np.interp(u[s], Q.t, np.arange(Q.t.size))
            k = np.rint(x * NSUB).astype(np.int64)
            c, m = k // NSUB, k % NSUB
            bad = c >= Q.t.size
            c[bad], m[bad] = Q.t.size - 1, 0
            self.qi[s] = iq; self.c[s] = c; self.m[s] = m

    def spread(self, dv):
        """dv: list per quarter of (d, v, sigma). Returns depth, weight arrays on the grid."""
        d = np.zeros(self.n); w = np.zeros(self.n)
        for iq, (dd, vv, sg) in enumerate(dv):
            s = self.qi == iq
            a = dd[self.c[s], self.m[s]]; b = vv[self.c[s], self.m[s]]
            ok = np.isfinite(a) & np.isfinite(b) & (sg > 0)
            aa = np.where(ok, a, 0.0); ww = np.where(ok, 1.0 / (np.where(ok, b, 1.0) * max(sg, 1e-12) ** 2), 0.0)
            d[s] = aa; w[s] = ww
        return d, w


@njit(cache=True, fastmath=True)
def clock(d, w, g0, P, t0):
    """Weighted mean depth, its error, and number of dips for one clock."""
    n = d.size
    e = math.ceil((g0 - t0) / P)
    sdw = 0.0; sw = 0.0; k = 0
    while True:
        i = int(round((t0 + e * P - g0) / DU_))
        if i >= n: break
        if i >= 0 and w[i] > 0:
            sdw += d[i] * w[i]; sw += w[i]; k += 1
        e += 1
    if sw <= 0: return 0.0, np.inf, 0
    return sdw / sw, 1.0 / math.sqrt(sw), k


DU_ = DU


@njit(cache=True, fastmath=True)
def clocks(d, w, g0, Ps, ts):
    n = Ps.size
    D = np.zeros(n); S = np.zeros(n); K = np.zeros(n, np.int64)
    for i in range(n):
        D[i], S[i], K[i] = clock(d, w, g0, Ps[i], ts[i])
    return D, S, K


@njit(cache=True, fastmath=True)
def refine(d, w, g0, P, t0, dPs, dts):
    """Best significance over a small grid of period and time offsets."""
    best = -1e9; bi = 0; bj = 0
    for i in range(dPs.size):
        for j in range(dts.size):
            D, S, k = clock(d, w, g0, P + dPs[i], t0 + dts[j])
            if k > 0 and D / S > best:
                best = D / S; bi = i; bj = j
    return best, bi, bj


def events(grid, d, w, P, t0):
    n0 = math.ceil((grid.t0 - t0) / P); n1 = math.floor((grid.t0 + (grid.n - 1) * DU - t0) / P)
    e = np.arange(n0, n1 + 1)
    i = np.rint((t0 + e * P - grid.t0) / DU).astype(np.int64)
    s = (i >= 0) & (i < grid.n)
    e, i = e[s], i[s]
    s = w[i] > 0
    return e[s], i[s]


@njit(cache=True, fastmath=True)
def fold_search(dw, w, step, Ps, minev):
    """Strongest clock for each trial period. The series has a uniform step, so a fold is a sum of shifted
    stretches of it: one sample per cycle and phase bin (bin = step)."""
    n = dw.size; nP = Ps.size
    a = dw.astype(np.float32); u = w.astype(np.float32); c = (w > 0).astype(np.float32)
    best = np.zeros(nP); ph = np.zeros(nP)
    nbm = int(Ps.max() / step) + 3
    num = np.zeros(nbm, np.float32); den = np.zeros(nbm, np.float32); cnt = np.zeros(nbm, np.float32)
    for ip in range(nP):
        x = Ps[ip] / step
        nb = int(x)
        if nb < 4: continue
        for j in range(nb):
            num[j] = 0; den[j] = 0; cnt[j] = 0
        k = 0
        while True:
            i0 = int(k * x + 0.5)
            m = min(nb, n - i0)
            if m <= 0: break
            for j in range(m): num[j] += a[i0 + j]
            for j in range(m): den[j] += u[i0 + j]
            for j in range(m): cnt[j] += c[i0 + j]
            k += 1
        bb = 0.0; kb = 0
        for j in range(nb):
            if cnt[j] >= minev and num[j] > 0:
                s = num[j] * num[j] / den[j]
                if s > bb: bb = s; kb = j
        best[ip] = math.sqrt(bb); ph[ip] = kb / x
    return best, ph


# ------------------------------------------------------------------- fast folding over all periods at once
@njit(cache=True, fastmath=True)
def _merge(A, B, r0, h, m, p):
    """Folds of h and of m-h cycles -> folds of m cycles for total drifts 0..m-1 samples."""
    t = m - h
    for s in range(m):
        a = int(s * (h - 1) / (m - 1) + 0.5); b = int(s * (t - 1) / (m - 1) + 0.5)
        q = (s - b) % p
        for j in range(p - q): B[r0 + s, j] = A[r0 + a, j] + A[r0 + h + b, j + q]
        for j in range(p - q, p): B[r0 + s, j] = A[r0 + a, j] + A[r0 + h + b, j + q - p]
    for s in range(r0, r0 + m):
        for j in range(p): A[s, j] = B[s, j]


@njit(cache=True, fastmath=True)
def _ffa(A, B, m, p, seg):
    """All folds of m rows of p samples, in place. seg: scratch for the row splits."""
    # list the splits top-down, then merge bottom-up
    n = 1; seg[0, 0] = 0; seg[0, 1] = m; i = 0
    while i < n:
        r0 = seg[i, 0]; k = seg[i, 1]
        if k > 1:
            h = k // 2
            if h > 1: seg[n, 0] = r0; seg[n, 1] = h; n += 1
            if k - h > 1: seg[n, 0] = r0 + h; seg[n, 1] = k - h; n += 1
        i += 1
    for i in range(n - 1, -1, -1):
        if seg[i, 1] > 1: _merge(A, B, seg[i, 0], seg[i, 1] // 2, seg[i, 1], p)


@njit(cache=True, fastmath=True)
def ffa_search(dw, w, pmin, pmax, minev, keep):
    """Strongest clock for every trial period between pmin and pmax samples. Trial periods differ by one
    sample of drift over the whole series. Returns the best `keep` periods of every base period."""
    n = dw.size
    a0 = dw.astype(np.float32); u0 = w.astype(np.float32); c0 = (w > 0).astype(np.float32)
    nk = (pmax - pmin) * keep
    P = np.zeros(nk); S = np.zeros(nk); J = np.zeros(nk); io = 0
    for p in range(pmin, pmax):
        m = (n + p - 1) // p
        seg = np.zeros((2 * m + 4, 2), np.int64)
        B = np.empty((m, p), np.float32)
        N = np.zeros((m, p), np.float32); D = np.zeros((m, p), np.float32); C = np.zeros((m, p), np.float32)
        for i in range(n):
            r = i // p; j = i - r * p
            N[r, j] = a0[i]; D[r, j] = u0[i]; C[r, j] = c0[i]
        _ffa(N, B, m, p, seg); _ffa(D, B, m, p, seg); _ffa(C, B, m, p, seg)
        bs = np.zeros(keep); bp = np.zeros(keep); bj = np.zeros(keep)
        for s in range(m):
            t = 0.0; k = 0
            for j in range(p):
                if C[s, j] >= minev and N[s, j] > 0:
                    z = N[s, j] * N[s, j] / D[s, j]
                    if z > t: t = z; k = j
            q = int(s * keep / m)                      # best one in each part of the drift range
            if t > bs[q]:
                bs[q] = t; bp[q] = p + s / max(m - 1, 1); bj[q] = k
        for q in range(keep):
            P[io] = bp[q]; S[io] = math.sqrt(bs[q]); J[io] = bj[q]; io += 1
    return P, S, J


# --------------------------------------------------------------------------------------- star's light profile
@njit(cache=True, fastmath=True)
def prf_img(x, y, x0, y0, p, out):
    """Pixel-averaged sum of elliptical Gaussians. p rows: amp, dx, dy, sx, sy, rho. Total light 1."""
    no = 5
    for i in range(x.size):
        s = 0.0
        for k in range(p.shape[0]):
            amp, dx, dy, sx, sy, rho = p[k]
            q = 1.0 - rho * rho
            nrm = amp / (2 * math.pi * sx * sy * math.sqrt(q))
            t = 0.0
            for a in range(no):
                u = (x[i] - x0 - dx + (a - 2) / no) / sx
                for b in range(no):
                    v = (y[i] - y0 - dy + (b - 2) / no) / sy
                    t += math.exp(-0.5 * (u * u + v * v - 2 * rho * u * v) / q)
            s += nrm * t / (no * no)
        out[i] = s


def shape_from(p):
    """9 numbers -> 2 elliptical Gaussians (second one offset) and a wide round one."""
    sx1, sy1 = np.exp(p[0]), np.exp(p[1]); r1 = 0.9 * np.tanh(p[2])
    k = 1.0 + np.exp(p[3]); r2 = 0.9 * np.tanh(p[4]); f2 = 0.6 / (1 + np.exp(-p[5]))
    f3 = 0.25 / (1 + np.exp(-p[8]))
    s2x, s2y = sx1 * k, sy1 * k
    return np.array([[1 - f2 - f3, 0, 0, sx1, sy1, r1], [f2, p[6], p[7], s2x, s2y, r2], [f3, 0, 0, 2.6, 2.6, 0.0]])


P0 = np.array([math.log(0.45), math.log(0.45), 0.0, math.log(0.9), 0.0, 0.0, 0.0, 0.0, -1.5])
PS = np.array([0.35, 0.35, 0.6, 0.6, 0.6, 1.2, 0.35, 0.35, 1.2])   # weak priors keep the shape sane


def star_pixels(Q, stars, tgt):
    """Pixel positions of the Gaia stars in this quarter from the file's own coordinate system."""
    dec0 = math.radians(Q.crval[1])
    xi = np.array([(s["ra"] - Q.crval[0]) * math.cos(dec0) for s in stars]) * 3600.0
    et = np.array([s["dec"] - Q.crval[1] for s in stars]) * 3600.0
    p = (Q.Mi @ np.vstack([xi, et])).T + Q.crpix
    return p


def linear_fluxes(A, B, s, ratio, f0, loose=0.25):
    """Star fluxes and a constant for given profiles; neighbours tied loosely to their Gaia brightness."""
    ns = ratio.size
    n = A.shape[0]
    M = np.zeros((n + ns - 1, ns + 1)); y = np.zeros(n + ns - 1)
    M[:n, :ns] = A / s[:, None]; M[:n, ns] = 1.0 / s; y[:n] = B / s
    for k in range(1, ns):
        sc = 1.0 / (loose * ratio[k] * f0 + 1e-3 * f0)
        M[n + k - 1, k] = sc; M[n + k - 1, 0] = -ratio[k] * sc
    a, *_ = np.linalg.lstsq(M, y, rcond=None)
    return a, M @ a - y


def profiles(Q, pos, sh, dx, dy):
    A = np.zeros((Q.x.size, len(pos)))
    tmp = np.zeros(Q.x.size)
    for k, p in enumerate(pos):
        prf_img(Q.x, Q.y, p[0] + dx, p[1] + dy, sh, tmp)
        A[:, k] = tmp
    return A


def fit_season(Qs, stars, ratio, p_start=None):
    """Joint fit of one light profile to the mean images of the quarters of one season."""
    nq = len(Qs)

    def unpack(p):
        return shape_from(p[:9]), p[9:].reshape(nq, 2)

    def resid(p, full=False):
        sh, dxy = unpack(p)
        out, sol = [], []
        for Q, d in zip(Qs, dxy):
            A = profiles(Q, Q.pos, sh, d[0], d[1])
            a, r = linear_fluxes(A, Q.B, Q.sB, ratio, Q.f0)
            out.append(r); sol.append((A, a))
        out.append((p[:9] - P0) / PS)
        out.append(p[9:] / 1.0)
        return (np.concatenate(out), sol) if full else np.concatenate(out)

    p0 = np.concatenate([P0 if p_start is None else p_start, np.zeros(2 * nq)])
    r = least_squares(resid, p0, method="trf", x_scale=np.concatenate([PS, np.full(2 * nq, 0.1)]), max_nfev=60)
    _, sol = resid(r.x, True)
    sh, dxy = unpack(r.x)
    for Q, d, (A, a) in zip(Qs, dxy, sol):
        Q.shape = sh; Q.dxy = d; Q.flux = a[:-1]; Q.const = a[-1]
        Q.model_t = A[:, 0] * a[0]
        Q.model_n = A[:, 1:] @ a[1:-1] if len(a) > 2 else np.zeros(Q.x.size)
        Q.resid = Q.B - Q.model_t - Q.model_n - Q.const
    return r


def mean_images(qs):
    for Q in qs:
        F = Q.F[Q.good]
        Q.B = np.median(F, axis=0)
        d = np.diff(F, axis=0)
        Q.Vc = (1.4826 * np.median(np.abs(d - np.median(d, axis=0)), axis=0)) ** 2 / 2.0
        Q.Vc = np.maximum(Q.Vc, 1e-3 * Q.Vc.max())
        Q.sB = 0.01 * Q.B.max() * np.sqrt(Q.Vc / Q.Vc.max())
        Q.f0 = max(Q.B[Q.opt].sum() if Q.opt.any() else Q.B.sum(), 1.0)


def fit_images(qs, stars):
    """Light profile, position and fluxes for all quarters; the target's own motion over the years is
    measured from quarters on the same chip and taken out of the neighbours' relative positions."""
    ratio = np.array([10 ** (-0.4 * (s["g"] - stars[0]["g"])) for s in stars])
    for Q in qs:
        Q.pos0 = star_pixels(Q, stars, None)
        Q.pos = Q.pos0.copy()
        Q.year = 2009.0 + (np.median(Q.t) + 2454833 - 2454832.5) / 365.25
    pm = np.zeros(2)
    for it in range(2):
        for sn in sorted(set(Q.season for Q in qs)):
            g = [Q for Q in qs if Q.season == sn]
            fit_season(g, stars, ratio)
        for Q in qs:
            Q.sky = Q.M @ Q.dxy
        if it == 1:
            break
        num = np.zeros(2); den = 0.0; res = []
        for sn in set(Q.season for Q in qs):
            g = [Q for Q in qs if Q.season == sn]
            if len(g) < 2: continue
            y = np.array([Q.year for Q in g]); s = np.array([Q.sky for Q in g])
            y = y - y.mean(); num += (y[:, None] * (s - s.mean(0))).sum(0); den += (y * y).sum()
        if den > 0: pm = num / den
        if np.hypot(*pm) < 0.05:
            break
        for Q in qs:                       # neighbours stay, the target moves
            Q.pos[1:] = Q.pos0[1:] - (Q.Mi @ (pm * (Q.year - 2016.0)))[None, :]
    rel = np.array([[s["e"], s["n"]] for s in stars])
    rel = rel - rel[0]                     # the list counts from the catalogue position, not from the target's Gaia entry
    for Q in qs:
        Q.rel = rel.copy()
        if np.hypot(*pm) >= 0.05:
            Q.rel[1:] -= pm * (Q.year - 2016.0)
        Q.xt, Q.yt = Q.pos[0] + Q.dxy
        Q.tgt = np.clip(Q.B - Q.model_n - Q.const, 0, None)
    return pm, ratio


def in_dip(t, P, t0, half):
    return np.abs((t - t0 + 0.5 * P) % P - 0.5 * P) < half


@njit(cache=True)
def pixel_ses(F, w, T, X, H, step, minin, minside):
    """Depth image (missing light per pixel) for a dip at every step-th cadence, and its variance factor."""
    n, npx = F.shape; J = 2 * H + 1
    nc = (n + step - 1) // step
    A = np.zeros((nc, npx)); v = np.full(nc, np.nan)
    g = np.zeros(J); b0 = np.zeros(J)
    for k in range(nc):
        c = k * step
        if not _ok(w, T, H, c, 0, minin, minside): continue
        v[k] = coefs(w, T, X, H, c, 0, g, b0)
        for j in range(J):
            i = c + j - H
            if 0 <= i < n and g[j] != 0.0:
                for p in range(npx): A[k, p] += g[j] * F[i, p]
    return A, v


def mad(x):
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if x.size else np.nan


MININ, MINSIDE = 0.6, 0.3


SATURATED = 1.4e5      # electrons per second in one pixel: the pixel is full and no longer follows the star


def pick_aperture(Q, w, dur, win, order):
    """Add pixels one by one as long as a dip on the target gains against the measured pixel noise."""
    T, X, H = template(dur, win, order)
    Q.fit = np.ones(Q.x.size, bool)                 # pixels that may be used for the position
    if Q.B.max() > SATURATED:                       # keep all light of the star, spilled charge included
        full = Q.B > SATURATED
        for p in np.flatnonzero(full):
            Q.fit &= ~((Q.x == Q.x[p]) & (np.abs(Q.y - Q.y[p]) <= 1))
        best = None
        for lim in (0.0, 0.001, 0.003, 0.006, 0.012, 0.025):
            ap = Q.B > lim * Q.B.max()
            d, v = ses(Q.F[:, ap].sum(1) / np.median(Q.F[Q.good][:, ap].sum(1)), w, T, X, H, MININ, MINSIDE)
            z = mad(d[:, 0] / np.sqrt(v[:, 0]))
            if best is None or z < best[0]: best = (z, ap)
        Q.ap = best[1]; Q.Vp = Q.Vc.copy()
        Q.share = 1.0; Q.capt = 1.0
        return
    A, v = pixel_ses(Q.F, w, T, X, H, 2, MININ, MINSIDE)
    k = np.isfinite(v)
    A = A[k] / np.sqrt(v[k])[:, None]
    tot = A[:, Q.opt].sum(1) if Q.opt.any() else A.sum(1)
    s = np.abs(tot - np.median(tot)) < 5 * max(mad(tot), 1e-9)
    A = A[s]
    C = np.cov(A.T) if A.shape[0] > 3 * A.shape[1] else np.diag(Q.Vc)
    Q.Vp = np.array([mad(A[:, p]) for p in range(A.shape[1])]) ** 2 if A.shape[0] > 50 else Q.Vc.copy()
    Q.Vp = np.maximum(Q.Vp, 1e-3 * np.median(Q.Vp))
    sg = Q.tgt
    sel = [int(np.argmax(Q.model_t))]
    best = sg[sel].sum() / math.sqrt(C[np.ix_(sel, sel)].sum())
    while True:
        cand = [p for p in range(sg.size) if p not in sel and
                any(abs(Q.x[p] - Q.x[s]) + abs(Q.y[p] - Q.y[s]) <= 1 for s in sel)]
        if not cand: break
        val = []
        for p in cand:
            e = sel + [p]
            val.append(sg[e].sum() / math.sqrt(max(C[np.ix_(e, e)].sum(), 1e-12)))
        i = int(np.argmax(val))
        if val[i] < best * 1.002: break
        best = val[i]; sel.append(cand[i])
    Q.ap = np.zeros(sg.size, bool); Q.ap[sel] = True
    Q.share = float(Q.tgt[Q.ap].sum() / max(Q.B[Q.ap].sum(), 1e-9))
    Q.capt = float(Q.tgt[Q.ap].sum() / max(Q.tgt.sum(), 1e-9))


def light_curve(Q):
    f = Q.F[:, Q.ap].sum(1)
    Q.fmed = np.median(f[Q.good])
    f = f / Q.fmed
    x = f.copy(); i = np.arange(f.size)
    x[~Q.good] = np.interp(i[~Q.good], i[Q.good], f[Q.good])
    r = x - median_filter(x, 13, mode="nearest")
    s = mad(r[Q.good])
    w = Q.good.copy()
    up = (r > 4.5 * s) & Q.good
    w[up] = False
    for k in np.flatnonzero(up):                     # tail of a flare
        for a in (k + 1, k + 2):
            if a < f.size and r[a] > 2.5 * s: w[a] = False
    dn = np.flatnonzero((r < -6 * s) & Q.good)      # single low cadence: too short for any dip in the list
    for k in dn:
        if 0 < k < f.size - 1 and r[k - 1] > -2.5 * s and r[k + 1] > -2.5 * s and Q.good[k - 1] and Q.good[k + 1]:
            w[k] = False
    Q.f = f; Q.w0 = w
    Q.nout = int(Q.good.sum() - w.sum())


class Star:
    """Light curves, masks and depth series of one star."""
    def __init__(self, qs):
        self.qs = qs
        self.grid = Grid(qs)
        self.others = []

    def masks(self, extra=()):
        out = []
        for Q in self.qs:
            w = Q.w0.copy()
            for (P, t0, half) in list(self.others) + list(extra):
                w &= ~in_dip(Q.t, P, t0, half)
            out.append(w.astype(np.uint8))
        return out

    def series(self, dur, win, order, extra=(), noise=None):
        """Depth and weight on the uniform grid of mid-times. noise: noise per quarter to use (else measured)."""
        T, X, H = template(dur, win, order)
        dv, sg = [], []
        for iq, (Q, w) in enumerate(zip(self.qs, self.masks(extra))):
            d, v = ses(Q.f, w, T, X, H, MININ, MINSIDE)
            z = (d[:, 0] / np.sqrt(v[:, 0]))
            z = z[np.isfinite(z)]
            s = mad(z) if z.size > 60 else np.nan
            dv.append((d, v)); sg.append(s)
        sg = np.array(sg)
        if noise is not None:
            sg = np.array(noise)
        else:
            sg = np.where(np.isfinite(sg) & (sg > 0), sg, np.nanmedian(sg))
        D, W = self.grid.spread([(d, v, s) for (d, v), s in zip(dv, sg)])
        return D, W, sg, dv
