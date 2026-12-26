"""Faint neighbors of a star in the pictures that the Roman Space Telescope took of the Kepler field (program 1087, filter F146, October and November 2026).
Steps: find the pictures that show the star, cut it out, turn the cut by 180 degrees about the star and subtract it, and look for what is left.
Pictures: https://stpubdata.s3.amazonaws.com/roman/public/1087/L2/"""
import sys, io, os, re, pickle, warnings, numpy as np, pandas as pd, requests
warnings.filterwarnings('ignore')
from scipy import ndimage as ndi, optimize as opt
sys.path.insert(0, '/home/claude/marion/roman/code')
PIX = .109; KER = np.array([[.3, .7, .3], [.7, 1, .7], [.3, .7, .3]]); KER = KER / KER.sum(); W = requests.Session()

def inside(ra, dec, f):
    """rows of the table of pictures (corners r1..r4, d1..d4) that hold the place"""
    x = np.stack([(f[f'r{i}'].values - ra) * np.cos(np.radians(dec)) for i in (1, 2, 3, 4)], 1); y = np.stack([f[f'd{i}'].values - dec for i in (1, 2, 3, 4)], 1)
    s = np.stack([x[:, i] * y[:, (i + 1) % 4] - x[:, (i + 1) % 4] * y[:, i] for i in range(4)], 1); return (s > 0).all(1) | (s < 0).all(1)

def cut_all(S, F, out):
    """S: star, ra, dec (2017.5: ra_dr4, dec_dr4), pmra, pmdec. Saves one stamp of 111 x 111 pixels for each star and picture"""
    import asdf, rframe, fastget
    os.makedirs(out, exist_ok=True); G = fastget.Get(); B = rframe.Buf(); done = []
    for s in S.itertuples():
        for f in F[inside(s.ra, s.dec, F)].itertuples():
            fn = f'{out}{s.star}__{f.frame}.pkl'
            if os.path.exists(fn): done.append(fn); continue
            x = rframe.fetch(G, rframe.BASE + f'1087/L2/{f.frame}_cal.asdf'); rframe.decode(x, B)
            w = asdf.open(io.BytesIO(W.get(rframe.BASE + f'1087/L2/{f.frame}_wcs.asdf', timeout=60).content))['roman']['wcs_l2']
            dy = pd.Timestamp(f.start).dayofyear / 365.25 + 2026 - 2017.5; ra_ = s.ra_dr4 + s.pmra / 3.6e6 / np.cos(np.radians(s.dec_dr4)) * dy; de_ = s.dec_dr4 + s.pmdec / 3.6e6 * dy
            px, py = [float(v) for v in w.invert(ra_, de_)]
            if not (0 < px < 4088 and 0 < py < 4088): continue
            im = B.s.copy() if 'dumo' in x else B.d.copy(); dq = B.q.copy(); H = 55; i, j = int(round(py)), int(round(px))
            o = np.full((2 * H + 1, 2 * H + 1), np.nan, 'f4'); q = np.ones((2 * H + 1, 2 * H + 1), 'u4'); a0, a1, b0, b1 = max(0, i - H), min(4088, i + H + 1), max(0, j - H), min(4088, j + H + 1)
            o[a0 - i + H:a1 - i + H, b0 - j + H:b1 - j + H] = im[a0:a1, b0:b1]; q[a0 - i + H:a1 - i + H, b0 - j + H:b1 - j + H] = dq[a0:a1, b0:b1]; z = np.where(np.isfinite(im), im, 0)
            e = [w.invert(ra_ + a / 3600 / np.cos(np.radians(de_)), de_ + d / 3600) for a, d in ((0, 0), (5, 0), (0, 5))]
            M = np.array([[float(e[1][0] - e[0][0]) / 5, float(e[2][0] - e[0][0]) / 5], [float(e[1][1] - e[0][1]) / 5, float(e[2][1] - e[0][1]) / 5]])
            pickle.dump(dict(star=s.star, frame=f.frame, im=o, dq=q, org=(j - H, i - H), xy=(px, py), M=M, refs=[], sky=float(np.median(z[::7, ::7])), peak=float(np.nanmax(o[H - 4:H + 5, H - 4:H + 5]))), open(fn, 'wb')); done.append(fn)
    return done

def center(im, x0, y0):
    """the point about which the picture, turned by 180 degrees, fits itself best (wings only)"""
    yy, xx = np.mgrid[:im.shape[0], :im.shape[1]]; lg = np.log10(np.clip(im, .05, None))
    def f(p):
        r = np.hypot(xx - p[0], yy - p[1]); m = (r > 4) & (r < 28); b = ndi.map_coordinates(np.nan_to_num(lg, nan=-9), [2 * p[1] - yy[m], 2 * p[0] - xx[m]], order=1, cval=-9); a = lg[m]; g = np.isfinite(a) & (b > -2); return np.mean(np.minimum(np.abs(a[g] - b[g]), .4))
    best = min((f((x0 + dx, y0 + dy)), dx, dy) for dx in np.arange(-3, 3.1, .5) for dy in np.arange(-3, 3.1, .5)); c = (x0 + best[1], y0 + best[2])
    return opt.minimize(f, c, method='Nelder-Mead', options=dict(xatol=.01, fatol=1e-5, initial_simplex=[(c[0] + a, c[1] + b) for a, b in ((0, 0), (.4, 0), (0, .4))])).x

def zero_point(frame):
    """AB magnitude of one count per second, from the header of the picture"""
    t = W.get(f'https://stpubdata.s3.amazonaws.com/roman/public/1087/L2/{frame}_cal.asdf', headers={'Range': 'bytes=0-90000'}, timeout=60).text; g = lambda k: float(re.search(k + r': ([\d.eE+-]+)', t[t.find('photometry:'):]).group(1))
    return 8.90 - 2.5 * np.log10(g('conversion_megajanskys') * 1e6 * g('pixel_area'))

def f146_ab(j, h):
    """brightness of the star itself in F146 (AB) from 2MASS J and H, because the picture of the star is overexposed"""
    return -2.5 * np.log10(.5 * (10 ** (-.4 * (j + .91)) + 10 ** (-.4 * (h + 1.39))))

def peaks(d, zp):
    """what stands above 7 sigma after the turned picture is subtracted: place against the star in arcseconds, brightness, strength; and the subtracted picture"""
    im = d['im'].astype(float) - d['sky']; im[~np.isfinite(im) | (d['dq'] & 1 > 0)] = np.nan; cx, cy = center(im, d['xy'][0] - d['org'][0], d['xy'][1] - d['org'][1]); yy, xx = np.mgrid[:im.shape[0], :im.shape[1]]; r = np.hypot(xx - cx, yy - cy)
    rot = ndi.map_coordinates(np.where(np.isfinite(im), im, 0), [2 * cy - yy, 2 * cx - xx], order=1, cval=np.nan); rot[ndi.map_coordinates((~np.isfinite(im)).astype(float), [2 * cy - yy, 2 * cx - xx], order=1, cval=1) > .3] = np.nan; sub = im - rot; sg = np.full(im.shape, np.nan)
    for k in range(1, 60):
        m = (r >= k - 1.5) & (r < k + 1.5) & np.isfinite(sub); mm = (r >= k - .5) & (r < k + .5)
        if m.sum() > 12: sg[mm] = 1.4826 * np.nanmedian(np.abs(sub[m] - np.nanmedian(sub[m]))) + 1e-6
    sn = ndi.convolve(np.where(np.isfinite(sub), sub, 0), KER, mode='constant') / (sg * np.sqrt((KER ** 2).sum())); pk = (sn == ndi.maximum_filter(sn, 5)) & (sn > 7) & (r > 2.2) & (r < 75); Mi = np.linalg.inv(d['M']); out = []
    for j, i in zip(*np.nonzero(pk)):
        if not (4 <= j < im.shape[0] - 4 and 4 <= i < im.shape[1] - 4): continue
        y_, x_ = np.mgrid[-3:4, -3:4]; c = np.nan_to_num(sub[j - 3:j + 4, i - 3:i + 4]); hot = c[3, 3] / max(np.sort(np.abs(c[2:5, 2:5]).ravel())[-2], 1e-9); w = np.clip(c, 0, None) * (np.hypot(x_, y_) < 2.6); fx = i + (w * x_).sum() / max(w.sum(), 1e-9); fy = j + (w * y_).sum() / max(w.sum(), 1e-9)
        ap = (np.hypot(xx - fx, yy - fy) <= 3.) & np.isfinite(sub); an = (np.hypot(xx - fx, yy - fy) > 4.5) & (np.hypot(xx - fx, yy - fy) < 7.5) & np.isfinite(sub); fl = (sub[ap] - np.nanmedian(sub[an])).sum() if an.sum() > 10 else np.nan; e = Mi @ np.array([fx - cx, fy - cy])
        out.append(dict(star=d['star'], frame=d['frame'], sep=np.hypot(*e), east=e[0], north=e[1], sn=sn[j, i], F146=zp - 2.5 * np.log10(fl / .85) if fl > 0 else np.nan, hot=hot))
    reach = {}
    for x in (.5, 1, 1.5, 2, 3, 4):
        m = (r * PIX > x - .16) & (r * PIX < x + .16) & np.isfinite(sub); s = 1.4826 * np.median(np.abs(sub[m] - np.median(sub[m]))) if m.sum() > 30 else np.nan; reach[x] = zp - 2.5 * np.log10(7 * s * np.sqrt((KER ** 2).sum()) / (.9 * .085))
    return pd.DataFrame(out), reach, dict(sub=sub, sn=sn, c=(cx, cy))

def join(P, smax=4.7, snmin=7):
    """one line for each neighbor: peaks of all pictures of a star within 0.4 arcseconds of each other. The spikes and spots that a turned picture leaves are sharp (hot) or show in one picture only"""
    out = []
    for s, p in P.groupby('star'):
        q = p[(p.sep > .75) & (p.sep < smax) & (p.sn > snmin) & (p.hot < 2.2)].sort_values('sn', ascending=False); used = set()
        for i, a in q.iterrows():
            if i in used: continue
            m = q[(np.hypot(q.east - a.east, q.north - a.north) < .4) & ~q.index.isin(used)]; used |= set(m.index); out.append(dict(star=s, k=len(m), sep=np.hypot(m.east.mean(), m.north.mean()), east=m.east.mean(), north=m.north.mean(), F146=m.F146.median(), spread=m.F146.max() - m.F146.min(), sn=m.sn.max()))
    return pd.DataFrame(out)

def compare(d, nref=40, H=26):
    """The same search with other stars of the same picture in place of the turned picture. It works where the telescope moved during the exposure, because then every star of the picture is drawn out alike.
    Each comparison star is shifted and scaled until its outer light (3 to 14 pixels) fits the star; the median of all is subtracted. The same is done with each comparison star in turn, which shows how large the leftovers of a single star are."""
    c0 = 55; yy, xx = np.mgrid[-H:H + 1, -H:H + 1].astype(float); r = np.hypot(xx, yy); fit = (r > 3) & (r < 14)
    def prep(im, dq): z = im[c0 - H - 3:c0 + H + 4, c0 - H - 3:c0 + H + 4].astype(float) - d['sky']; b = ~np.isfinite(z) | (dq[c0 - H - 3:c0 + H + 4, c0 - H - 3:c0 + H + 4] & 1 > 0); return np.where(b, 0, z), b
    def moved(z, b, dx, dy): y, x = yy + H + 3 + dy, xx + H + 3 + dx; o = ndi.map_coordinates(z, [y, x], order=1); o[ndi.map_coordinates(b.astype(float), [y, x], order=1) > .02] = np.nan; return o
    def match(T, z, b):
        w = 1 / np.sqrt(np.clip(T, 1, None) * 1. + (.04 * T) ** 2 + 4)
        def f(p, full=False):
            m = moved(z, b, p[0], p[1]); g = fit & np.isfinite(T) & np.isfinite(m); s = (T[g] * m[g] * w[g] ** 2).sum() / (m[g] ** 2 * w[g] ** 2).sum(); q = np.clip((T[g] - s * m[g]) * w[g], -4, 4); return (s * m, s) if full else (q ** 2).mean()
        g0 = min(((f((a, e)), a, e) for a in np.arange(-2, 2.1, .5) for e in np.arange(-2, 2.1, .5))); o = opt.minimize(f, g0[1:], method='Nelder-Mead', options=dict(xatol=.02, fatol=1e-4, initial_simplex=[(g0[1] + a, g0[2] + e) for a, e in ((0, 0), (.3, 0), (0, .3))])); return f(o.x, True)[0], o.fun
    refs = [prep(a[3], a[4]) for a in d['refs'][:nref * 2] if a[3].shape == (111, 111)]; z, b = prep(d['im'], d['dq'])
    def residual(z, b, skip=-1):
        T = moved(z, b, 0, 0); L = sorted(((q, m) for i, (m, q) in enumerate(match(T, *R) for i_, R in enumerate(refs) if i_ != skip)), key=lambda t: t[0])[:nref]; S = np.array([m for _, m in L]); n = np.isfinite(S).sum(0); med = np.where(n >= 5, np.nanmedian(S, 0), np.nan); return T - med, T, med, float(np.median([q for q, _ in L]))
    res, T, med, q = residual(z, b); others = [residual(*refs[i], skip=i)[:2] for i in range(min(14, len(refs)))]
    ringflux = lambda t: np.nanmedian(t[(r > 6) & (r < 12)]); k0 = ringflux(T); sd = 1.4826 * np.nanmedian(np.abs(np.array([a / ringflux(t) * k0 for a, t in others])), 0); sd = np.sqrt(ndi.generic_filter(np.nan_to_num(sd, nan=0), np.mean, 3) ** 2 + np.clip(T, 1, None) * .3 + .3)
    return dict(res=res, T=T, med=med, sd=sd, fit=q, nref=len(refs))

def peaks_c(d, zp, C, H=26, smin=6):
    """compact leftovers of compare(): place against the star, brightness, and strength against the leftovers of the comparison stars"""
    cx, cy = center(np.where(np.isfinite(d['im'].astype(float)), d['im'] - d['sky'], np.nan), d['xy'][0] - d['org'][0], d['xy'][1] - d['org'][1]); s = np.where(np.isfinite(C['res']), C['res'], 0); sn = ndi.convolve(s, KER, mode='constant') / np.sqrt(ndi.convolve(C['sd'] ** 2, KER ** 2, mode='constant')); Mi = np.linalg.inv(d['M']); out = []
    yy, xx = np.mgrid[-H:H + 1, -H:H + 1].astype(float)
    for j, i in zip(*np.nonzero((sn == ndi.maximum_filter(sn, 5)) & (sn > smin))):
        if not (3 <= j < 2 * H - 2 and 3 <= i < 2 * H - 2): continue
        y_, x_ = np.mgrid[-2:3, -2:3]; c = s[j - 2:j + 3, i - 2:i + 3]; w = np.clip(c, 0, None); fx, fy = i - H + (w * x_).sum() / w.sum(), j - H + (w * y_).sum() / w.sum(); e = Mi @ np.array([fx + 55 - cx, fy + 55 - cy]); fl = s[np.hypot(xx - fx, yy - fy) <= 2.6].sum()
        out.append(dict(star=d['star'], frame=d['frame'], sep=float(np.hypot(*e)), east=float(e[0]), north=float(e[1]), sn=float(sn[j, i]), F146=zp - 2.5 * np.log10(fl / .8) if fl > 0 else np.nan))
    return pd.DataFrame(out), sn
