"""Add comparison stars from the same picture to each stamp: up to 160 stars closest in brightness, more than 60 pixels away. They show what the telescope made of a single star in that picture (in some pictures it moved during the exposure and every star is drawn out or double)."""
import sys, glob, pickle, numpy as np
from scipy import ndimage as ndi
sys.path.insert(0, '/home/claude/marion/roman/code'); import rframe, fastget
G = fastget.Get(); B = rframe.Buf()
for fn in sorted(glob.glob(sys.argv[1] + '*.pkl')):
    d = pickle.load(open(fn, 'rb'))
    if d['refs']: continue
    x = rframe.fetch(G, rframe.BASE + f"1087/L2/{d['frame']}_cal.asdf"); rframe.decode(x, B); im = B.s.copy() if 'dumo' in x else B.d.copy(); dq = B.q.copy(); H = 55; px, py = d['xy']
    def cut(cx, cy, h=H):
        i, j = int(round(cy)), int(round(cx)); return im[i - h:i + h + 1, j - h:j + h + 1].copy(), dq[i - h:i + h + 1, j - h:j + h + 1].copy()
    z = np.where(np.isfinite(im), im, 0); med = np.median(z[::7, ::7]); sm = ndi.uniform_filter(z, 3); pk = (sm == ndi.maximum_filter(sm, 25)) & (sm > med + 40 * 1.4826 * np.median(np.abs(z[::7, ::7] - med))); yy, xx = np.nonzero(pk); ok = (xx > 60) & (xx < 4028) & (yy > 60) & (yy < 4028); xx, yy = xx[ok], yy[ok]
    # brightness in a ring of 6 to 12 pixels, which is not overexposed
    Y, X = np.mgrid[-14:15, -14:15]; ring = (np.hypot(X, Y) > 6) & (np.hypot(X, Y) < 12); br = np.array([np.median(z[j - 14:j + 15, i - 14:i + 15][ring]) - med for i, j in zip(xx, yy)]); i0, j0 = int(round(px)), int(round(py)); me = np.median(z[j0 - 14:j0 + 15, i0 - 14:i0 + 15][ring]) - med
    k = np.argsort(np.abs(np.log(np.clip(br, 1e-3, None) / max(me, 1e-3))))[:160]; d['refs'] = [(int(xx[i]), int(yy[i]), float(br[i])) + cut(xx[i], yy[i]) for i in k if np.hypot(xx[i] - px, yy[i] - py) > 60]; d['ring'] = float(me); pickle.dump(d, open(fn, 'wb')); print(fn.split('/')[-1], len(d['refs']), round(me, 2), [round(float(br[i]), 2) for i in k[:6]], flush=True)
print('DONE')
