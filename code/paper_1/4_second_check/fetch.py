"""Download the long-cadence target pixel files of one star and keep a compact copy of the pixels.

The FITS files are parsed in memory; only a small .npz per star is written (pixels in float32),
so the raw files never stay on disk. The compact copy is deleted after the last measurement.
Usage: python fetch.py KIC [KIC ...]
"""
import sys, os, re, io, gzip, time, urllib.request, warnings
import numpy as np
from astropy.io import fits

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "cache")
S3 = "https://stpubdata.s3.amazonaws.com/"


def get(url, tries=5):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read()
        except Exception as e:
            if i == tries - 1:
                raise
            time.sleep(2 * (i + 1))


def list_keys(kic):
    k9 = f"{int(kic):09d}"
    prefix = f"kepler/public/target_pixel_files/{k9[:4]}/{k9}/"
    x = get(S3 + "?list-type=2&prefix=" + prefix).decode()
    return sorted(k for k in re.findall(r"<Key>([^<]+)</Key>", x) if "lpd-targ" in k)


def read_tpf(blob):
    with fits.open(io.BytesIO(gzip.decompress(blob)), memmap=False) as h:
        h0, h1, d = h[0].header, h[1].header, h[1].data
        aper = np.array(h[2].data).astype(np.int32)
        q = int(h0.get("QUARTER", -1))
        good = (aper & 1) > 0
        yy, xx = np.nonzero(good)
        flux = np.array(d["FLUX"][:, yy, xx]).astype(np.float32)
        bkg = np.array(d["FLUX_BKG"][:, yy, xx]).astype(np.float32)
        opt = (aper[yy, xx] & 2) > 0
        col = [i + 1 for i, n in enumerate(d.columns.names) if n == "FLUX"][0]
        w = {k: float(h1[k.format(c=col)]) for k in
             ("1CRPX{c}", "2CRPX{c}", "1CRVL{c}", "2CRVL{c}", "1CDLT{c}", "2CDLT{c}",
              "11PC{c}", "12PC{c}", "21PC{c}", "22PC{c}")}
        return dict(
            quarter=q, channel=int(h0.get("CHANNEL", -1)), module=int(h0.get("MODULE", -1)),
            output=int(h0.get("OUTPUT", -1)),
            time=np.array(d["TIME"]).astype(np.float64), cad=np.array(d["CADENCENO"]).astype(np.int32),
            qual=np.array(d["QUALITY"]).astype(np.int64), flux=flux,
            bkg=np.nanmean(bkg[:, opt] if opt.any() else bkg, axis=1).astype(np.float32),
            pc1=np.array(d["POS_CORR1"]).astype(np.float32), pc2=np.array(d["POS_CORR2"]).astype(np.float32),
            x=xx.astype(np.int16), y=yy.astype(np.int16), opt=opt,
            shape=np.array(aper.shape), wcs=np.array(list(w.values())),
            readnoise=float(h1.get("READNOIS", np.nan)), gain=float(h1.get("GAIN", np.nan)))


def fetch(kic):
    os.makedirs(CACHE, exist_ok=True)
    out = os.path.join(CACHE, f"{int(kic)}.npz")
    if os.path.exists(out):
        return out, 0, 0.0
    t0, nbytes, pack, qs = time.time(), 0, {}, []
    for key in list_keys(kic):
        blob = get(S3 + key)
        nbytes += len(blob)
        r = read_tpf(blob)
        q = r["quarter"]
        if q in qs:
            raise RuntimeError(f"quarter {q} twice")
        qs.append(q)
        for k, v in r.items():
            pack[f"q{q}_{k}"] = v
    pack["quarters"] = np.array(sorted(qs))
    tmp = out + ".tmp.npz"
    np.savez(tmp, **pack)
    os.replace(tmp, out)
    return out, nbytes, time.time() - t0


if __name__ == "__main__":
    for k in sys.argv[1:]:
        try:
            o, n, t = fetch(k)
            print(f"{k} {n/1e6:.1f} MB in {t:.1f} s -> {os.path.getsize(o)/1e6:.1f} MB", flush=True)
        except Exception as e:
            print(f"{k} FAILED {e!r}", flush=True)
