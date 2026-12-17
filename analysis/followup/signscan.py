"""Run in the prepared clone with a compiled analysis/fold.so and signscan.so in the cwd."""

import ctypes as ct
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path("analysis").resolve()))
import seek

OUT = Path(__file__).resolve().parents[2] / "checks/followup"
MODE = os.environ.get("OPT_GRID", "original")
if MODE not in ("original", "refined"):
    raise ValueError(MODE)
if MODE == "refined":
    OUT = OUT / "refined"
    OUT.mkdir(exist_ok=True)


def bins():
    arr = seek.binning(seek.get(32497972, dt=0.603739 * 1.55, edge=0.185), minutes=10)
    t, y, s, w = arr
    sf = seek.factor(0.603739)
    fq = seek.pgrid(t, sf, 0.42, 30, 2.85)
    if MODE == "refined":
        from refine876 import frequencies

        fq = frequencies(fq)
    q = np.minimum(0.14, np.minimum(sf * fq ** (2.0 / 3.0), fq * 0.23))
    nb = np.ceil(6 / q).astype(np.int32)
    width = np.rint(
        np.minimum(q[:, None] * np.array([0.46, 0.68, 0.90, 1.17, 1.5]), 0.165) * nb[:, None]
    ).astype(np.int32)
    g = lambda cutoff: np.cumsum(np.r_[False, (s[1:] != s[:-1]) | (np.diff(t) > cutoff)]).astype(
        np.int32
    )
    return arr, (fq, nb, width), [g(k) for k in (0.40, 1.0, 1e6)]


def scan(nt=3):
    (t, y, s, w), (f, nb, width), gg = bins()
    g = gg[0]
    assert g.max() == 35 and len(f) == (4692541 if MODE == "refined" else 469255)
    assert all(v.flags.c_contiguous for v in (t, w, y, g, f, nb, width))
    group = pd.DataFrame(
        {"btjd": t, "sector": s, "run": g, "long": gg[1], "whole": gg[2], "weight": w}
    )
    tab = group.groupby("run").agg(
        start=("btjd", "min"),
        end=("btjd", "max"),
        n=("btjd", "size"),
        weight=("weight", "sum"),
        sector=("sector", "first"),
        long=("long", "first"),
        whole=("whole", "first"),
    )
    tab.to_csv(OUT / "sign_blocks.csv")
    print("blocks", [(int(a.max()) + 1) for a in gg], flush=True)
    lib = ct.CDLL(str(Path("signscan.so").resolve()))
    V = ct.c_void_p
    I = ct.c_int
    lib.scan.argtypes = [I, V, V, V, V, I, V, V, V, I, ct.c_double, ct.c_char_p, V, V, V, V]
    lib.scan.restype = I
    data = [np.empty(len(f), dtype=d) for d in ["float64"] * 3 + ["int64"]]
    with TemporaryDirectory() as tmp:

        def part(pair):
            a, b = pair
            fn = Path(tmp) / f"{a}.csv"
            ret = lib.scan(
                len(t),
                *(v.ctypes.data for v in (t, w, y, g)),
                b - a,
                *(v[a:].ctypes.data for v in (f, nb, width)),
                a,
                7.44,
                str(fn).encode(),
                *(v[a:].ctypes.data for v in data),
            )
            if ret:
                raise RuntimeError(ret)
            print(a, b, fn.stat().st_size, flush=True)
            return fn

        cuts = np.linspace(0, len(f), nt * 5 + 1, dtype=int)
        with ThreadPoolExecutor(nt) as pool:
            chunks = list(pool.map(part, zip(cuts[:-1], cuts[1:])))
        import gzip
        import shutil

        # Keep repeated scans byte-identical when the retained rows are the same.
        with gzip.GzipFile(
            OUT / "crossing_templates.csv.gz", "wb", compresslevel=4, mtime=0
        ) as o:
            o.write(
                (
                    "index,phase_bin,width,nbin,actual,upper,"
                    + ",".join("b%d" % j for j in range(36))
                    + "\n"
                ).encode()
            )
            for fn in chunks:
                with open(fn, "rb") as u:
                    shutil.copyfileobj(u, o)
    actual, neg, upper, tests = data
    assert actual.max() > 7.44
    np.savez_compressed(
        OUT / "sign_grid.npz", freq=f, actual=actual, inverted=neg, bound=upper, ntests=tests
    )
    print(
        "MAX",
        actual.argmax(),
        1 / f[actual.argmax()],
        actual.max(),
        neg.max(),
        upper.max(),
        tests.sum(),
        flush=True,
    )


if __name__ == "__main__":
    scan()
