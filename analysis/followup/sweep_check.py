"""Direct vector checking for all sweep partitions with at most 20 sign units."""

import json

import numpy as np
import pandas as pd
from recount import SRC

rows = pd.read_csv(SRC / "gap_sensitivity.csv")
summary = []
for grid, folder in (("original", SRC), ("refined", SRC / "refined")):
    s = json.loads((folder / "sign_summary.json").read_text())
    lim = s["peak"] - s["tolerance"]
    r = pd.read_csv(folder / "sign_blocks.csv")
    z = pd.read_csv(folder / "crossing_templates.csv.gz")
    v = z[[f"b{i}" for i in range(36)]].values
    for row in rows[(rows.grid == grid) & (rows.blocks <= 20)].itertuples():
        cut = (row.min_gap_days + row.max_gap_days) / 2
        breaks = (r.sector != r.sector.shift()) | ((r.start - r.end.shift()) > cut)
        ix = breaks.cumsum().values - 1
        assert int(ix.max()) + 1 == row.blocks
        n = row.blocks
        a = np.stack([v[:, ix == j].sum(axis=1) for j in range(n)], axis=1)
        # Directly test all 2^n choices against every screened box.
        good = raw = 0
        for k in range(0, 2**n, 4096):
            ids = np.arange(k, min(2**n, k + 4096))
            M = (1 - 2 * ((ids[:, None] >> np.arange(n)) & 1)).astype("float64")
            q = (M @ a.T) >= lim
            good += np.any(q, axis=1).sum()
            raw += q.sum()
        assert good == row.passing and raw == row.with_multiplicity
        summary.append(
            dict(grid=grid, n=n, tested=2**n, boxes=len(a), passing=good, multiplicity=raw)
        )
    print(grid, "ok", flush=True)
pd.DataFrame(summary).to_csv(SRC / "gap_direct_check.csv", index=False)
