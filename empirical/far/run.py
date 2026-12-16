"""Refit the Table 4 FAR benchmark with W_t = y_(t-1) and no intercept."""
import argparse
import os
from pathlib import Path
import sys

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import pandas as pd
from scipy.linalg import lstsq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from forecastkit import core as c


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("calendar", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--origins", nargs="+", help="restrict to specific origin dates for a smoke test")
    args = p.parse_args()
    data = c.CalendarData.from_csv(args.calendar, information_note="frozen retrospective panel")
    spec = c.ModelSpec("FAR", "pca", information_mode="strict_h_step")
    rows = []
    origins = pd.date_range("1990-01-01", "2023-12-01", freq="MS").strftime("%Y-%m-%d")
    if args.origins:
        assert len(set(args.origins)) == len(args.origins) and set(args.origins) <= set(origins)
        origins = args.origins
    for origin in origins:
        cut = c.month_id(origin) - 1
        panel = data.frame.loc[data.frame.index <= cut, list(data.features)].dropna().to_numpy()
        mu, sd = panel.mean(0), panel.std(0)
        active = sd > np.finfo(float).eps * np.maximum(1, np.abs(mu))
        z = (panel[:, active] - mu[active]) / sd[active]
        n, N = z.shape
        _, sv, vt = np.linalg.svd(z, full_matrices=False)
        v = np.r_[np.cumsum((sv * sv)[::-1])[::-1], 0] / (n * N)
        ic = np.log(v[:9]) + np.arange(9) * (n + N) / (n * N) * np.log(min(n, N))
        k = int(np.argmin(ic))
        for h in (1, 2, 3):
            target = c.date_label(cut + h)
            x, y, xp, meta = c.make_case(data, target, h, spec)
            dates = np.array([c.month_id(d) for d in meta["train_feature_dates"]])
            f = (x[:, active] - mu[active]) / sd[active] @ vt[:k].T
            fp = (xp[active] - mu[active]) / sd[active] @ vt[:k].T
            w = data.frame.TARGET_Y.reindex(dates - 1).to_numpy()
            keep = np.isfinite(w)
            a, yy = np.c_[f[keep], w[keep]], y[keep]
            ap = np.r_[fp, data.frame.at[cut - 1, "TARGET_Y"]]
            coef, _, rank, _ = np.linalg.lstsq(a, yy, rcond=None)
            coef2, _, rank2, _ = lstsq(a, yy, lapack_driver="gelsy")
            assert rank == rank2 == k + 1
            prediction = float(ap @ coef)
            assert abs(prediction - float(ap @ coef2)) < 1e-10
            assert np.max(dates[keep] + h) <= cut
            rows.append(dict(method="FAR", rolling_origin=origin, h=h, target=target,
                             actual=float(data.frame.at[cut + h, "TARGET_Y"]), prediction=prediction))
    result = pd.DataFrame(rows).sort_values(["h", "rolling_origin"])
    assert len(result) == 3 * len(origins) and not result.duplicated(["h", "rolling_origin"]).any()
    assert np.isfinite(result[["actual", "prediction"]]).all().all()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.output, index=False)


if __name__ == "__main__":
    main()