from __future__ import annotations
from dataclasses import dataclass
import numpy as np
import pandas as pd

def month_id(date):
    d = pd.Period(date, freq='M')
    return int(d.year * 12 + d.month - 1)

def date_label(month):
    return f'{month // 12:04d}-{month % 12 + 1:02d}-01'

@dataclass(frozen=True)
class ModelSpec:
    name: str
    kind: str
    features: tuple[str, ...] | None = None
    window_months: int | None = None
    min_train: int = 40

@dataclass
class CalendarData:
    frame: pd.DataFrame
    features: tuple[str, ...]

    @classmethod
    def from_frame(cls, frame):
        d = frame.copy()
        ix = np.array([month_id(x) for x in d.raw_month], dtype=int)
        assert len(set(ix)) == len(ix) and np.array_equal(ix, d.month_id.to_numpy())
        names = tuple((x for x in d if x not in {'raw_month', 'month_id', 'TARGET_Y'}))
        d = d.set_axis(ix).sort_index().loc[:, ['TARGET_Y', *names]].astype(float)
        assert not np.isinf(d.to_numpy()).any()
        return cls(d.reindex(np.arange(ix.min(), ix.max() + 1)), names)

def make_case(data, target, h, spec):
    names = spec.features or data.features
    test = month_id(target) - h
    ix = data.frame.index.to_numpy()
    xx = data.frame.loc[:, list(names)].to_numpy()
    yy = data.frame.TARGET_Y.reindex(ix + h).to_numpy()
    keep = (ix + h <= test) & np.isfinite(xx).all(1) & np.isfinite(yy)
    if spec.window_months is not None:
        keep &= ix + h > test - spec.window_months
    xp = data.frame.loc[test, list(names)].to_numpy()
    if not np.isfinite(xp).all() or keep.sum() < spec.min_train:
        raise ValueError(spec.name)
    info = dict(estimation_cutoff=date_label(test), train_feature_dates=[date_label(v) for v in ix[keep]])
    return (xx[keep], yy[keep], xp, info)
