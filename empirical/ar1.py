import numpy as np
import pandas as pd

def forecast(panel):
    y = panel.set_index('raw_month').TARGET_Y
    v = y.to_numpy()
    if not np.isfinite(v).all():
        raise ValueError('Expected a finite response series')
    rows = []
    for orig in pd.date_range('1990-01-01', '2023-12-01', freq='MS'):
        origin = orig.strftime('%Y-%m-%d')
        s = y.index.get_loc(origin)
        for h in (1, 2, 3):
            x, actual_train = (v[:s - h], v[h:s])
            a, b = np.linalg.lstsq(np.column_stack((np.ones(len(x)), x)), actual_train, rcond=None)[0]
            i = s + h - 1
            rows.append(('AR(1)', origin, h, y.index[i], v[i], a + b * v[s - 1]))
    return pd.DataFrame(rows, columns=['method', 'rolling_origin', 'h', 'target', 'actual', 'prediction'])
