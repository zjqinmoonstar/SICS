import numpy as np
import pandas as pd
DROP = ['NONBORRES', 'ACOGNO', 'ANDENOx', 'TWEXAFEGSMTHx', 'UMCSENTx']

def prepare(source):
    raw = pd.read_csv(source)
    codes = raw.iloc[0, 1:].astype(float).astype(int).drop(DROP)
    data = raw.iloc[1:].copy()
    dates = pd.to_datetime(data.iloc[:, 0], format='%m/%d/%Y', errors='coerce')
    data = data.loc[dates.notna(), codes.index].copy()
    data.index = pd.DatetimeIndex(dates.dropna(), name='raw_month')
    transformed = {}
    for col, code in codes.items():
        v = pd.to_numeric(data[col], errors='coerce')
        if code in (4, 5, 6):
            v = np.log(v.where(v > 0))
        if code in (3, 6):
            v = v.diff()
        transformed[col] = v
    frame = pd.DataFrame(transformed).loc['1962-07-01':'2024-12-01'].copy()
    if len(frame) != 750 or not frame.index.equals(pd.date_range('1962-07-01', periods=750, freq='MS')):
        raise ValueError('Unexpected calendar')
    gaps = {(frame.index[i].strftime('%Y-%m-%d'), frame.columns[j]) for i, j in zip(*np.where(frame.isna()))}
    if gaps != {('2020-04-01', 'CP3Mx'), ('2020-04-01', 'COMPAPFFx')}:
        raise ValueError(f'Unexpected gaps: {gaps}')
    frame = frame.apply(lambda col: col.map(lambda value: float(f'{value:.10g}') if pd.notna(value) else value))
    for name in ('CP3Mx', 'COMPAPFFx'):
        frame[name] = frame[name].interpolate(method='linear')
    frame.insert(0, 'month_id', frame.index.year * 12 + frame.index.month - 1)
    frame['TARGET_Y'] = frame.CPIAUCSL
    return frame

def tables(source):
    raw = pd.read_csv(source)
    codes = raw.iloc[0, 1:].astype(float).astype(int)
    print(pd.DataFrame({'tcode': codes, 'tcode_mod': codes.map({1: 1, 2: 1, 3: 2, 4: 4, 5: 4, 6: 5, 7: None})}).to_string())
    print('Included', *codes.drop(DROP).index)
    print('Excluded', *DROP)
