"""Compare rebuilt historical panel with the compact calendar fingerprint."""
from pathlib import Path
import hashlib, io, json, sys
import pandas as pd
from prepare_panel import prepare

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    want=json.loads((Path(__file__).parent/'replay/calendar_fingerprint.json').read_text(encoding='utf8'))
    pandas_frame=pd.read_csv(io.StringIO(prepare(Path(sys.argv[1])).to_csv()))
    numeric=pandas_frame.drop(columns='raw_month').to_numpy(dtype='<f8')
    sha=lambda b:hashlib.sha256(b).hexdigest()
    assert list(numeric.shape)==want['numeric_values_shape']
    assert sha(('\n'.join(pandas_frame.columns)+'\n').encode())==want['columns_sha256']
    assert sha(('\n'.join(pandas_frame.raw_month)+'\n').encode())==want['raw_month_sha256']
    assert sha(numeric.tobytes(order='C'))==want['numeric_values_csv_parse_le_f64_sha256']
    print(f'Historical calendar verified: {numeric.size:,} numeric values, dates and column order.')
