"""Build the aligned FRED-MD forecasting panel from the official vintage."""
import argparse
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd

DROP = ["NONBORRES", "ACOGNO", "ANDENOx", "TWEXAFEGSMTHx", "UMCSENTx"]
EXPECTED = "334ddbc963dc55fb5dbeeb798cfa3916885b519d463ddb81066494d13dbb15d9"

def prepare(source):
    if hashlib.sha256(source.read_bytes()).hexdigest() != EXPECTED:
        raise ValueError("Expected the exact September 2025 FRED-MD vintage CSV")
    raw = pd.read_csv(source)
    codes = raw.iloc[0, 1:].astype(float).astype(int).drop(DROP)
    data = raw.iloc[1:].copy()
    dates = pd.to_datetime(data.iloc[:, 0], format="%m/%d/%Y", errors="coerce")
    data = data.loc[dates.notna(), codes.index].copy()
    data.index = pd.DatetimeIndex(dates.dropna(), name="raw_month")
    # Archive convention: codes 4 and 5 both used log levels. This intentionally
    # does not implement the generic FRED-MD tcode-5 recommendation.
    transformed = {}
    for col, code in codes.items():
        v = pd.to_numeric(data[col], errors="coerce")
        if code in (4, 5, 6):
            v = np.log(v.where(v > 0))
        if code in (3, 6):
            v = v.diff()
        transformed[col] = v
    frame = pd.DataFrame(transformed).loc["1962-07-01":"2024-12-01"].copy()
    if len(frame) != 750 or not frame.index.equals(pd.date_range("1962-07-01", periods=750, freq="MS")):
        raise ValueError("Unexpected calendar")
    gaps = {(frame.index[i].strftime("%Y-%m-%d"), frame.columns[j])
            for i, j in zip(*np.where(frame.isna()))}
    if gaps != {("2020-04-01", "CP3Mx"), ("2020-04-01", "COMPAPFFx")}:
        raise ValueError(f"Unexpected gaps: {gaps}")
    # The archived pre-interpolation panel was rounded to ten significant digits.
    frame = frame.apply(lambda col: col.map(
        lambda value: float(f'{value:.10g}') if pd.notna(value) else value))
    for name in ("CP3Mx", "COMPAPFFx"):
        frame[name] = frame[name].interpolate(method="linear")
    frame.insert(0, "month_id", frame.index.year * 12 + frame.index.month - 1)
    frame["TARGET_Y"] = frame.CPIAUCSL
    return frame

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    prepare(args.source).to_csv(args.output)
