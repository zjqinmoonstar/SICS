from pathlib import Path
from datetime import date
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import pandas as pd
df = pd.read_csv(Path(__file__).resolve().parents[1] / 'empirical' / 'FRED-MD_2025m09.csv')
ds = pd.to_datetime(df.iloc[:, 0], format='%m/%d/%Y', errors='coerce')
ix = ds.between('1960-01-01', '2024-12-01')
dates = ds[ix].dt.date
v = df.loc[ix, 'CPIAUCSL'].astype(float)
plt.rcParams.update({'font.family': 'DejaVu Serif', 'font.size': 10, 'axes.labelsize': 10, 'xtick.labelsize': 9, 'ytick.labelsize': 9, 'pdf.fonttype': 42, 'axes.linewidth': 0.6, 'path.simplify': False})
fig, ax = plt.subplots(figsize=(6.3, 2.9))
fig.subplots_adjust(left=0.122, right=0.977, bottom=0.185, top=0.965)
ax.plot(dates, v, color=(23 / 255, 58 / 255, 89 / 255), linewidth=1.3, zorder=3)
ax.set_xlim(date(1959, 3, 1), date(2026, 1, 1))
ax.set_ylim(0, 330)
ax.set_yticks(range(0, 301, 50))
ax.yaxis.set_minor_locator(mticker.NullLocator())
ticks = [date(y, 1, 1) for y in (1960, 1970, 1980, 1990, 2000, 2010, 2020)]
ax.set_xticks(ticks, [str(d.year) for d in ticks])
ax.set_xlabel('Year')
ax.set_ylabel('CPI index (1982–84 = 100)')
ax.grid(axis='y', color=(217 / 255, 221 / 255, 225 / 255), linewidth=0.45)
ax.tick_params(direction='out', width=0.55, length=2.6, color=(74 / 255, 83 / 255, 91 / 255))
for pos in ('top', 'right'):
    ax.spines[pos].set_visible(False)
for pos in ('bottom', 'left'):
    ax.spines[pos].set_color((74 / 255, 83 / 255, 91 / 255))
plt.show()
