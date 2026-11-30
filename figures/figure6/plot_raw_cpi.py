from __future__ import annotations
import argparse, csv, hashlib, io, json, math, zipfile
from datetime import date, datetime, timezone
from pathlib import Path
import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

HERE = Path(__file__).resolve().parent
ARCHIVE = "official_2015_2025.zip"
MEMBER = "FRED-MD_2025m09.csv"
ZIP_SHA = "7cf486e5f7fe6142fa47f78dedbb290111cfdd0ff6ac2273400110103271e41e"
MEMBER_SHA = "334ddbc963dc55fb5dbeeb798cfa3916885b519d463ddb81066494d13dbb15d9"
SERIES = "CPIAUCSL"
START, END = date(1960, 1, 1), date(2024, 12, 1)
SOURCE = "https://www.stlouisfed.org/-/media/project/frbstl/stlouisfed/research/fred-md/historical-vintages-of-fred-md-2015-01-to-2025-12.zip"
METADATA = "https://fred.stlouisfed.org/series/CPIAUCSL"
H = lambda x: hashlib.sha256(x).hexdigest()

p = argparse.ArgumentParser(description="Draw the untransformed September 2025 FRED-MD CPI level.")
p.add_argument("--source", type=Path, default=HERE / MEMBER,
               help="Verified official vintage member CSV or official 2015–2025 ZIP.")
p.add_argument("--out", type=Path, default=HERE)
p.add_argument("--check-transformed", type=Path,
               help="Optional manuscript tcode_mod working panel; check levels recover its CPI log differences.")
a = p.parse_args()
a.out.mkdir(parents=True, exist_ok=True)
source = a.source.read_bytes()
if a.source.suffix.lower() == ".zip":
    assert H(source) == ZIP_SHA
    with zipfile.ZipFile(io.BytesIO(source)) as z:
        [member] = [n for n in z.namelist() if Path(n).name == MEMBER]
        source = z.read(member)
assert H(source) == MEMBER_SHA
(a.out / MEMBER).write_bytes(source)
rows = list(csv.DictReader(io.StringIO(source.decode("utf-8-sig"))))
date_key = next(iter(rows[0]))
assert rows[0][date_key].lower().startswith("transform")
values = {datetime.strptime(r[date_key], "%m/%d/%Y").date(): float(r[SERIES])
          for r in rows[1:] if r[date_key]}
dates = [date(y, m, 1) for y in range(START.year, END.year + 1)
         for m in range(1, 13) if START <= date(y, m, 1) <= END]
assert len(dates) == 780 and all(d in values and math.isfinite(values[d]) and values[d] > 0 for d in dates)
v = [values[d] for d in dates]
series_out = a.out / "CPIAUCSL_level_Jan1960_Dec2024.csv"
with series_out.open("w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(("observation_date", SERIES))
    w.writerows((d.isoformat(), x) for d, x in zip(dates, v))

plt.rcParams.update({
    "font.family": "DejaVu Serif", "font.size": 10, "axes.labelsize": 10,
    "xtick.labelsize": 9, "ytick.labelsize": 9, "pdf.fonttype": 42,
    "axes.linewidth": .6, "path.simplify": False,
})
fig, ax = plt.subplots(figsize=(6.3, 2.9))
fig.subplots_adjust(left=.122, right=.977, bottom=.185, top=.965)
ax.plot(dates, v, color="#173a59", linewidth=1.3, zorder=3)
ax.set_xlim(date(1959, 3, 1), date(2026, 1, 1))
ax.set_ylim(0, 330)
ax.set_yticks(range(0, 301, 50))
ax.yaxis.set_minor_locator(mticker.NullLocator())
ticks = [date(y, 1, 1) for y in (1960, 1970, 1980, 1990, 2000, 2010, 2020)]
ax.set_xticks(ticks, [str(d.year) for d in ticks])
ax.set_xlabel("Year")
ax.set_ylabel("CPI index (1982–84 = 100)")
ax.grid(axis="y", color="#d9dde1", linewidth=.45)
ax.tick_params(direction="out", width=.55, length=2.6, color="#4a535b")
for pos in ("top", "right"):
    ax.spines[pos].set_visible(False)
for pos in ("bottom", "left"):
    ax.spines[pos].set_color("#4a535b")
pdf = a.out / "CPIAUCSL_level.pdf"
fig.savefig(pdf, format="pdf", metadata={
    "Title": "U.S. consumer price index (CPIAUCSL), January 1960–December 2024",
    "Subject": "Seasonally adjusted monthly levels, September 2025 FRED-MD vintage",
    "CreationDate": datetime(2026, 11, 24, tzinfo=timezone.utc),
})
plt.close(fig)

audit = {
    "series": SERIES, "units": "Index 1982–1984=100",
    "seasonal_adjustment": "Seasonally Adjusted", "frequency": "Monthly",
    "vintage": "September 2025", "plot_value": "raw index level (not log, growth or rebased)",
    "source": SOURCE, "metadata": METADATA, "archive_sha256": ZIP_SHA,
    "vintage_member": MEMBER, "vintage_member_sha256": H(source),
    "n": len(v), "first_date": dates[0].isoformat(), "last_date": dates[-1].isoformat(),
    "first_value": v[0], "last_value": v[-1], "min": min(v), "max": max(v),
    "pdf_sha256": H(pdf.read_bytes()), "csv_sha256": H(series_out.read_bytes()),
    "matplotlib_version": matplotlib.__version__,
}
if a.check_transformed:
    transformed = list(csv.DictReader(io.StringIO(a.check_transformed.read_text(encoding="utf-8-sig"))))
    errors = []
    for row in transformed:
        d = date.fromisoformat(row["sasdate"][:10])
        prev = date(d.year if d.month > 1 else d.year-1, d.month-1 if d.month > 1 else 12, 1)
        errors.append(abs(math.log(values[d])-math.log(values[prev])-float(row[SERIES])))
    assert len(errors) == 780 and max(errors) < 1e-10
    audit["working_panel_sha256"] = H(a.check_transformed.read_bytes())
    audit["working_panel_logdiff_check_n"] = len(errors)
    audit["working_panel_logdiff_max_abs_error"] = max(errors)
try:
    from pypdf import PdfReader
except ImportError:
    pass
else:
    [page] = PdfReader(pdf).pages
    assert len(page.images) == 0
    assert "CPI index" in page.extract_text()
    audit["pdf_pages"] = 1
    audit["embedded_raster_images"] = len(page.images)
    audit["pdf_bbox_pt"] = [float(page.mediabox.width), float(page.mediabox.height)]
(a.out / "VALIDATION.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
print(json.dumps(audit, indent=2, ensure_ascii=True))


