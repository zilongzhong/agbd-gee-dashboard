"""
Prepare GEE-ready uploads + local reference statistics for the AGBD dashboard app.

Inputs
  Valid_2014_2025/LC_cropped_<y>_<y>.tif                    predicted AGBD (Int16, nodata -1), 12 years
  G_Download/agb_density_{2018,2023}_30m_common_valid_x10.tif  validation AGBD, already x10 -> Mg/ha
  All on the same grid: EPSG:26917, 30 m, 1200 x 1301 (see crop_to_agb_valid.py)

Outputs (gee_app/upload/)
  agbd_pred_2014_2025.tif       12-band Int16, nodata -1            -> GEE asset PRED_ASSET
  agbd_ref_2018_2023_x10.tif    2-band Float32 Mg/ha, nodata -9999  -> GEE asset REF_ASSET
  local_stats_yearly.csv        per-year stats + 3-yr moving average (cross-check for the app)
  local_stats_trend.csv         Sen's slope + Mann-Kendall of the regional mean series
  local_stats_validation.csv    R2, RMSE, MAE, bias, ... for 2018 / 2023

Run:  ~/miniconda3/envs/pl/bin/python prepare_gee_assets.py
"""

from itertools import combinations
from math import erf, sqrt
from pathlib import Path
import csv

import numpy as np
import rasterio

ROOT = Path('/media/george/WD_10TB')
PRED_DIR = ROOT / 'xesa_mar25/Valid_2014_2025'
REF_FILES = {y: ROOT / f'G_Download/agb_density_{y}_30m_common_valid_x10.tif' for y in (2018, 2023)}
OUT = ROOT / 'xesa_mar25/gee_app/upload'
YEARS = list(range(2014, 2026))
PIXEL_HA = 0.09  # 30 m x 30 m
OUT.mkdir(parents=True, exist_ok=True)

COG = dict(driver='GTiff', compress='deflate', tiled=True, blockxsize=256, blockysize=256)


def write_csv(path, rows):
    with open(path, 'w', newline='') as f:
        wr = csv.DictWriter(f, fieldnames=rows[0].keys())
        wr.writeheader()
        wr.writerows({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()} for r in rows)


# ---------------------------------------------------------------- predictions
pred = []
for y in YEARS:
    with rasterio.open(PRED_DIR / f'LC_cropped_{y}_{y}.tif') as src:
        pred.append(src.read(1))
        crs, transform, h, w = src.crs, src.transform, src.height, src.width
pred = np.stack(pred)  # (12, h, w)

with rasterio.open(OUT / 'agbd_pred_2014_2025.tif', 'w', height=h, width=w, count=len(YEARS),
                   dtype='int16', crs=crs, transform=transform, nodata=-1, **COG) as dst:
    dst.write(pred)
    for i, y in enumerate(YEARS, 1):
        dst.set_band_description(i, f'b{y}')

# ---------------------------------------------------------------- reference (x10, Mg/ha)
ref = {}
for y, f in REF_FILES.items():
    with rasterio.open(f) as src:
        assert src.transform == transform and src.crs == crs, f'grid mismatch {f}'
        ref[y] = src.read(1)
with rasterio.open(OUT / 'agbd_ref_2018_2023_x10.tif', 'w', height=h, width=w, count=2,
                   dtype='float32', crs=crs, transform=transform, nodata=-9999, **COG) as dst:
    for i, y in enumerate(REF_FILES, 1):
        dst.write(np.where(np.isfinite(ref[y]), ref[y], -9999).astype('float32'), i)
        dst.set_band_description(i, f'r{y}')
old = OUT / 'agbd_ref_2018_2023.tif'   # superseded raw-unit upload
if old.exists():
    old.unlink()

# ---------------------------------------------------------------- yearly stats
# Common mask = valid reference in both years AND prediction valid in every year (same as the app)
common = np.isfinite(ref[2018]) & np.isfinite(ref[2023]) & (pred >= 0).all(axis=0)
rows = []
for i, y in enumerate(YEARS):
    v = pred[i][common].astype(float)
    rows.append(dict(year=y, n_pixels=v.size, mean=v.mean(), std=v.std(), median=np.median(v),
                     p10=np.percentile(v, 10), p90=np.percentile(v, 90),
                     stock_Tg=v.sum() * PIXEL_HA / 1e6))
means = np.array([r['mean'] for r in rows])
for i, r in enumerate(rows):  # centred 3-yr moving average, shrinking at the ends (as in the app)
    r['mean_ma3'] = means[max(0, i - 1):i + 2].mean()
write_csv(OUT / 'local_stats_yearly.csv', rows)

# ---------------------------------------------------------------- trend of regional mean
x = np.array(YEARS, float)
slopes = [(means[j] - means[i]) / (x[j] - x[i]) for i, j in combinations(range(len(x)), 2)]
sen = float(np.median(slopes))
s = sum(np.sign(means[j] - means[i]) for i, j in combinations(range(len(x)), 2))
n = len(x)
var_s = n * (n - 1) * (2 * n + 5) / 18
z = (s - np.sign(s)) / sqrt(var_s) if s != 0 else 0.0
p = 2 * (1 - 0.5 * (1 + erf(abs(z) / sqrt(2))))
write_csv(OUT / 'local_stats_trend.csv', [dict(years=f'{YEARS[0]}-{YEARS[-1]}', sen_slope_Mg_ha_yr=sen,
          sen_slope_pct_yr=sen / means.mean() * 100, mk_S=float(s), mk_z=float(z), mk_p=float(p))])

# ---------------------------------------------------------------- validation
vrows = []
for y in REF_FILES:
    o = ref[y][common].astype(float)
    e = pred[YEARS.index(y)][common].astype(float)
    d = e - o
    slope, icpt = np.polyfit(o, e, 1)
    r = np.corrcoef(o, e)[0, 1]
    rmse = np.sqrt((d ** 2).mean())
    vrows.append(dict(year=y, n=o.size, ref_mean=o.mean(), pred_mean=e.mean(),
                      r2=r ** 2, rmse=rmse, mae=np.abs(d).mean(), bias=d.mean(),
                      rmse_pct=rmse / o.mean() * 100, r=r,
                      r2_1to1=1 - (d ** 2).sum() / ((o - o.mean()) ** 2).sum(),
                      slope=slope, intercept=icpt))
write_csv(OUT / 'local_stats_validation.csv', vrows)

print('common-mask pixels:', int(common.sum()))
for r in rows:
    print(f"{r['year']}: mean {r['mean']:.1f}  ma3 {r['mean_ma3']:.1f}  stock {r['stock_Tg']:.3f} Tg")
print(f"Regional-mean trend: Sen {sen:.3f} Mg/ha/yr, MK z {z:.2f}, p {p:.3f}")
for r in vrows:
    print(f"{r['year']}: R2 {r['r2']:.3f}  RMSE {r['rmse']:.2f}  MAE {r['mae']:.2f}  bias {r['bias']:.2f}  "
          f"R2(1:1) {r['r2_1to1']:.3f}")
print('->', OUT)
