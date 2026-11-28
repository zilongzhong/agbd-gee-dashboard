# AGBD Decadal Dynamics Dashboard: Google Earth Engine app

This app is an interactive dashboard for the 2014–2025 annual 30 m AGBD predictions. It shows:

1. the **decadal trend**: you choose which years to analyse, and the app adds smoothed curves (LOESS or moving average) and a Sen's slope / Mann–Kendall trend;
2. the **validation** against the ×10 reference AGBD maps for 2018 and 2023 (Mg/ha), with **R², RMSE and MAE** as the headline metrics.

## 1. Data flow

```
xesa_mar25/Cropped_2014_2025/LC_cropped_<y>_<y>.tif          (WGS84, ~30 m, large extent)
        │  crop_to_agb_valid.py: nearest-neighbour onto the AGB grid + valid mask
        ▼
xesa_mar25/Valid_2014_2025/LC_cropped_<y>_<y>.tif            (EPSG:26917, 30 m, 1200×1301)
G_Download/agb_density_{2018,2023}_30m_common_valid_x10.tif  (reference ×10 → Mg/ha)
        │  gee_app/prepare_gee_assets.py
        ▼
gee_app/upload/agbd_pred_2014_2025.tif       12 bands, Int16, nodata −1          ─┐ upload as
gee_app/upload/agbd_ref_2018_2023_x10.tif     2 bands, Float32 Mg/ha, nodata −9999 ─┘ GEE assets
gee_app/upload/local_stats_{yearly,trend,validation}.csv   baseline numbers for checking
        ▼
gee_app/agbd_dashboard_app.js  ─►  GEE Code Editor  ─►  Apps (published web app)
```

The prediction stack and the reference stack share the same grid exactly. GEE computes every statistic on that native grid (`crs: PROJ`), so nothing is resampled. The reference is already in Mg/ha, so the app applies **no unit factor**.

## 2. Deploy

1. **Upload assets.** In the Code Editor, go to *Assets → NEW → Image upload (GeoTIFF)*.
   - Upload `upload/agbd_pred_2014_2025.tif` as asset `agbd_pred_2014_2025`.
   - Upload `upload/agbd_ref_2018_2023_x10.tif` as asset `agbd_ref_2018_2023_x10`.

   Keep the default settings. The script masks `< 0`, `-9999` and NaN, and renames GEE's default `b1…bN` band names.
2. **Configure.** At the top of `agbd_dashboard_app.js`, set `PRED_ASSET` and `REF_ASSET`. You can also set `REGIONS_ASSET` and `REGION_NAME_FIELD`, for example to the MPE polygons from `mpe_shp.zip` or an ecoregion layer, so that these regions appear in the region dropdown.
3. **Run** the script in the Code Editor. With *Whole study area* and all years selected, check that the app's numbers match `upload/local_stats_*.csv` (see §5).
4. **Publish.** Go to *Apps → NEW APP*, choose the script and a Cloud project. Share both assets so the app can read them.

## 3. Dashboard

```
┌──────────────────────── side panel (480 px) ───────────────────────┬──────────── map ────────────┐
│ 1 · Years used for charts and trends                                │                             │
│   ☑2014 ☑2015 … ☑2025   [All] [2014–2019] [2020–2025] [Every other] │  layer for the map year,    │
│ 2 · Smoothed trend  [LOESS ▼]   ☑ Sen's slope line                  │  region outline, legend     │
│ 3 · Map   year slider · layer ▼ · comparison year ▼                 │                             │
│ 4 · Region ▼ (whole / draw polygon / uploaded regions) · threshold  │  click → Pixel inspector    │
│ Summary cards: Mean AGBD · Stock · Area · Regional trend · Epoch Δ · Sig. loss/gain             │
│ [Decadal dynamics] [Validation 2018 / 2023] [Pixel inspector]       │                             │
└─────────────────────────────────────────────────────────────────────┴─────────────────────────────┘
```

### Year selection
- **Checkboxes** decide which years feed the trend analysis. They control the trend charts, the regional Sen's slope and Mann–Kendall test, the per-pixel trend maps and trend classes, the CV, and the epoch comparison.
- **Presets** are one-click selections: all years, the first half, the second half, or every other year.
- **Minimum:** you need at least 3 years. Changes are debounced, so all statistics recompute once you stop clicking.
- **Map year slider:** chooses the year shown on the map. A separate **comparison year** drives the "Change: map year − comparison year" layer.

### Smoothed trend
All smoothing is applied to the regional series, in both the main chart and the stock chart, and to the pixel series in the inspector.

| Option | Method |
|---|---|
| LOESS (default) | Local linear regression with tricube weights on the nearest 60 % of selected years. Follows curvature without overfitting 12 points |
| 3- / 5-yr moving average | Centred mean over neighbouring selected years. The window shrinks at the ends |
| None | Annual values only |
| Sen's slope line (toggle) | Robust linear trend: the median of pairwise slopes. The **Mann–Kendall** test gives the p-value |

The map layer *"AGBD – smoothed (centred mean, map year)"* is a per-pixel 3-yr mean, or a 5-yr mean when the 5-yr option is selected, built from the selected years around the map year.

### Map layers
These include predicted AGBD for the map year, smoothed AGBD, reference AGBD for 2018/2023, predicted − reference, change between the map year and the comparison year, epoch change, Sen's slope, significant-trend class (p < 0.05) and interannual CV. The last four are computed over the **selected years**.

### Tab: Decadal dynamics
- **Trend chart:** the annual regional mean, the P10/P90 envelope across pixels, the smoothed curve, the Sen's slope line, and the 2018/2023 reference means. A caption above it gives Sen's slope in Mg/ha/yr and %/yr, the Mann–Kendall z and p, and a plain-language verdict.
- **Year-to-year change:** a column chart of Δ mean AGBD between consecutive selected years, red for decreases and green for increases.
- **Biomass stock:** Tg per year as bars, with the smoothed line.
- **Trend classes:** a donut chart of per-pixel trend classes (significant loss, no significant trend, significant gain).
- **Distribution shift:** histograms of the first vs the last selected epoch.

### Tab: Validation 2018 / 2023
- **Headline cards** for each year:
  - **R²** (with r)
  - **RMSE** (Mg/ha and % of the reference mean)
  - **MAE** (with bias)
- **Full table:** n, R², RMSE, MAE, bias, relative RMSE, r, R² against the 1:1 line, the means, and the OLS slope and intercept.
- **Bar chart** comparing RMSE, MAE and |bias| between the two years.
- **Scatter plot** for each year (≈2,000 sampled pixels) with a 1:1 line and an OLS trendline, plus histograms of the reference and predicted distributions.
- **Change agreement 2018 → 2023:** mean Δ, r(Δ), and a 3×3 loss/stable/gain table at ±threshold with the direction agreement.

**Metric definitions:**
- R² = squared Pearson r between predicted and reference.
- RMSE = √mean((pred − ref)²).
- MAE = mean|pred − ref|.
- R² against the 1:1 line = 1 − SSE/SST. Unlike R², it also penalises bias.

All validation statistics use **every** pixel in the region. Only the scatter plots are sampled.

### Tab: Pixel inspector
Click the map to see that pixel's series over the selected years, with the smoothed curve, the Sen's slope line and the 2018/2023 reference values. The tab also gives the pixel's slope and Mann–Kendall p.

Any chart can be exported to CSV, SVG or PNG with its pop-out button.

## 4. Analysis mask
A pixel is analysed only if the reference is valid in both 2018 and 2023 **and** the prediction is valid in all 12 years. That leaves 862,474 pixels (≈ 776 km²), and every chart uses this same set. The prediction files are named `LC_*`, but their values are AGBD in Mg/ha, from the MPE_AGBD workflow.

## 5. Baseline numbers for the whole study area with all years selected (from `prepare_gee_assets.py`)

| Year | 2014 | 2015 | 2016 | 2017 | 2018 | 2019 | 2020 | 2021 | 2022 | 2023 | 2024 | 2025 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Mean AGBD (Mg/ha) | 36.1 | 30.0 | 34.3 | 38.0 | 33.0 | 40.2 | 35.0 | 37.8 | 33.5 | 30.8 | 39.2 | 27.2 |
| 3-yr moving avg | 33.0 | 33.5 | 34.1 | 35.1 | 37.1 | 36.1 | 37.7 | 35.4 | 34.1 | 34.5 | 32.4 | 33.2 |
| Stock (Tg) | 2.80 | 2.33 | 2.66 | 2.95 | 2.56 | 3.12 | 2.72 | 2.94 | 2.60 | 2.39 | 3.04 | 2.12 |

**Regional trend for 2014–2025:** Sen's slope is −0.19 Mg/ha/yr (≈ −0.6 %/yr). The Mann–Kendall test gives z = −0.34 and p = 0.73, so there is **no significant monotonic trend**. The LOESS curve rises from about 33 Mg/ha in 2014 to about 36.5 in 2019, then falls to about 31 in 2025.

| Validation (reference ×10, Mg/ha) | n | **R²** | **RMSE** | **MAE** | Bias | rRMSE | R² vs 1:1 | OLS slope / intercept |
|---|---|---|---|---|---|---|---|---|
| 2018 | 862,474 | **0.575** | **27.86** | **18.63** | +10.64 | 125 % | 0.225 | 0.94 / 11.9 |
| 2023 | 862,474 | **0.610** | **24.58** | **16.66** | +7.64 | 106 % | 0.422 | 0.89 / 10.1 |

**Interpretation notes:**
- **The predictions explain about 58–61 % of the variance in the reference.** 2023 agrees slightly better than 2018 on every metric.
- **The predictions are biased high** by about 8–11 Mg/ha, mostly at low biomass, where the intercept is about 10–12 Mg/ha. That is why R² against the 1:1 line (0.23 / 0.42) is much lower than R².
- **Relative RMSE above 100 % comes from the low reference mean** (about 22 Mg/ha). Many pixels are near zero.
- **Year-to-year swings in the regional mean are large** (27–40 Mg/ha). Rely on the smoothed curve and the Sen's slope rather than the change between two single years.

## 6. Possible extensions
- Stratify by ecoregion, ecozone or MPE polygon through `REGIONS_ASSET`.
- Add uncertainty bands if per-pixel prediction SD rasters exist.
- Add a disturbance overlay (fire perimeters or FIRMS from `G_Download`) to explain significant-loss pixels.
