# AGBD Decadal Dynamics Dashboard

An interactive Google Earth Engine app for exploring **annual 30 m aboveground biomass density (AGBD), 2014–2025**. It shows the decadal trend and checks the predictions against reference maps for **2018 and 2023**.

**▶ Live app:** https://ee-zhongzl924.projects.earthengine.app/view/agbd-dynamics

![Dashboard overview](docs/overview.jpg)

## Features

- **Pick your years.** Tick any combination of 2014–2025, or use the presets (all, first half, second half, every other year).
- **Smoothed trends.** Choose LOESS or a 3/5-year moving average, with a Sen's slope trend line and a Mann–Kendall significance test.
- **Trend maps.** View per-pixel trend (Sen's slope), significant gain or loss areas, change between any two years, and year-to-year variability.
- **Validation.** Compare predictions with the 2018 and 2023 reference maps using **R², RMSE and MAE**, plus bias, scatter plots and histograms.
- **Your own area.** Analyse the whole study area, draw a polygon, or pick a predefined region. Click any pixel to see its 12-year history.

## Example results

| Regional trend (all years) | Where biomass changed (p < 0.05) |
|---|---|
| ![Trend chart](docs/trend_chart.png) | ![Trend map](docs/trend_map.jpg) |
| Orange = LOESS smooth, blue dashed = Sen's slope, red ◆ = reference mean | Red = significant loss, green = significant gain |

**Validation against the 2018 and 2023 reference maps** (862,474 pixels, about 776 km²):

![Validation scatter plots](docs/validation.png)

| Year | R² | RMSE (Mg/ha) | MAE (Mg/ha) | Bias (Mg/ha) |
|---|---|---|---|---|
| 2018 | 0.575 | 27.86 | 18.63 | +10.64 |
| 2023 | 0.610 | 24.58 | 16.66 | +7.64 |

**Key findings:**
- **No significant regional trend.** Biomass changes by −0.20 Mg/ha per year from 2014 to 2025 (Mann–Kendall p = 0.73), and year-to-year swings are large.
- **Predictions explain about 60 % of the variation** in the reference maps.
- **Predictions run high**, especially at low biomass.

## Run it yourself

1. **Prepare the data.** Run `python prepare_gee_assets.py`. It writes 2 GeoTIFFs to `upload/`, one with the 12 years of predictions and one with the 2 reference years.
2. **Upload to Earth Engine.** In the [Code Editor](https://code.earthengine.google.com), go to *Assets → NEW → GeoTIFF* and upload both files.
3. **Point the script at your assets.** Paste `agbd_dashboard_app.js` into a new script, then set `PRED_ASSET` and `REF_ASSET` at the top.
4. **Run.** Click *Run*, or publish it via *Apps → NEW APP*.

Free for noncommercial and research use.

## Files

| File | Purpose |
|---|---|
| `agbd_dashboard_app.js` | The Earth Engine app (UI, charts, statistics) |
| `prepare_gee_assets.py` | Builds the GEE upload files and baseline statistics |
| `crop_to_agb_valid.py` | Crops the yearly AGBD rasters to the reference grid and valid area |
| `upload/*.csv` | Reference numbers for checking the app's output |
| `docs/details.md` | Full technical notes: methods, metric definitions, data flow |

The raster data (`*.tif`) is not included in this repository.
