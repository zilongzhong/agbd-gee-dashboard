"""
Crop the yearly land-cover TIFs (Cropped_2014_2025) to the AGB "common valid" footprint.

Reference grid/mask: G_Download/agb_density_{2018,2023}_30m_common_valid.tif
  - EPSG:26917 (UTM 17N), 30 m, 1200 x 1301 px, NaN = invalid
  - Both files share an identical valid-pixel footprint, so their union is used as the mask.

For each LC_cropped_<year>_<year>.tif:
  1. Reproject (nearest neighbour - categorical data) onto the AGB grid, so output
     pixels align 1:1 with the AGB rasters.
  2. Set pixels outside the AGB valid footprint to nodata (-1).
  3. Write to Valid_2014_2025/ with the same filename.
"""

from pathlib import Path

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject

AGB_FILES = [
    Path('/media/george/WD_10TB/G_Download/agb_density_2018_30m_common_valid.tif'),
    Path('/media/george/WD_10TB/G_Download/agb_density_2023_30m_common_valid.tif'),
]
IN_DIR = Path('/media/george/WD_10TB/xesa_mar25/Cropped_2014_2025')
OUT_DIR = Path('/media/george/WD_10TB/xesa_mar25/Valid_2014_2025')
NODATA = -1

OUT_DIR.mkdir(exist_ok=True)

# Reference grid + valid mask (union of both AGB files)
valid = None
for f in AGB_FILES:
    with rasterio.open(f) as ref:
        if valid is None:
            dst_crs, dst_transform = ref.crs, ref.transform
            dst_shape = (ref.height, ref.width)
            valid = np.isfinite(ref.read(1))
        else:
            assert ref.crs == dst_crs and ref.transform == dst_transform, f'grid mismatch: {f}'
            valid |= np.isfinite(ref.read(1))
print(f'Reference grid {dst_shape[1]}x{dst_shape[0]} {dst_crs}; valid pixels: {valid.sum():,}\n')

for f in sorted(IN_DIR.glob('*.tif')):
    with rasterio.open(f) as src:
        out = np.full(dst_shape, NODATA, dtype=src.dtypes[0])
        reproject(
            source=rasterio.band(src, 1),
            destination=out,
            src_nodata=src.nodata,
            dst_transform=dst_transform,
            dst_crs=dst_crs,
            dst_nodata=NODATA,
            resampling=Resampling.nearest,
        )
        dtype = src.dtypes[0]

    out[~valid] = NODATA

    profile = dict(
        driver='GTiff', height=dst_shape[0], width=dst_shape[1], count=1,
        dtype=dtype, crs=dst_crs, transform=dst_transform, nodata=NODATA,
        compress='lzw', tiled=True, blockxsize=256, blockysize=256,
    )
    out_path = OUT_DIR / f.name
    with rasterio.open(out_path, 'w', **profile) as dst:
        dst.write(out, 1)

    n_data = int((out != NODATA).sum())
    n_lost = int((valid & (out == NODATA)).sum())
    print(f'{f.name}: data px {n_data:,} | valid px with LC nodata {n_lost:,} | '
          f'classes {np.unique(out[out != NODATA]).tolist()}')

print('\nDone ->', OUT_DIR)
