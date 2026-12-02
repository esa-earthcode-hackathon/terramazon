
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np
import rasterio
from rasterio.windows import Window, bounds as window_bounds, from_bounds
from rasterio.warp import reproject, Resampling

#!/usr/bin/env python3
"""WWF ecoregion analysis using the ShivaCarbon notebook inputs.

Environment (conda-forge): python>=3.10 geopandas shapely>=2 rasterio gdal
earthaccess h5py xarray rioxarray zarr dask fsspec aiohttp pandas matplotlib numpy.
Authenticate with NASA Earthdata (earthaccess.login); configure .netrc for batch jobs.
JRC forest data is downloaded from the global COG for each region's CCI extent.
CCI, JRC, GEDI and class-10 rasters are retained and reused for existing IDs.
Use a fresh root for new input versions or changed region geometries.
Place wwf_terr_ecos.gpkg in /mnt/hddarchive.nfs/carbon and set the OBJECTIDs
in main() before running:
  python compare_CCI_GEDI_complexity.py
"""
import csv
import h5py
import pandas as pd
import geopandas as gpd
import shapely
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rasterio.warp import transform_bounds

from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
import xarray as xr
import rioxarray  # registers the .rio accessor

CCI_V7_STORE = (
    "https://s3.gfz.de/dog.atlaseo-glm.eo-gridded-data"
    "/collections/CCI_BIOMASS/CCI_BIOMASS_v7.0.zarr"
)
JRC_GFT_URL = (
    "https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/"
    "FOREST/GFT2020/LATEST/single-cog/JRC_GFT2020_V1_cog.tif"
)


def download_jrc_gft(region, cci_tif, output_tif, source_url=JRC_GFT_URL):
    """Cache native-resolution JRC codes covering the entire CCI raster extent."""
    if len(region) != 1 or region.crs is None:
        raise ValueError("Pass a one-row GeoDataFrame with a defined CRS.")

    output = Path(output_tif)
    output.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.Env(
        GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
        CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",
        GDAL_HTTP_VERSION="1.1",
    ):
        with rasterio.open(source_url) as src, rasterio.open(cci_tif) as ref:
            polygon = region.to_crs(src.crs).geometry.item()
            if polygon is None or polygon.is_empty:
                raise ValueError("The selected ecoregion has no geometry.")
            if src.crs != ref.crs:
                raise ValueError("The JRC and CCI rasters must have the same CRS.")
            extent_box = box(*ref.bounds)
            if not box(*src.bounds).covers(extent_box):
                raise ValueError("The JRC source does not cover the full CCI raster extent.")

            # Keep full boundary cells: masking at the polygon would bias their forest shares.
            extent = geometry_window(src, [extent_box])
            profile = {
                "driver": "GTiff", "width": int(extent.width), "height": int(extent.height),
                "count": 1, "dtype": src.dtypes[0], "crs": src.crs,
                "transform": src.window_transform(extent), "nodata": src.nodata,
                "tiled": True, "blockxsize": 512, "blockysize": 512,
                "compress": "deflate", "BIGTIFF": "IF_SAFER",
            }
            with NamedTemporaryFile(dir=output.parent, suffix=".tif", delete=False) as f:
                temporary = Path(f.name)
            try:
                with rasterio.Env(GDAL_TIFF_INTERNAL_MASK=True):
                    with rasterio.open(temporary, "w", **profile) as dst:
                        dst.set_band_description(1, "JRC forest type, 2020")
                        dst.update_tags(source=source_url, reference_year="2020")
                        for _, win in dst.block_windows(1):
                            source_win = Window(
                                extent.col_off + win.col_off, extent.row_off + win.row_off,
                                win.width, win.height,
                            )
                            block = src.read(1, window=source_win, masked=True)
                            fill = src.nodata if src.nodata is not None else 0
                            dst.write(block.filled(fill), 1, window=win)
                            dst.write_mask(~np.ma.getmaskarray(block), window=win)
                temporary.replace(output)
            finally:
                temporary.unlink(missing_ok=True)

    return output


def jrc_forest_on_cci_grid(cci_tif, tile_paths, output_tif, purity=0.80):
    """Calculate JRC forest-type percentages and strata on a clipped CCI grid."""
    if not 0.5 < purity <= 1:
        raise ValueError("purity must be greater than 0.5 and at most 1.")

    tile_paths = list(dict.fromkeys(Path(p).resolve() for p in tile_paths))
    if not tile_paths:
        raise ValueError("Provide the cached JRC tile paths.")

    output = Path(output_tif)
    output.parent.mkdir(parents=True, exist_ok=True)
    codes = np.array([1, 10, 20], dtype="uint8")
    nodata = -9999.0

    with ExitStack() as stack:
        ref = stack.enter_context(rasterio.open(cci_tif))
        tiles = [stack.enter_context(rasterio.open(p)) for p in tile_paths]

        # The window and area calculations assume the original north-up grids.
        for src in [ref, *tiles]:
            t = src.transform
            if src.crs != ref.crs or t.b != 0 or t.d != 0 or t.a <= 0 or t.e >= 0:
                raise ValueError("Use the original north-up CCI and JRC rasters in the same CRS.")

        profile = {
            "driver": "GTiff", "width": ref.width, "height": ref.height,
            "crs": ref.crs, "transform": ref.transform,
            "count": 4, "dtype": "float32", "nodata": nodata,
            "tiled": True, "blockxsize": 128, "blockysize": 128,
            "compress": "deflate", "BIGTIFF": "IF_SAFER",
        }

        # Write under a temporary name so an interrupted run leaves no partial output.
        with TemporaryDirectory(dir=output.parent) as work:
            temp = Path(work) / "forest_on_cci.tif"

            with rasterio.open(temp, "w", **profile) as dst:
                dst.descriptions = (
                    "Naturally regenerating forest (%)",
                    "Primary forest (%)",
                    "Planted or plantation forest (%)",
                    "Dominant JRC class passing purity threshold",
                )
                dst.update_tags(reference_year="2020", purity_threshold=str(purity))

                total = ((ref.width + 127) // 128) * ((ref.height + 127) // 128)
                last_report = monotonic()
                print(f"Processing {total:,} CCI blocks...", flush=True)

                for i, (_, win) in enumerate(dst.block_windows(1), start=1):
                    height, width = int(win.height), int(win.width)
                    data = np.full((4, height, width), nodata, dtype="float32")
                    valid_cci = ref.read_masks(1, window=win) > 0

                    if valid_cci.any():
                        left, bottom, right, top = window_bounds(win, ref.transform)
                        target_transform = ref.window_transform(win)
                        fractions = np.zeros((3, height, width), dtype="float32")
                        coverage = np.zeros((height, width), dtype="float32")

                        # Exact tile-edge fractions prevent double-counting cells
                        # that straddle the join between the two cached JRC tiles.
                        x = left + np.arange(width) * ref.res[0]
                        y = top - np.arange(height) * ref.res[1]

                        for src in tiles:
                            b = src.bounds
                            overlap = (
                                max(left, b.left), max(bottom, b.bottom),
                                min(right, b.right), min(top, b.top),
                            )
                            if overlap[0] >= overlap[2] or overlap[1] >= overlap[3]:
                                continue

                            wx = np.clip(
                                (np.minimum(x + ref.res[0], b.right)
                                 - np.maximum(x, b.left)) / ref.res[0], 0, 1
                            )
                            wy = np.clip(
                                (np.minimum(y, b.top)
                                 - np.maximum(y - ref.res[1], b.bottom)) / ref.res[1], 0, 1
                            )
                            weight = wy[:, None] * wx[None, :]
                            coverage += weight

                            # Read only the fine-resolution pixels for this CCI block.
                            sw = from_bounds(*overlap, transform=src.transform)
                            c0 = max(0, int(np.floor(sw.col_off)))
                            r0 = max(0, int(np.floor(sw.row_off)))
                            c1 = min(src.width, int(np.ceil(sw.col_off + sw.width)))
                            r1 = min(src.height, int(np.ceil(sw.row_off + sw.height)))
                            sw = Window(c0, r0, c1 - c0, r1 - r0)
                            raw = src.read(1, window=sw, masked=True).filled(0)

                            for band, code in enumerate(codes):
                                share = np.zeros((height, width), dtype="float32")
                                reproject(
                                    source=(raw == code).astype("float32"),
                                    destination=share,
                                    src_transform=src.window_transform(sw),
                                    src_crs=src.crs,
                                    dst_transform=target_transform,
                                    dst_crs=ref.crs,
                                    resampling=Resampling.average,
                                )
                                fractions[band] += share * weight

                        valid = valid_cci & np.isclose(coverage, 1.0, atol=1e-5)
                        fractions = np.clip(fractions, 0, 1)
                        data[:3, valid] = 100 * fractions[:, valid]
                        dominant = codes[fractions.argmax(axis=0)]
                        strata = np.where(fractions.max(axis=0) >= purity, dominant, 0)
                        data[3, valid] = strata[valid]

                    dst.write(data, window=win)

                    if monotonic() - last_report >= 15 or i == total:
                        print(f"{i:,}/{total:,} blocks ({i / total:.0%})", flush=True)
                        last_report = monotonic()

            temp.replace(output)

    return output
