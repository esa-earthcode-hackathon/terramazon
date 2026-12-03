#!/usr/bin/env python
"""Annual percentiles of tile biomass + CCI AGB/SD matched to the tile grid."""
from __future__ import annotations

import argparse
import json
import logging
import os
import re
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import botocore.handlers
import dask
import dask.array as da
import fsspec
import numpy as np
import rioxarray  # noqa: F401
import s3fs
import xarray as xr
from distributed import Client, LocalCluster, WorkerPlugin, as_completed
from rasterio.enums import Resampling
import geopandas as gpd
from concurrent.futures import ThreadPoolExecutor
from shapely.geometry import box
from shapely.prepared import prep
import rasterio
import rioxarray as rxr
import zarr
from zarr.codecs import BloscCodec


# logging setup
log = logging.getLogger("s4f")

# globals
ZARR3 = int(zarr.__version__.split(".")[0]) >= 3
FOOTPRINT_CACHE = Path("logs") / "footprints.json"
NAME_RE = re.compile(r"^([EW])(\d+(?:\.\d+)?)([NS])(\d+(?:\.\d+)?)_")


# config section
@dataclass(frozen=True)
class Config:
    # input tiles
    endpoint_url: str = "https://s3.zih.tu-dresden.de"
    bucket: str = "erscube:sense4fire"
    node: str = "output/300m/Amazon/"  # "output/300m/Amazon/"
    corner: str = "ll"
    name_contains: str | None = None
    sel_vars: tuple = ("bm_wood", "bm_herb", "bm_agb")
    # CCI biomass store
    cci_store: str = (
        "https://s3.gfz.de/dog.atlaseo-glm.eo-gridded-data"
        "/collections/CCI_BIOMASS/CCI_BIOMASS_v7.0.zarr"
    )
    cci_vars: tuple = (
        ("agb", "aboveground_biomass", "Above-ground biomass (CCI v7.0)"),
        ("agb_sd", "aboveground_biomass_std", "AGB standard deviation (CCI v7.0)"),
    )
    cci_x: str = "longitude"
    cci_y: str = "latitude"
    cci_crs: str = "EPSG:4326"
    tile_crs: str = "EPSG:4326"
    quantiles: tuple = (0.2, 0.4, 0.5, 0.6, 0.8, 0.95)
    chunk: int = 512
    pad_deg: float = 0.05
    # outputs **
    # local path or s3://bucket/prefix
    out_url: str = "out"
    # S3 endpoint of the *output* bucket
    out_endpoint: str | None = None
    # write objects with ACL public-read
    public: bool = True
    # Blosc/zstd level (max 9)
    clevel: int = 9
    # execution **
    max_inflight: int = 4
    retries: int = 2
    # area-of-interest filter **
    # path to a GeoPackage (or any OGR-readable file)
    aoi: str | None = None
    # layer name; default = first layer
    aoi_layer: str | None = None
    # OGR SQL attribute filter, e.g. "biome = 'Amazon'"
    aoi_where: str | None = None
    # degrees, applied in the tile CRS
    aoi_buffer: float = 0.0
    jrc_url: str = ("https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/"
                    "FOREST/GFT2020/LATEST/single-cog/JRC_GFT2020_V1_cog.tif")
    # min. fraction for a dominant class
    jrc_purity: float = 0.80
    # degrees of source padding around the tile
    jrc_pad: float = 0.01
    out_key: str | None = None
    out_secret: str | None = None
    hansen_version: str = "GFC-2024-v1.12"
    hansen_base: str = ("/vsicurl/https://storage.googleapis.com/"
                        "earthenginepartners-hansen")
    # lossyear 1..24 -> 2001..2024, pls read the hansen docs for more info
    hansen_last_year: int = 2024
    # % canopy closure that counts as forest
    hansen_canopy: float = 30.0
    # degrees of source padding around the tile
    hansen_pad: float = 0.002
    gedi_path: str = ("/data/data1/GEDI/01_incoming/GEDI04_B/GEDI_L4B_Gridded_Biomass_V2_1_2299/"
                      "GEDI_L4B_Gridded_Biomass_V2_1_2299/data/GEDI04_B_MW019MW223_02_002_02_R01000M_MI.tif")
    # degrees of source padding (about 2 cells of 1 km)
    gedi_pad: float = 0.02


    @property
    def storage_options(self) -> dict:
        return dict(anon=True, client_kwargs={"endpoint_url": self.endpoint_url})

    @property
    def is_s3_out(self) -> bool:
        return self.out_url.startswith("s3://")

    @property
    def out_fs_options(self) -> dict:
        if not self.is_s3_out:
            return {}
        if not (self.out_key and self.out_secret):
            raise RuntimeError("Output credentials missing in Config")
        opts: dict = dict(key=self.out_key, secret=self.out_secret)
        if self.out_endpoint:
            opts["client_kwargs"] = {"endpoint_url": self.out_endpoint}
        if self.public:
            opts["s3_additional_kwargs"] = {"ACL": "public-read"}
        return opts


# workers
def patch_botocore() -> None:
    botocore.handlers.VALID_BUCKET = re.compile(r"^[a-zA-Z0-9.\-_:]{1,255}$")


class BotocorePatch(WorkerPlugin):
    def setup(self, worker):
        patch_botocore()


def normalize_scheduler(addr: str) -> str:
    """'10.0.0.5' -> 'tcp://10.0.0.5:8786'; '10.0.0.5:9000' -> 'tcp://10.0.0.5:9000'."""
    if "://" in addr:
        return addr
    if ":" not in addr:
        addr += ":8786"
    return "tcp://" + addr


# helper funcs
def list_tiles(cfg: Config) -> list[str]:
    fs = s3fs.S3FileSystem(**cfg.storage_options)
    urls = sorted(fs.unstrip_protocol(p) for p in fs.ls(f"{cfg.bucket}/{cfg.node}"))
    if cfg.name_contains:
        urls = [u for u in urls if cfg.name_contains in Path(u).name]
        log.info("name filter %r: %d tiles", cfg.name_contains, len(urls))
    return urls


def tile_id(url: str) -> str:
    return Path(url).stem


def _to_years(values) -> np.ndarray:
    values = np.asarray(values)
    if np.issubdtype(values.dtype, np.datetime64):
        return values.astype("datetime64[Y]").astype(int) + 1970
    return values.astype(int)


def ensure_year(cci: xr.Dataset) -> xr.Dataset:
    if "year" in cci.dims:
        return cci
    cci = cci.assign_coords(year=("time", _to_years(cci["time"].values)))
    return cci.swap_dims({"time": "year"}).drop_vars("time")


def open_cci(cfg: Config) -> xr.Dataset:
    cci = ensure_year(xr.open_zarr(cfg.cci_store, chunks={}))
    cci = cci.rio.set_spatial_dims(x_dim=cfg.cci_x, y_dim=cfg.cci_y)
    if cci.rio.crs is None:
        cci = cci.rio.write_crs(cfg.cci_crs)
    return cci


def load_aoi(cfg: Config):
    """Read AOI polygons, reproject to the tile CRS, and return one prepared geometry."""
    gdf = gpd.read_file(cfg.aoi, layer=cfg.aoi_layer, where=cfg.aoi_where, engine="pyogrio")
    if gdf.empty:
        raise SystemExit(f"AOI filter returned no features (where={cfg.aoi_where!r})")
    if gdf.crs is None:
        raise SystemExit("AOI file has no CRS; assign one before use")
    gdf = gdf.to_crs(cfg.tile_crs)
    geom = gdf.geometry
    if cfg.aoi_buffer:
        geom = geom.buffer(cfg.aoi_buffer)
    union = geom.union_all() if hasattr(geom, "union_all") else geom.unary_union
    log.info("AOI: %d features from %s", len(gdf), cfg.aoi)
    return prep(union)


def corner_from_name(url: str):
    """Lower-left corner (lon, lat) parsed from the file name, or None."""
    m = NAME_RE.match(Path(url).name)
    if not m:
        return None
    ew, lon, ns, lat = m.groups()
    return (-float(lon) if ew == "W" else float(lon),
            -float(lat) if ns == "S" else float(lat))


def tile_footprint(cfg: Config, url: str) -> list[float]:
    """Exact bounding box, read from the tile's coordinates (slow path)."""
    patch_botocore()
    with xr.open_dataset(url, storage_options=cfg.storage_options, chunks={},
                         consolidated=False) as ds:
        x, y = ds["x"].values, ds["y"].values
    hx = abs(float(x[1] - x[0])) / 2 if len(x) > 1 else 0.0
    hy = abs(float(y[1] - y[0])) / 2 if len(y) > 1 else 0.0
    return [float(x.min()) - hx, float(y.min()) - hy, float(x.max()) + hx, float(y.max()) + hy]


def filter_tiles(cfg: Config, urls: list[str], sample: int = 3) -> list[str]:
    aoi = load_aoi(cfg)
    corners = {u: corner_from_name(u) for u in urls}
    unparsed = [u for u, c in corners.items() if c is None]
    if unparsed:
        raise SystemExit(f"{len(unparsed)} tile names don't match the corner pattern, "
                         f"e.g. {unparsed[0]}")

    cache = json.loads(FOOTPRINT_CACHE.read_text()) if FOOTPRINT_CACHE.exists() else {}
    probes = urls[:: max(1, len(urls) // sample)][:sample]
    sizes = set()
    for u in probes:
        if u not in cache:
            cache[u] = tile_footprint(cfg, u)
        x0, y0, x1, y1 = cache[u]
        cx, cy = corners[u]
        rx, ry = (x0, y0) if cfg.corner == "ll" else (x0, y1)
        tol = 0.01
        if abs(rx - cx) > tol or abs(ry - cy) > tol:
            raise SystemExit(f"{Path(u).name}: name corner ({cx}, {cy}) != real {cfg.corner} corner "
                             f"({rx}, {ry}); check --corner")
        sizes.add((round(x1 - x0, 2), round(y1 - y0, 2)))

    FOOTPRINT_CACHE.parent.mkdir(exist_ok=True)
    FOOTPRINT_CACHE.write_text(json.dumps(cache))
    if len(sizes) != 1:
        raise SystemExit(f"sampled tiles have different sizes: {sizes}")
    w, h = sizes.pop()
    log.info("tile size %.4f x %.4f deg (verified on %d tiles)", w, h, len(probes))

    def footprint(u):
        cx, cy = corners[u]
        return box(cx, cy, cx + w, cy + h) if cfg.corner == "ll" else box(cx, cy - h, cx + w, cy)

    keep = [u for u in urls if aoi.intersects(footprint(u))]

    log.info("AOI filter: %d of %d tiles intersect", len(keep), len(urls))
    return keep


# drivers
def annual_percentiles(ds: xr.Dataset, quantiles) -> xr.Dataset:
    ds = ds.chunk({"time": -1})
    q = ds.groupby("time.year").quantile(list(quantiles), dim="time", skipna=True)
    out = xr.Dataset()
    for var in ds.data_vars:
        for p in quantiles:
            out[f"{var}_p{int(round(p * 100)):02d}"] = q[var].sel(quantile=p, drop=True)
    return out


def match_to_tile(cfg: Config, store_name: str, years: list, template: xr.DataArray) -> np.ndarray:
    """Runs on a worker: read the tile bbox from the CCI store, reproject per year."""
    patch_botocore()
    cci = open_cci(cfg)
    minx, miny, maxx, maxy = template.rio.bounds()
    p = cfg.pad_deg
    var = cci[store_name].sel(year=years).rio.clip_box(
        minx - p, miny - p, maxx + p, maxy + p, crs=template.rio.crs
    ).load()
    layers = []
    for y in years:
        src = var.sel(year=y, drop=True).rio.set_spatial_dims(cfg.cci_x, cfg.cci_y)
        src = src.rio.write_crs(var.rio.crs)
        matched = src.rio.reproject_match(template, resampling=Resampling.average)
        layers.append(matched.transpose("y", "x").values.astype("float32"))
    return np.stack(layers)


JRC_CODES = ((1, "jrc_natural_pct", "Naturally regenerating forest (%)"),
             (10, "jrc_primary_pct", "Primary forest (%)"),
             (20, "jrc_planted_pct", "Planted or plantation forest (%)"))


def match_jrc_to_tile(cfg: Config, template: xr.DataArray) -> np.ndarray:
    """Return (4, y, x): three class percentages + dominant class (0 = no class passes purity)."""
    minx, miny, maxx, maxy = template.rio.bounds()
    p = cfg.jrc_pad
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
                      CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",
                      GDAL_HTTP_VERSION="1.1"):
        src = rxr.open_rasterio(cfg.jrc_url, chunks=None).squeeze("band", drop=True)
        sub = src.rio.clip_box(minx - p, miny - p, maxx + p, maxy + p,
                               crs=template.rio.crs).load()

    def avg(mask: xr.DataArray) -> np.ndarray:
        out = mask.astype("float32").rio.reproject_match(template, resampling=Resampling.average)
        return out.transpose("y", "x").values.astype("float32")

    fractions = np.stack([avg(sub == code) for code, _, _ in JRC_CODES])
    coverage = avg(xr.ones_like(sub))               # 1 where the JRC raster covers the pixel
    valid = np.isfinite(coverage) & (coverage >= 0.999)

    fractions = np.clip(np.nan_to_num(fractions), 0, 1)
    codes = np.array([c for c, _, _ in JRC_CODES], dtype="float32")
    dominant = np.where(fractions.max(axis=0) >= cfg.jrc_purity,
                        codes[fractions.argmax(axis=0)], 0).astype("float32")

    result = np.concatenate([100 * fractions, dominant[None]]).astype("float32")
    result[:, ~valid] = np.nan
    return result


def match_gedi_to_tile(cfg: Config, template: xr.DataArray) -> np.ndarray:
    """Return (y, x): GEDI L4B mean AGBD (Mg/ha) resampled to the tile grid."""
    minx, miny, maxx, maxy = template.rio.bounds()
    p = cfg.gedi_pad
    with xr.open_dataset(cfg.gedi_path, engine="rasterio", mask_and_scale=True) as ds:
        ds = ds.rename({"band_data": "gedi_mean_biomass"})
        src = ds["gedi_mean_biomass"].squeeze("band", drop=True)
        sub = src.rio.clip_box(minx - p, miny - p, maxx + p, maxy + p,
                               crs=template.rio.crs).load()
    matched = sub.rio.reproject_match(template, resampling=Resampling.nearest)
    return matched.transpose("y", "x").values.astype("float32")


def build_tile(cfg: Config, url: str) -> xr.Dataset:
    ds = xr.open_dataset(url, storage_options=cfg.storage_options, chunks={}, consolidated=False)
    ds = ds[list(cfg.sel_vars)]
    ds["bm_combined"] = ds["bm_wood"] + ds["bm_herb"]

    ds = ds.rio.set_spatial_dims(x_dim="x", y_dim="y")
    if ds.rio.crs is None:
        ds = ds.rio.write_crs(cfg.tile_crs)
    ds = ds.chunk({"y": cfg.chunk, "x": cfg.chunk})
    crs = ds.rio.crs

    out = annual_percentiles(ds, cfg.quantiles)

    cci_years = _to_years(xr.open_zarr(cfg.cci_store, chunks={})["time"].values)
    years = sorted(set(int(y) for y in out["year"].values) & set(int(y) for y in cci_years))
    if not years:
        raise ValueError("no overlapping years between tile and CCI store")
    out = out.sel(year=years)

    ny, nx = ds.sizes["y"], ds.sizes["x"]
    template = xr.DataArray(
        np.zeros((ny, nx), dtype="uint8"),
        dims=("y", "x"),
        coords={"y": ds["y"].values, "x": ds["x"].values},
    ).rio.write_crs(crs).rio.set_spatial_dims(x_dim="x", y_dim="y")

    for out_name, store_name, long_name in cfg.cci_vars:
        arr = da.from_delayed(
            dask.delayed(match_to_tile)(cfg, store_name, years, template),
            shape=(len(years), ny, nx), dtype="float32",
        )
        out[out_name] = (("year", "y", "x"), arr)
        out[out_name].attrs.update(units="Mg/ha", long_name=long_name)

    jrc = da.from_delayed(
        dask.delayed(match_jrc_to_tile)(cfg, template),
        shape=(4, ny, nx), dtype="float32",
    )
    names = [(n, l) for _, n, l in JRC_CODES] + [
        ("jrc_stratum", f"Dominant JRC class (1/10/20) passing {cfg.jrc_purity:.0%} purity; 0 = none")]
    for i, (name, long_name) in enumerate(names):
        out[name] = (("y", "x"), jrc[i])
        out[name].attrs.update(long_name=long_name, reference_year=2020,
                               units="%" if name.endswith("_pct") else "1")

    if max(years) > cfg.hansen_last_year or min(years) < 2001:
        raise ValueError(f"cube years {years} outside Hansen range 2001-{cfg.hansen_last_year}")
    han = da.from_delayed(
        dask.delayed(match_hansen_to_tile)(cfg, template, years),
        shape=(3 + 2 * len(years), ny, nx), dtype="float32",
    )
    n = len(years)
    out["hansen_treecover2000_pct"] = (("y", "x"), han[0])
    out["hansen_forest2000_pct"] = (("y", "x"), han[1])
    out["hansen_loss_prior_pct"] = (("y", "x"), han[2])
    out["hansen_loss_pct"] = (("year", "y", "x"), han[3:3 + n])
    out["hansen_loss_cum_pct"] = (("year", "y", "x"), han[3 + n:])
    src = f"Hansen/UMD/Google/USGS/NASA {cfg.hansen_version}"
    out["hansen_treecover2000_pct"].attrs.update(
        long_name="Mean canopy closure in 2000 over land (Hansen GFC)", units="%", reference_year=2000, source=src)
    out["hansen_forest2000_pct"].attrs.update(
        long_name=f"Forest cover in 2000 (canopy > {cfg.hansen_canopy:.0f} %, land)", units="%", source=src)
    out["hansen_loss_prior_pct"].attrs.update(
        long_name=f"Forest loss 2001-{years[0] - 1} as % of cell area (forest of 2000 only)", units="%", source=src)
    out["hansen_loss_pct"].attrs.update(
        long_name="Forest loss in the given year as % of cell area (forest of 2000, first loss event only)",
        units="%", source=src)
    out["hansen_loss_cum_pct"].attrs.update(
        long_name="Cumulative forest loss 2001 to the given year (inclusive) as % of cell area, forest of 2000 only",
        units="%", source=src)

    out["gedi_mean_biomass"] = (("y", "x"), match_gedi_to_tile(cfg, template))
    out["gedi_mean_biomass"].attrs.update(
        long_name="GEDI L4B mean aboveground biomass density, 1 km, mission weeks 19-223 (V2.1)",
        units="Mg/ha", source="NASA GEDI L4B Gridded Biomass V2.1", native_resolution_m=1000)

    out = out.astype({v: "float32" for v in out.data_vars})
    out = out.chunk({"year": -1, "y": -1, "x": -1})
    out = out.rio.write_crs(crs)
    out.attrs.update(
        source_tile=url, cci_store=cfg.cci_store, quantiles=list(cfg.quantiles),
        created=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    )
    for v in out.variables.values():
        v.encoding = {}
    return out


def hansen_tile_names(bounds) -> list[str]:
    """Names of all 10-degree Hansen tiles intersecting (minx, miny, maxx, maxy)."""
    minx, miny, maxx, maxy = bounds
    eps = 1e-9
    lons = range(int(np.floor(minx / 10)), int(np.floor((maxx - eps) / 10)) + 1)
    tops = range(int(np.ceil((miny + eps) / 10)), int(np.ceil(maxy / 10)) + 1)
    names = []
    for t in tops:
        for l in lons:
            lat = f"{abs(t * 10):02d}{'N' if t >= 0 else 'S'}"
            lon = f"{abs(l * 10):03d}{'E' if l >= 0 else 'W'}"
            names.append(f"{lat}_{lon}")
    return names


def _read_hansen(cfg: Config, layer: str, bounds):
    """Mosaic one Hansen layer over `bounds`; returns (array, transform) or None."""
    from rasterio.merge import merge
    srcs = []
    try:
        for name in hansen_tile_names(bounds):
            url = f"{cfg.hansen_base}/{cfg.hansen_version}/Hansen_{cfg.hansen_version}_{layer}_{name}.tif"
            try:
                srcs.append(rasterio.open(url))
            except rasterio.errors.RasterioIOError as e:
                log.warning("Hansen tile %s/%s unavailable: %s", layer, name, e)
                continue
        if not srcs:
            return None
        arr, tf = merge(srcs, bounds=bounds, nodata=0, indexes=[1])
        return arr[0], tf
    finally:
        for s in srcs:
            s.close()


def match_hansen_to_tile(cfg: Config, template: xr.DataArray, years: list) -> np.ndarray:
    """Return (3 + len(years), y, x), all in %:
    [0] mean tree cover 2000, [1] forest 2000, [2] loss before years[0], [3:] loss per year."""
    minx, miny, maxx, maxy = template.rio.bounds()
    p = cfg.hansen_pad
    bounds = (minx - p, miny - p, maxx + p, maxy + p)
    ny, nx = template.shape
    out = np.full((3 + 2 * len(years), ny, nx), np.nan, dtype="float32")

    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
                      CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",
                      GDAL_HTTP_VERSION="1.1"):
        layers = {n: _read_hansen(cfg, n, bounds) for n in ("treecover2000", "lossyear", "datamask")}
    if any(v is None for v in layers.values()):
        return out
    tc, tf = layers["treecover2000"]
    ly, _ = layers["lossyear"]
    dm, _ = layers["datamask"]

    h, w = tc.shape
    xs = tf.c + (np.arange(w) + 0.5) * tf.a
    ys = tf.f + (np.arange(h) + 0.5) * tf.e

    def avg(a: np.ndarray) -> np.ndarray:
        da_ = xr.DataArray(a.astype("float32"), dims=("y", "x"), coords={"y": ys, "x": xs})
        da_ = da_.rio.write_crs("EPSG:4326").rio.set_spatial_dims(x_dim="x", y_dim="y")
        m = da_.rio.reproject_match(template, resampling=Resampling.average)
        return np.nan_to_num(m.transpose("y", "x").values.astype("float32"))

    land = dm == 1
    forest = (tc > cfg.hansen_canopy) & land
    land_frac = avg(land)
    with np.errstate(invalid="ignore", divide="ignore"):
        out[0] = np.where(land_frac > 0, avg(np.where(land, tc, 0)) / land_frac, np.nan)
    out[1] = 100 * avg(forest)
    out[2] = 100 * avg(forest & (ly >= 1) & (ly < years[0] - 2000))
    for i, y in enumerate(years):
        out[3 + i] = 100 * avg(forest & (ly == y - 2000))
        out[3 + len(years) + i] = 100 * avg(forest & (ly >= 1) & (ly <= y - 2000))
    return out


# writer
def make_encoding(cfg: Config, ds: xr.Dataset) -> dict:
    codec = BloscCodec(cname="zstd", clevel=cfg.clevel, shuffle="bitshuffle")
    enc = {}
    for name, v in ds.data_vars.items():
        if v.ndim == 3:
            ny, nx = v.shape[1:]
            enc[name] = dict(chunks=(1, ny, nx), shards=(v.shape[0], ny, nx),
                             compressors=[codec])
        else:
            enc[name] = dict(chunks=v.shape, compressors=[codec])
    return enc


def out_fs(cfg: Config):
    return fsspec.filesystem("s3" if cfg.is_s3_out else "file", **cfg.out_fs_options)


def tile_path(cfg: Config, tid: str) -> str:
    return f"{cfg.out_url.rstrip('/')}/{tid}.zarr"


def is_done(cfg: Config, tid: str) -> bool:
    return out_fs(cfg).exists(f"{tile_path(cfg, tid)}/.done")


def _finalize(_write_result, cfg, path, expected):
    import time
    import s3fs
    import xarray as xr
    import zarr

    opts = cfg.out_fs_options

    g = zarr.open_group(path, mode="r+", zarr_format=3,
                        use_consolidated=False, storage_options=opts)
    zarr.consolidate_metadata(g.store, zarr_format=3)

    ds = xr.open_zarr(path, zarr_format=3, consolidated=True, storage_options=opts)
    if len(ds.data_vars) != expected:
        raise RuntimeError(f"{path}: {len(ds.data_vars)} variables, expected {expected}")

    fs = s3fs.S3FileSystem(**opts)
    fs.pipe(f"{path}/.done", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()).encode())
    return path


def write_tile(cfg: Config, tid: str, tile: xr.Dataset):
    path = tile_path(cfg, tid)
    fs = out_fs(cfg)
    # partially finished runs are removed
    if fs.exists(path):
        fs.rm(path, recursive=True)
    write = tile.to_zarr(
        fs.get_mapper(path), mode="w", compute=False, consolidated=False,
        zarr_format=3, encoding=make_encoding(cfg, tile),
    )
    return dask.delayed(_finalize)(write, cfg, path, len(tile.data_vars))


def record(manifest: Path, **row) -> None:
    with manifest.open("a") as f:
        f.write(json.dumps(row) + "\n")


# drivers
def run(cfg: Config, args) -> int:
    patch_botocore()
    Path("logs").mkdir(exist_ok=True)
    manifest = Path("logs") / "manifest.jsonl"

    urls = list_tiles(cfg)
    if cfg.aoi:
        urls = filter_tiles(cfg, urls)
    if args.limit:
        urls = urls[: args.limit]

    if args.list_only:
        print("\n".join(urls))
        return 0

    todo = [(tile_id(u), u) for u in urls if args.overwrite or not is_done(cfg, tile_id(u))]

    log.info("%d tiles found, %d to process", len(urls), len(todo))
    if not todo:
        return 0

    if args.scheduler:
        client = Client(normalize_scheduler(args.scheduler))
    else:
        client = Client(LocalCluster(n_workers=args.workers, threads_per_worker=args.threads,
                                     memory_limit=args.memory_limit))
    client.register_plugin(BotocorePatch())
    log.info("scheduler: %s | dashboard: %s | workers: %d",
             client.scheduler.address, client.dashboard_link, len(client.scheduler_info()["workers"]))

    pending = iter(todo)
    meta: dict = {}
    ac = as_completed([])
    n_ok = n_fail = 0

    def submit_until_full() -> None:
        nonlocal n_fail
        while len(meta) < cfg.max_inflight:
            try:
                tid, url = next(pending)
            except StopIteration:
                return
            try:
                fut = client.compute(write_tile(cfg, tid, build_tile(cfg, url)), retries=cfg.retries)
            except Exception as exc:
                log.error("tile %s: setup failed: %s", tid, exc)
                record(manifest, tile=tid, status="failed", stage="setup", error=repr(exc))
                n_fail += 1
                continue
            meta[fut.key] = (tid, time.time())
            ac.add(fut)
            log.info("tile %s: submitted", tid)

    submit_until_full()
    for fut in ac:
        tid, t0 = meta.pop(fut.key)
        try:
            fut.result()
            n_ok += 1
            record(manifest, tile=tid, status="ok", seconds=round(time.time() - t0, 1))
            log.info("tile %s: done in %.0fs", tid, time.time() - t0)
        except Exception as exc:
            n_fail += 1
            record(manifest, tile=tid, status="failed", stage="compute", error=repr(exc))
            log.error("tile %s: failed: %s", tid, exc)
        finally:
            fut.release()
        submit_until_full()

    client.close()
    log.info("finished: %d ok, %d failed (see %s)", n_ok, n_fail, manifest)
    return 1 if n_fail else 0


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out-url", default=Config.out_url, help="local dir or s3://bucket/prefix")
    p.add_argument("--out-endpoint", help="S3 endpoint URL of the output bucket")
    p.add_argument("--private", action="store_true", help="do not set public-read ACL")
    p.add_argument("--clevel", type=int, default=Config.clevel, choices=range(1, 10))
    p.add_argument("--scheduler", help="Dask scheduler IP, IP:port or tcp://IP:port")
    p.add_argument("--workers", type=int, default=4, help="local cluster only")
    p.add_argument("--threads", type=int, default=2, help="local cluster only")
    p.add_argument("--memory-limit", default="auto", help="local cluster only")
    p.add_argument("--max-inflight", type=int, default=Config.max_inflight)
    p.add_argument("--limit", type=int, help="process only the first N tiles")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("-v", "--verbose", action="store_true")
    p.add_argument("--aoi", help="GeoPackage (or other OGR file) with areas of interest")
    p.add_argument("--aoi-layer", help="layer name (default: first layer)")
    p.add_argument("--aoi-where", help="OGR attribute filter, e.g. \"name IN ('A','B')\"")
    p.add_argument("--aoi-buffer", type=float, default=0.0, help="buffer in degrees")
    p.add_argument("--list-only", action="store_true", help="print selected tiles and exit")
    p.add_argument("--node", default=Config.node, help="input prefix inside the bucket")
    p.add_argument("--name-contains", help="only tiles whose file name contains this string, e.g. S211")
    p.add_argument("--corner", choices=["ll", "ul"], default="ll",
                   help="corner that the tile name refers to (lower-left or upper-left)")

    return p.parse_args(argv)


if __name__ == "__main__":
    args = parse_args()

    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")

    key = os.environ.get("S4F_OUT_KEY") or os.environ.get("AWS_ACCESS_KEY_ID")
    secret = os.environ.get("S4F_OUT_SECRET") or os.environ.get("AWS_SECRET_ACCESS_KEY")
    if args.out_url.startswith("s3://") and not args.list_only and not (key and secret):
        sys.exit("Set S4F_OUT_KEY and S4F_OUT_SECRET to write to S3.")

    cfg = Config(node=args.node, name_contains=args.name_contains, corner=args.corner,
                 out_url=args.out_url, out_endpoint=args.out_endpoint,
                 public=not args.private, clevel=args.clevel,
                 max_inflight=args.max_inflight,
                 aoi=args.aoi, aoi_layer=args.aoi_layer,
                 aoi_where=args.aoi_where, aoi_buffer=args.aoi_buffer,
                 out_key=key, out_secret=secret)

    sys.exit(run(cfg, args))
