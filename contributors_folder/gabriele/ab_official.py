"""Read the public harmonized Terramazon Zarr tiles as a lazy common grid."""

import math
from concurrent.futures import ThreadPoolExecutor
from time import sleep
from urllib.parse import urlsplit

import dask.array as da
import numpy as np
import requests
import shapely
import xarray as xr
from pyproj import CRS

CATALOG = "https://s3.zih.tu-dresden.de/erscube:demo/earthcode-hackathon/Amazon/tile_links.txt"
# Calendar verified in the underlying Sense4Fire time coordinates for all 53 Amazon catalog tiles.
SENSE_PERIODS = {
    year: {"start": f"{year}-01-10", "end": f"{year}-12-31", "dates": 36, "status": "full calendar year"}
    for year in range(2015, 2021)
}
SENSE_PERIODS[2021] = {
    "start": "2021-01-10", "end": "2021-10-20", "dates": 29, "status": "partial year"
}


def open_official_cube(aoi, variables, *, catalog=CATALOG, workers=6, load_year=None):
    """Build a mosaic with optional single-year reads as each tile opens."""
    from aiohttp import ClientResponseError
    from fsspec.implementations.http import HTTPFileSystem
    from zarr import __version__ as zarr_version

    if int(zarr_version.split(".")[0]) < 3:
        raise RuntimeError("The official Zarr v3 input requires a Python kernel with Zarr-Python 3.")
    from zarr.core.sync import sync
    from zarr.storage import FsspecStore

    listing = requests.get(catalog, timeout=(6, 30))
    listing.raise_for_status()
    urls = list(dict.fromkeys(listing.text.split()))
    base = urlsplit(catalog)
    prefix = base.path.rsplit("/", 1)[0] + "/"
    if not urls or any(
        item.scheme != "https" or item.netloc != base.netloc or not item.path.startswith(prefix)
        or not item.path.endswith(".zarr") or item.query or item.fragment
        for item in map(urlsplit, urls)
    ):
        raise ValueError(f"Expected HTTPS tile paths under the catalog directory {prefix}")

    geographic = aoi.to_crs(4326)
    bounds = geographic.bounds.to_numpy()
    filesystem = HTTPFileSystem(asynchronous=True, skip_instance_cache=True)

    def close():
        session = filesystem._session
        if session is not None and not session.closed:
            sync(session.close())

    def open_tile(url):
        store = FsspecStore(filesystem, path=url, read_only=True)
        # An in-place tile publication can briefly leave the root unconsolidated.
        for delay in (0, 3, 6, 12, 20, 25, 30, 30):
            if delay:
                sleep(delay)
            try:
                tile = xr.open_zarr(store, consolidated=True, zarr_format=3, decode_coords=False, chunks={})
                if load_year is None:
                    return tile
                tile = tile.sel(year=[load_year])
                xx, yy = tile.x.values, tile.y.values
                if ((xx.max() >= bounds[:, 0]) & (yy.max() >= bounds[:, 1])
                        & (xx.min() <= bounds[:, 2]) & (yy.min() <= bounds[:, 3])).any():
                    selected = tile[list(variables)].load(scheduler="synchronous")
                    tile = tile.assign({name: selected[name] for name in variables})
                return tile
            except ValueError as error:
                if "Consolidated metadata requested" not in str(error):
                    raise
                latest_error = error
            except ClientResponseError as error:
                if error.status not in {403, 404, 429, 502, 503, 504}:
                    raise
                latest_error = error
            except FileNotFoundError as error:
                latest_error = error
        raise RuntimeError(f"Could not read the public tile {url}") from latest_error

    try:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            datasets = list(pool.map(open_tile, urls))
        geometries = list(geographic.geometry)
        center_counts = np.zeros(len(geometries), dtype="int64")
        tile_counts = np.zeros_like(center_counts)
        first = datasets[0]
        nx, ny = first.sizes["x"], first.sizes["y"]
        dx, dy = float(np.median(np.diff(first.x))), float(-np.median(np.diff(first.y)))
        origin_x, origin_y = float(first.x[0]), float(first.y[0])
        if dx <= 0 or dy <= 0:
            raise ValueError("Expected increasing longitude and decreasing latitude")
        width, height = nx * dx, ny * dy
        tiles, selected_urls = {}, []
        reference = None
        for url, tile in zip(urls, datasets):
            xx, yy = tile.x.values, tile.y.values
            candidates = np.flatnonzero(
                (xx.max() >= bounds[:, 0]) & (yy.max() >= bounds[:, 1])
                & (xx.min() <= bounds[:, 2]) & (yy.min() <= bounds[:, 3])
            )
            if not candidates.size:
                continue
            hits = np.asarray([
                shapely.intersects_xy(geometries[index], xx[None, :], yy[:, None]).sum()
                for index in candidates
            ])
            if not hits.any():
                continue
            center_counts[candidates] += hits
            tile_counts[candidates] += hits > 0
            if CRS.from_cf(tile.spatial_ref.attrs).to_epsg() != 4326:
                raise ValueError(f"Unexpected tile CRS in {url}")
            row = round((origin_y - yy[0]) / height)
            col = round((xx[0] - origin_x) / width)
            if ((row, col) in tiles or len(xx) != nx or len(yy) != ny
                    or not np.allclose(xx, origin_x + dx * (col * nx + np.arange(nx)), rtol=0, atol=1e-8)
                    or not np.allclose(yy, origin_y - dy * (row * ny + np.arange(ny)), rtol=0, atol=1e-8)):
                raise ValueError(f"Tile cannot be placed at a unique position on the common grid: {url}")
            tile = tile[list(variables)]
            for name in variables:
                if tile[name].dims != ("year", "y", "x"):
                    raise ValueError(f"Unexpected dimensions for {name} in {url}")
                if reference is not None and tile[name].attrs.get("units") != reference[name].attrs.get("units"):
                    raise ValueError(f"Units for {name} differ across official tiles")
            if reference is not None and not np.array_equal(tile.year, reference.year):
                raise ValueError(f"Year coordinates differ across official tiles: {url}")
            reference = tile if reference is None else reference
            tiles[(row, col)] = tile
            selected_urls.append(url)

        if reference is None:
            raise ValueError("No catalog tile contains cell centers in the AOI")
        west, south, east, north = geographic.iloc[center_counts > 0].total_bounds
        rows = range(math.floor((origin_y - north) / height), math.floor((origin_y - south) / height) + 1)
        cols = range(math.floor((west - origin_x) / width), math.floor((east - origin_x) / width) + 1)
        coords = {
            "year": reference.year.values,
            "y": origin_y - dy * np.arange(rows.start * ny, rows.stop * ny),
            "x": origin_x + dx * np.arange(cols.start * nx, cols.stop * nx),
        }
        missing = da.full((reference.sizes["year"], ny, nx), np.nan, chunks=(1, ny, nx), dtype="float32")
        data = {
            name: (("year", "y", "x"), da.block([
                [tiles[(row, col)][name].data if (row, col) in tiles else missing for col in cols] for row in rows
            ]), {key: value for key, value in reference[name].attrs.items() if key != "coordinates"})
            for name in variables
        }
        cube = xr.Dataset(data, coords=coords, attrs={
            "crs": "EPSG:4326",
            "title": "Terramazon harmonized ESA CCI v7.0 and Sense4Fire TUD-S4F-v02-F51",
        })
        cube.set_close(close)
        return cube, {"catalog_url": catalog, "catalog_tile_count": len(urls), "aoi_tile_urls": selected_urls,
                      "grid_spacing_degrees": {"x": dx, "y": dy},
                      "catalog_centers_by_feature": center_counts.tolist(),
                      "catalog_tiles_by_feature": tile_counts.tolist()}
    except BaseException:
        close()
        raise
