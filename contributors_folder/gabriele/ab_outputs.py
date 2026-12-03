"""Bounded map previews, Bland–Altman figure and reproducible exports."""

import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.colors import BoundaryNorm, ListedColormap, TwoSlopeNorm
from matplotlib.patches import Patch
from pyproj import CRS

from ab_analysis import UNIT_LABEL, UNIT_SUFFIX


TEMP_COLORS = ["#356ca5", "#47866e", "#c2553c"]
INK = "#263b47"
MUTED = "#536773"


def pick_scene(dataset, comparison, time=None):
    """Select one percentile/pool and exact time label for a visual preview."""
    scene = dataset.sel(comparison=comparison)
    if "time" in scene.dims:
        scene = scene.isel(time=-1) if time is None else scene.sel(time=time)
    return scene


def map_preview(maps, comparison, time=None, *, max_axis=500):
    if max_axis < 2:
        raise ValueError("max_axis must be at least 2")
    scene = pick_scene(maps, comparison, time)
    fields = ["cci_agb", "sense_agb", "signed_difference", "absolute_difference"]
    if "within_tolerance" in scene:
        fields.append("within_tolerance")
    steps = {dim: math.ceil(scene.sizes[dim] / max_axis) for dim in ("y", "x")}
    slices = {dim: slice(None, None, step) for dim, step in steps.items()}
    return scene[fields].isel(slices).compute(), steps


def _scene_label(scene, aoi_id):
    time_label = "Static"
    if "time" in scene.coords:
        value = scene.time.values
        time_label = np.datetime_as_string(value, unit="D") if value.dtype.kind == "M" else str(value.item())
    if time_label == "2021" and 2021 in scene.attrs.get("partial_years", []):
        time_label += " (partial year)"
    return f"{aoi_id}   |   {time_label}   |   {scene.comparison.item()}"


def _axes(axis, aoi, grid_crs):
    aoi.boundary.plot(ax=axis, color=INK, linewidth=.75, zorder=5)
    west, south, east, north = aoi.total_bounds
    px, py = (east - west) * .025, (north - south) * .025
    axis.set(xlim=(west - px, east + px), ylim=(south - py, north + py), facecolor="#e8edf0")
    if grid_crs.is_geographic:
        axis.set(xlabel="Longitude (°)", ylabel="Latitude (°)")
        axis.set_aspect(1 / np.cos(np.deg2rad((south + north) / 2)))
    else:
        unit = grid_crs.axis_info[0].unit_name
        axis.set(xlabel=f"X ({unit})", ylabel=f"Y ({unit})")
        axis.set_aspect("equal")
        axis.ticklabel_format(useOffset=False)
    axis.tick_params(labelsize=8, labelcolor=MUTED)


def _finite_max(*values):
    finite = [array.values[np.isfinite(array.values)] for array in values]
    return max(1e-6, *(float(np.max(array)) if array.size else 0 for array in finite))


def _save(fig, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, facecolor="white", dpi=155, bbox_inches="tight")
    plt.close(fig)
    return path


def plot_biomass_maps(preview, aoi, *, aoi_id, demo, steps, path):
    crs = CRS.from_wkt(preview.attrs["crs_wkt"])
    fig = plt.figure(figsize=(7.8, 8.3), layout="constrained")
    grid = fig.add_gridspec(3, 3, width_ratios=(1, 1, .06), height_ratios=(1, 1, .05))
    axes = [fig.add_subplot(grid[row, col]) for row in range(2) for col in range(2)]
    fig.suptitle(f"{'SYNTHETIC DEMO  ·  ' if demo else ''}A/B biomass comparison\n"
                 f"{_scene_label(preview, aoi_id)}", color=INK, fontsize=14, fontweight="bold")
    units = UNIT_LABEL[preview.attrs.get("biomass_units", "Mg ha-1")]
    bm_max = _finite_max(preview.cci_agb, preview.sense_agb)
    delta = _finite_max(preview.absolute_difference)
    specs = [
        ("cci_agb", "A · ESA CCI", {"cmap": "viridis", "vmin": 0, "vmax": bm_max}),
        ("sense_agb", "B · Sense4Fire", {"cmap": "viridis", "vmin": 0, "vmax": bm_max}),
        ("signed_difference", "Signed difference · A − B",
         {"cmap": "RdBu_r", "norm": TwoSlopeNorm(vmin=-delta, vcenter=0, vmax=delta)}),
        ("absolute_difference", "Absolute difference · |A − B|", {"cmap": "magma", "vmin": 0, "vmax": delta}),
    ]
    artists = []
    for axis, (variable, title, colors) in zip(axes, specs):
        image = axis.pcolormesh(preview.x, preview.y, preview[variable], shading="nearest", **colors)
        _axes(axis, aoi, crs)
        axis.set_title(title, fontsize=10, color=INK, fontweight="bold")
        artists.append(image)
    fig.colorbar(artists[1], cax=fig.add_subplot(grid[0, 2]), label=f"Biomass ({units})")
    for col, artist in enumerate(artists[2:]):
        fig.colorbar(artist, cax=fig.add_subplot(grid[2, col]), orientation="horizontal", label=f"Difference ({units})")
    if max(steps.values()) > 1:
        fig.supxlabel(f"Preview stride (cells) · x={steps['x']}, y={steps['y']}", fontsize=8, color=MUTED)
    return _save(fig, path)


def plot_agreement(preview, aoi, *, aoi_id, demo, steps, path):
    if "within_tolerance" not in preview:
        raise ValueError("Provide a tolerance to create the agreement map")
    crs = CRS.from_wkt(preview.attrs["crs_wkt"])
    fig, axis = plt.subplots(figsize=(6.1, 6), layout="constrained")
    label = "SYNTHETIC DEMO  ·  " if demo else ""
    fig.suptitle(f"{label}Agreement by cell\n{_scene_label(preview, aoi_id)}",
                 fontsize=13, fontweight="bold", color=INK)
    units = preview.attrs.get("biomass_units", "Mg ha-1")
    tolerance = preview.attrs[f"agreement_tolerance_{UNIT_SUFFIX[units]}"]
    status = np.sign(preview.signed_difference).where(preview.within_tolerance == 0, 0)
    status = status.where(preview.within_tolerance.notnull())
    axis.pcolormesh(preview.x, preview.y, status, shading="nearest", cmap=ListedColormap(TEMP_COLORS),
                    norm=BoundaryNorm([-1.5, -.5, .5, 1.5], 3))
    _axes(axis, aoi, crs)
    labels = [f"A − B < −{tolerance:g}", f"|A − B| ≤ {tolerance:g}", f"A − B > {tolerance:g}"]
    handles = [Patch(color=color, label=text) for color, text in zip(TEMP_COLORS, labels)]
    handles.append(Patch(color="#e8edf0", label="Outside paired coverage"))
    axis.legend(handles=handles, loc="upper left", bbox_to_anchor=(1, 1), frameon=False,
                fontsize=8, title=f"Tolerance ({UNIT_LABEL[units]})", title_fontsize=9)
    if max(steps.values()) > 1:
        fig.supxlabel(f"Preview stride (cells) · x={steps['x']}, y={steps['y']}", fontsize=8, color=MUTED)
    return _save(fig, path)


def plot_bland_altman(sample, comparison, time=None, *, aoi_id, demo, path):
    scene = pick_scene(sample, comparison, time)
    d, mean = scene.signed_difference.values, scene.pair_mean.values
    valid = np.isfinite(d) & np.isfinite(mean)
    d, mean = d[valid], mean[valid]
    fig, axis = plt.subplots(figsize=(7.8, 4.7), layout="constrained")
    label = "SYNTHETIC DEMO  ·  " if demo else ""
    fig.suptitle(f"{label}Bland–Altman\n{_scene_label(scene, aoi_id)}", fontsize=14,
                 color=INK, fontweight="bold")
    axis.axhline(0, color="#a6b0b8", linewidth=.8)
    if d.size:
        q025, q975 = np.quantile(d, [.025, .975])
        axis.scatter(mean, d, s=7, alpha=.28, color="#356ca5", linewidths=0, rasterized=True)
        axis.axhline(d.mean(), color="#c2553c", linewidth=1.0, label=f"Sample mean · {d.mean():.1f}")
        axis.axhline(q025, color="#47866e", linestyle="--", linewidth=1,
                     label=f"2.5th and 97.5th percentiles · {q025:.1f} / {q975:.1f}")
        axis.axhline(q975, color="#47866e", linestyle="--", linewidth=1)
        axis.legend(frameon=False, loc="best", fontsize=8)
    else:
        axis.text(.5, .5, "No valid pairs", ha="center", va="center", transform=axis.transAxes, color=MUTED)
    units = UNIT_LABEL[scene.attrs.get("biomass_units", "Mg ha-1")]
    axis.set(xlabel=f"Mean of the two products ({units})", ylabel=f"CCI − Sense4Fire ({units})",
             title=f"{d.size:,} paired cells")
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(alpha=.22)
    return _save(fig, path)


def _zarr_dataset(maps, spatial_chunk):
    crs = CRS.from_wkt(maps.attrs["crs_wkt"])
    out = maps.drop_encoding().assign(spatial_ref=xr.DataArray(np.int32(0), attrs=crs.to_cf()))
    for name in out.data_vars:
        if {"y", "x"}.issubset(out[name].dims):
            out[name].attrs = {**out[name].attrs, "grid_mapping": "spatial_ref"}
    for dim, axis, standard_name in [
        ("x", "X", "longitude" if crs.is_geographic else "projection_x_coordinate"),
        ("y", "Y", "latitude" if crs.is_geographic else "projection_y_coordinate"),
    ]:
        out[dim].attrs = {**out[dim].attrs, "axis": axis, "standard_name": standard_name}
        if crs.is_geographic:
            out[dim].attrs["units"] = "degrees_east" if dim == "x" else "degrees_north"
        elif crs.axis_info[0].unit_conversion_factor == 1:
            out[dim].attrs["units"] = "m"
    return out.chunk({dim: spatial_chunk if dim in ("y", "x") else 1 for dim in out.dims})


def write_results(directory, maps, table, provenance, *, write_zarr=False, spatial_chunk=512):
    """Write the summaries and, when selected, full-resolution fields and masks."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    expected = ["ab_scorecard.csv", "ab_run_metadata.json"]
    with TemporaryDirectory(dir=directory, prefix=".ab-build-") as stage:
        stage = Path(stage)
        table.to_csv(stage / expected[0], index=False)
        (stage / expected[1]).write_text(json.dumps(provenance, indent=2, ensure_ascii=False, default=str) + "\n",
                                         encoding="utf-8")
        if write_zarr:
            name = "ab_maps.zarr"
            out = _zarr_dataset(maps, spatial_chunk)
            out.to_zarr(stage / name, mode="w", zarr_format=2, consolidated=True)
            with xr.open_zarr(stage / name, consolidated=True) as saved:
                if saved.sizes != out.sizes or saved.attrs.get("sign_convention") != "CCI minus Sense4Fire":
                    raise ValueError("Map Zarr round trip failed for the grid or metadata")
                sample = {dim: slice(maps.sizes[dim] // 2, maps.sizes[dim] // 2 + 3) for dim in ("x", "y")}
                sample["comparison"] = 0
                if "time" in maps.dims:
                    sample["time"] = 0
                np.testing.assert_allclose(saved.signed_difference.isel(sample),
                                           maps.signed_difference.isel(sample), equal_nan=True)
            destination = directory / name
            if destination.exists():
                backup = stage / "old_maps.zarr"
                destination.replace(backup)
                try:
                    (stage / name).replace(destination)
                except OSError:
                    backup.replace(destination)
                    raise
            else:
                (stage / name).replace(destination)
        for name in expected:
            (stage / name).replace(directory / name)
    return [directory / name for name in [*expected, *(["ab_maps.zarr"] if write_zarr else [])]]
