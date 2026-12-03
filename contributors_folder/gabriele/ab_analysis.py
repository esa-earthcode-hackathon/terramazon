"""Descriptive paired differences on the Terramazon common grid."""

import numpy as np
import xarray as xr


SPATIAL = ("y", "x")
UNIT_SUFFIX = {"Mg ha-1": "mg_ha", "kg m-2": "kg_m2"}
UNIT_LABEL = {"Mg ha-1": "Mg/ha", "kg m-2": "kg/m²"}


def _encoded(array, long_name, units=None):
    array.attrs = {"long_name": long_name}
    if units is not None:
        array.attrs["units"] = units
    return array


def pair_maps(inputs, *, tolerance=None, relative_min=1.0):
    """Create lazy difference maps and masks. The signed difference is CCI minus Sense4Fire."""
    units = inputs.attrs.get("biomass_units", "Mg ha-1")
    suffix = UNIT_SUFFIX[units]
    if tolerance is not None and (not np.isfinite(tolerance) or tolerance < 0):
        raise ValueError("tolerance must be a non-negative finite value in the analysis units")
    if not np.isfinite(relative_min) or relative_min < 0:
        raise ValueError("relative_min must be a non-negative finite biomass sum in the analysis units")
    if inputs.aoi_mask.dims != SPATIAL or inputs.aoi_mask.dtype.kind != "b":
        raise ValueError("Expected the boolean (y, x) AOI mask from prepare_inputs")
    a, b = inputs.cci_agb, inputs.sense_agb
    if "comparison" in a.dims or set(b.dims) != {*a.dims, "comparison"} or not set(SPATIAL).issubset(a.dims):
        raise ValueError("Expected one CCI field and labelled Sense4Fire fields with matching spatial and temporal dimensions")
    xr.align(a, b, inputs.aoi_mask, join="exact", copy=False)

    a_valid = np.isfinite(a) & (a >= 0) & inputs.aoi_mask
    b_valid = np.isfinite(b) & (b >= 0) & inputs.aoi_mask
    paired = b_valid & a_valid
    a, b = a.where(a_valid), b.where(b_valid)
    difference = (a - b).where(paired)
    absolute = abs(difference)
    biomass_sum = (a + b).where(paired)
    denominator = biomass_sum.where((biomass_sum > 0) & (biomass_sum >= relative_min))
    relative = xr.where(biomass_sum == 0, 0.0, 200 * difference / denominator).where(paired)

    out = xr.Dataset(
        {
            "aoi_mask": inputs.aoi_mask,
            "cci_valid": _encoded(a_valid, "Finite non-negative CCI within AOI"),
            "sense_valid": _encoded(b_valid, "Finite non-negative Sense4Fire within AOI"),
            "paired_valid": _encoded(paired, "Valid values in both products within AOI"),
            "cci_agb": a,
            "sense_agb": b,
            "signed_difference": _encoded(difference, "CCI minus Sense4Fire", units),
            "absolute_difference": _encoded(absolute, "Absolute CCI–Sense4Fire difference", units),
            "relative_difference_pct": _encoded(relative, "Signed symmetric difference relative to pair mean", "%"),
            "pair_mean": _encoded(biomass_sum / 2, "Mean of the two product estimates", units),
        },
        attrs={**inputs.attrs, "sign_convention": "CCI minus Sense4Fire",
               f"relative_min_sum_{suffix}": float(relative_min),
               "relative_zero_policy": "Two valid zeros give 0%. Exclude small positive sums below the cutoff."},
    )
    if tolerance is not None:
        out["within_tolerance"] = _encoded(
            (absolute <= tolerance).astype("float32").where(paired),
            "Within configured absolute difference tolerance (1 yes, 0 no, missing outside common support)", "1",
        )
        out.attrs[f"agreement_tolerance_{suffix}"] = float(tolerance)
    if "cci_agb_sd" in inputs:
        sd = inputs.cci_agb_sd
        out["cci_agb_sd"] = _encoded(sd.where(a_valid & np.isfinite(sd) & (sd >= 0)),
                                    "CCI source standard deviation, retained separately", units)
    if "cell_area_m2" in inputs:
        out["cell_area_m2"] = inputs.cell_area_m2
    return out.transpose("comparison", ..., "y", "x")


def relative_to_cci(maps):
    """Return 100 * (Sense4Fire - CCI) / CCI for valid pairs with positive CCI."""
    cci = maps.cci_agb.astype("float64")
    sense = maps.sense_agb.astype("float64")
    eligible = maps.paired_valid & (cci > 0)
    return _encoded(100 * (sense - cci) / cci.where(eligible),
                    "Sense4Fire minus CCI as a percentage of CCI", "%")


def _ratio(numerator, denominator):
    """Leave ratios missing where the denominator is zero."""
    return numerator / denominator.where(denominator > 0)


def _weighted_sum(values, weights):
    return (values.fillna(0) * weights).sum(SPATIAL)


def scorecard(maps):
    """Compute lazy additive summaries per comparison and time on paired support."""
    units = maps.attrs.get("biomass_units", "Mg ha-1")
    suffix = UNIT_SUFFIX[units]
    domain = maps.aoi_mask
    paired = maps.paired_valid
    weights = xr.ones_like(domain, dtype="float64")
    area_weighted = "cell_area_m2" in maps
    if area_weighted:
        area = maps.cell_area_m2.astype("float64")
        good = np.isfinite(area) & (area > 0)
        invalid_area = (domain & ~good).sum(SPATIAL)
        weights = area.where(good, 0)
    domain_weights = weights.where(domain, 0)
    paired_weights = weights.where(paired, 0)
    weight_sum = paired_weights.sum(SPATIAL)
    a = maps.cci_agb.astype("float64")
    b = maps.sense_agb.astype("float64")
    d = maps.signed_difference.astype("float64")
    rel = maps.relative_difference_pct.astype("float64")
    rel_weights = weights.where(rel.notnull(), 0)
    n_domain = domain.sum(SPATIAL)
    n_a = maps.cci_valid.sum(SPATIAL)
    n_b = maps.sense_valid.sum(SPATIAL)
    n_paired = paired.sum(SPATIAL)
    a_mean = _ratio(_weighted_sum(a, paired_weights), weight_sum)
    b_mean = _ratio(_weighted_sum(b, paired_weights), weight_sum)
    # Centred moments keep the agreement coefficients stable for large mean values.
    a_residual, b_residual = a - a_mean, b - b_mean
    a_var = _ratio(_weighted_sum(a_residual ** 2, paired_weights), weight_sum)
    b_var = _ratio(_weighted_sum(b_residual ** 2, paired_weights), weight_sum)
    covariance = _ratio(_weighted_sum(a_residual * b_residual, paired_weights), weight_sum)
    varying_pair = (a_var > 0) & (b_var > 0) & (n_paired >= 2)

    summary = xr.Dataset({
        "aoi_cells": n_domain,
        "cci_valid_cells": n_a,
        "sense_valid_cells": n_b,
        "paired_cells": n_paired,
        "cci_valid_fraction_cells": _ratio(n_a, n_domain),
        "sense_valid_fraction_cells": _ratio(n_b, n_domain),
        "paired_fraction_cells": _ratio(n_paired, n_domain),
        f"cci_paired_mean_{suffix}": a_mean,
        f"sense_paired_mean_{suffix}": b_mean,
        f"mean_signed_difference_{suffix}": _ratio(_weighted_sum(d, paired_weights), weight_sum),
        f"mae_{suffix}": _ratio(_weighted_sum(abs(d), paired_weights), weight_sum),
        f"rmse_{suffix}": np.sqrt(_ratio(_weighted_sum(d**2, paired_weights), weight_sum)),
        "relative_difference_eligible_cells": rel.notnull().sum(SPATIAL),
        "mean_symmetric_relative_difference_pct": _ratio(_weighted_sum(rel, rel_weights), rel_weights.sum(SPATIAL)),
        "pearson_r": _ratio(covariance, np.sqrt(a_var * b_var)).where(varying_pair),
        "lin_ccc": _ratio(2 * covariance, a_var + b_var + (a_mean - b_mean) ** 2).where(n_paired >= 2),
    }, attrs={"weighting": "cell area" if area_weighted else "per cell",
              "biomass_units": units, "comparison_scope": "paired valid overlap", "sign_convention": "CCI minus Sense4Fire"})
    if area_weighted:
        total_area = domain_weights.sum(SPATIAL)
        summary["invalid_area_cells"] = invalid_area
        summary["aoi_cell_area_km2"] = total_area / 1e6
        summary["cci_valid_area_km2"] = weights.where(maps.cci_valid, 0).sum(SPATIAL) / 1e6
        summary["sense_valid_area_km2"] = weights.where(maps.sense_valid, 0).sum(SPATIAL) / 1e6
        summary["paired_area_km2"] = weight_sum / 1e6
        summary["paired_fraction_area"] = _ratio(weight_sum, total_area)
    if "within_tolerance" in maps:
        summary[f"agreement_tolerance_{suffix}"] = xr.DataArray(maps.attrs[f"agreement_tolerance_{suffix}"])
        summary["paired_cells_within_tolerance"] = (maps.within_tolerance == 1).sum(SPATIAL)
        summary["paired_fraction_within_tolerance"] = _ratio(
            _weighted_sum(maps.within_tolerance, paired_weights), weight_sum
        )
    if "cci_agb_sd" in maps:
        summary["paired_cells_with_cci_sd"] = (paired & maps.cci_agb_sd.notnull()).sum(SPATIAL)
    return summary


def sample_pairs(maps, *, max_cells=20_000, seed=42):
    """Sample candidate grid cells uniformly, then use the exact paired validity mask."""
    if max_cells < 1:
        raise ValueError("max_cells must be positive")
    width = maps.sizes["x"]
    total = maps.sizes["y"] * width
    rng = np.random.default_rng(seed)
    sample_idx = np.arange(total) if total <= max_cells else np.sort(rng.choice(total, max_cells, replace=False))
    row, col = np.divmod(sample_idx, width)
    sample = maps[["signed_difference", "absolute_difference", "pair_mean"]].isel(
        y=xr.DataArray(row, dims="sample"), x=xr.DataArray(col, dims="sample")
    )
    sample.attrs.update(candidate_grid_cells=int(total), sample_seed=int(seed))
    return sample


def report_table(summary, sample):
    """Join computed scorecard and unweighted empirical quantiles from the paired sample."""
    suffix = UNIT_SUFFIX[summary.attrs["biomass_units"]]
    table = summary.to_dataframe()
    if (table.aoi_cells == 0).any():
        raise ValueError("The AOI contains no grid-cell centres")
    if "invalid_area_cells" in table and (table.invalid_area_cells > 0).any():
        raise ValueError("Provided cell area has missing, non-finite or non-positive values inside the AOI")
    by = list(table.index.names)
    pairs = sample.to_dataframe().reset_index().dropna(subset=["signed_difference"])
    grouped = pairs.groupby(by, sort=False)
    empirical = grouped.agg(**{
        "sampled_paired_cells": ("signed_difference", "size"),
        f"median_absolute_difference_sample_{suffix}": ("absolute_difference", "median"),
        f"difference_q025_sample_{suffix}": ("signed_difference", lambda values: values.quantile(.025)),
        f"difference_q975_sample_{suffix}": ("signed_difference", lambda values: values.quantile(.975)),
    })
    table = table.join(empirical)
    table["sampled_paired_cells"] = table.sampled_paired_cells.fillna(0).astype("int64")
    table["sampled_candidate_cells"] = sample.sizes["sample"]
    table["quantile_method"] = "all paired cells" if sample.sizes["sample"] == sample.attrs["candidate_grid_cells"] else "uniform cell sample"
    table["weighting"] = summary.attrs["weighting"]
    return table.reset_index()
