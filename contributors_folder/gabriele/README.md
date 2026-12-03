# Terramazon biomass reference comparisons

The [comparison notebook](../../final_notebooks/ground_truth_comparison/maraca_field_comparison.ipynb) reads both reference datasets from the repository's `data/` directory. The figures report aboveground biomass (AGB) in kg/m² and use a dashed 1:1 line to show where estimates agree exactly.

| Comparison | Reference dataset | Figure |
| --- | --- | --- |
| Maracá, Brazil, 2019 | [Field plot GeoPackage](../../data/maraca_reference_2019.gpkg) | [Maracá vs Sense4Fire and ESA CCI](real_output/maraca/2019/maraca_scatter.png) |
| Southern Italy, 2015 | [INFC2015 GeoPackage](../../data/italy_reference_2015.gpkg) | [INFC vs ESA CCI](real_output/italy_reference/italy_infc_vs_cci_2015.png) |

## Maracá field comparison, 2019

The field pilot pairs total AGB from the January 2019 Maracá census with annual Sense4Fire combined P50 and ESA CCI v7.0 woody AGB. Maracá total AGB sums trees and arborescent palms. Sense4Fire combined P50 includes woody and herbaceous biomass. All 129 plots match 82 cells on tile W61.5N3 in NT0707. The scatter plot uses one mean of the sampled plot values per corresponding cell. [Maracá biomass release](https://doi.org/10.17632/2j354jtddx.2) · [Sense4Fire variables](https://sense4fire.eu/index.php/datasets)

This site-level comparison pairs January field observations with annual grid estimates and compares 500 m² plots with cells of roughly 330 m on a side. The notebook flags plot locations whose distance to the nearest grid edge falls within the documented geographic-to-UTM discrepancy.

## Southern Italy forest-class comparison, 2015

The Italian reference contains 40 mapped forest strata in ecoregions PA1222 and PA1218. Each of the 21 points in the scatter plot compares one forest class within an ecoregion. The comparison pairs regional INFC2015 live-tree biomass estimates with ESA CCI 2015 means on the same matched forest footprint. The overall Pearson correlation is 0.56. [Reference methods and sources](real_output/italy_reference/README.md)

## Run the notebook

Run the notebook from `final_notebooks/ground_truth_comparison/` or the Terramazon repository root. The verified environment uses xarray 2025.1.0, Zarr 3.0.10, Dask, fsspec, aiohttp, requests, NumPy, pandas, GeoPandas, Pyogrio, Shapely 2, pyproj, Matplotlib, and IPython.

- Run sections 1–4 for Maracá. The notebook reads the field GeoPackage locally and streams the 2019 satellite values from the public Terramazon tile over HTTPS. It exports the matched records, summary, and figure under `contributors_folder/gabriele/real_output/maraca/2019/`.
- Run the setup cell and section 5 for Italy. The notebook reads the saved comparisons from the Italian GeoPackage and recomputes the scatter plot and correlations locally.
