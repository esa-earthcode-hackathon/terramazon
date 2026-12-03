# Southern Italy INFC2015 biomass reference

[`italy_reference_2015.gpkg`](../../../../data/italy_reference_2015.gpkg) provides an external reference for the PA1222 and PA1218 ecoregions. It also contains the 21 data pairs used in the [INFC–ESA CCI scatter plot](italy_infc_vs_cci_2015.png).

The [reference comparison notebook](../../../../final_notebooks/ground_truth_comparison/maraca_field_comparison.ipynb) reads the GeoPackage and plots the 2015 pairs.

| Layer | Contents |
| --- | --- |
| `study_areas` | The two original project boundaries in WGS 84 (EPSG:4326). |
| `infc_reference_strata` | 40 polygon strata defined by the intersection of ecoregion, NUTS2 region and mapped forest class. Each row gives the INFC categories used, dry live-tree AGB in Mg/ha and kg/m², and the mapped area in km² calculated in EPSG:3035. |
| `cci_comparison_2015` | One row per ecoregion and forest class in the scatter plot. It records the matched forest area, CCI pixel counts, paired AGB means in kg/m², and the signed CCI minus INFC difference. |

## Method and sources

The reference uses the positive INFC2015 live-tree AGB estimates published by FIRE-TRACE. Within each NUTS2 region, the mean of the available INFC categories mapped to each forest class gives the reference estimate. The layer uses tree classes and excludes unclassified forest and the high-maquis literature estimate. The unit conversion is `1 Mg/ha = 0.1 kg/m²`. The spatial support comes from the CORINE Land Cover 2018 forest polygons and the NUTS2 boundaries supplied by FIRE-TRACE. An inventory estimate describes each mapped stratum. Field-plot coordinates and inventory uncertainty are unavailable in these inputs. [FIRE-TRACE data revision](https://github.com/sdgs-eyes/FIRE-TRACE-GHG-emissions-from-forest-fires/tree/d2f958e1a80281bec60904b99c872bd09957ff02/data) · [Aquino et al. (2026)](https://doi.org/10.1038/s41598-026-55318-x)

The comparison table preserves the pilot's ESA CCI v7.0 results from 2015. The pilot assigned CCI pixel centres to the same ecoregion, forest class and NUTS2 region and used the same matched pixel areas to weight both means. CCI zero values were retained. `matched_area_km2` reflects that pixel footprint, while `support_area_km2` describes the vector intersection. [Santoro and Cartus (2026), ESA Biomass CCI v7.0](https://doi.org/10.5285/6429d1aafe1e43b9b414e4a5a7f8b903)

## Use with the datacube

Read `infc_reference_strata` with GeoPandas from the repository root. Select the 2015 biomass layer, project the support polygons to the cube's CRS and aggregate valid grid cells by stratum. Use the same covered areas to combine the satellite and inventory means. Carry coverage and the biomass-pool definition into the comparison. The GeoPackage can be used independently of the pilot CCI grid.

```python
import geopandas as gpd

strata = gpd.read_file("data/italy_reference_2015.gpkg", layer="infc_reference_strata")
```

[`build_italy_reference.py`](../../build_italy_reference.py) rebuilds the reference using the pinned FIRE-TRACE inputs. Pass the original project AOI file with `--aoi`, or use the published GeoPackage with `--aoi-layer study_areas`. Use `--cci-pairs` to attach the pilot pairs from a CSV with the comparison layer's AGB and coverage columns. Use `--output` to build a separate copy.
