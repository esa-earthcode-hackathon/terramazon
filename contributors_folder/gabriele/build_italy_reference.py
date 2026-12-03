"""Build the southern Italy INFC2015 reference GeoPackage."""

import argparse
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlretrieve

import geopandas as gpd
import numpy as np
import pandas as pd
import pyogrio


ITALY = Path(__file__).parent / "real_output" / "italy_reference"
FIRE_TRACE = "https://github.com/sdgs-eyes/FIRE-TRACE-GHG-emissions-from-forest-fires"
REVISION = "d2f958e1a80281bec60904b99c872bd09957ff02"
FOREST = "CLC18_IVLIV_IT_FOREST_CLASSES_fixed"
INFC_CLASSES = [*range(10, 18), *range(20, 27), 30, 31, 32]
FIELDS = ["ecoregion_code", "nuts2", "region_name", "clc18_class"]


def download_sources(directory):
    raw = "https://raw.githubusercontent.com/sdgs-eyes/FIRE-TRACE-GHG-emissions-from-forest-fires"
    paths = ["tables/INFC15_AGB_PER_REGION.csv", "tables/FOREST_CLASSES_LOOKUP.csv"]
    paths.extend(f"shapefiles/CORINE_LC18/{FOREST}.{ext}" for ext in ("shp", "shx", "dbf", "prj"))
    paths.extend(f"shapefiles/borders/regions/NUTS2_g.{ext}" for ext in ("shp", "shx", "dbf", "prj"))
    for path in paths:
        urlretrieve(f"{raw}/{REVISION}/data/{path}", directory / Path(path).name)


def inventory_by_class(directory):
    inventory = pd.read_csv(directory / "INFC15_AGB_PER_REGION.csv", skiprows=[1], index_col=0)
    inventory = inventory[[str(code) for code in INFC_CLASSES]]
    inventory = inventory.rename_axis(index="region_name", columns="infc_class").stack()
    inventory = inventory.rename("infc_agb_mg_ha").reset_index()
    inventory["infc_class"] = inventory.infc_class.astype(int)
    inventory = inventory[inventory.infc_agb_mg_ha.gt(0)]

    crosswalk = pd.read_csv(directory / "FOREST_CLASSES_LOOKUP.csv").rename(columns={
        "INFC_ID": "infc_class",
        "CLC18_CLASS": "clc18_class",
        "CLC18_NAME_ENGLISH": "forest_class",
    })
    crosswalk = crosswalk[crosswalk.clc18_class.astype(str).str.startswith("31")]
    crosswalk = crosswalk.drop_duplicates(["infc_class", "clc18_class"])
    joined = inventory.merge(crosswalk, on="infc_class")
    values = joined.groupby(["region_name", "clc18_class"], as_index=False).agg(
        infc_agb_mg_ha=("infc_agb_mg_ha", "mean"),
        infc_classes=("infc_class", lambda codes: "|".join(map(str, sorted(codes)))),
        forest_class=("forest_class", "first"),
    )
    values["infc_agb_kg_m2"] = values.infc_agb_mg_ha / 10
    return values


def build_strata(areas, directory):
    forest_path = directory / f"{FOREST}.shp"
    crs = gpd.read_file(forest_path, rows=0).crs
    areas = areas[["ecoregion_code", "geometry"]]
    bounds = tuple(areas.to_crs(crs).total_bounds)
    forest = gpd.read_file(forest_path, bbox=bounds, columns=["CLC18"]).to_crs(areas.crs)
    forest["clc18_class"] = pd.to_numeric(forest.CLC18, errors="coerce")
    inventory = inventory_by_class(directory)
    forest = forest.loc[forest.clc18_class.isin(inventory.clc18_class), ["clc18_class", "geometry"]]
    forest["clc18_class"] = forest.clc18_class.astype(int)
    regions = gpd.read_file(directory / "NUTS2_g.shp").rename(columns={
        "NUTS2": "nuts2", "Nome": "region_name",
    }).to_crs(areas.crs)[["nuts2", "region_name", "geometry"]]
    clipped = gpd.overlay(forest, areas, how="intersection", keep_geom_type=True)
    clipped = gpd.overlay(clipped, regions, how="intersection", keep_geom_type=True)
    strata = clipped.dissolve(by=FIELDS, as_index=False).merge(
        inventory, on=["region_name", "clc18_class"], how="inner", validate="many_to_one",
    ).sort_values(FIELDS).reset_index(drop=True)
    strata["inventory_year"] = 2015
    strata["land_cover_year"] = 2018
    strata["support_area_km2"] = strata.to_crs(3035).area / 1e6
    return strata


def write_reference(output, areas, strata, pairs):
    with TemporaryDirectory(dir=output.parent) as temp:
        gpkg = Path(temp) / output.name
        pyogrio.write_dataframe(areas, gpkg, layer="study_areas", dataset_metadata={
            "title": "Southern Italy INFC2015 live-tree biomass reference",
            "source": f"{FIRE_TRACE}/tree/{REVISION}/data",
            "method_reference": "https://doi.org/10.1038/s41598-026-55318-x",
            "biomass_units": "kg m-2 dry aboveground biomass",
        })
        pyogrio.write_dataframe(strata, gpkg, layer="infc_reference_strata", promote_to_multi=True)
        if pairs is not None:
            pyogrio.write_dataframe(pairs, gpkg, layer="cci_comparison_2015", layer_metadata={
                "cci_source": "https://doi.org/10.5285/6429d1aafe1e43b9b414e4a5a7f8b903",
                "biomass_units": "kg m-2 dry aboveground biomass",
            })
            pd.testing.assert_frame_equal(pairs, pyogrio.read_dataframe(gpkg, layer="cci_comparison_2015"))

        result = gpd.read_file(gpkg, layer="infc_reference_strata")
        pd.testing.assert_frame_equal(result.drop(columns="geometry"), strata.drop(columns="geometry"))
        if result.crs.to_epsg() != 4326 or result.empty or not result.is_valid.all():
            raise ValueError("Invalid spatial reference or geometry in the exported strata")
        if result.duplicated(FIELDS).any() or not result.support_area_km2.gt(0).all():
            raise ValueError("Invalid key or area in the exported strata")
        np.testing.assert_allclose(result.infc_agb_kg_m2 * 10, result.infc_agb_mg_ha)
        for area in areas.itertuples():
            coverage = result.loc[result.ecoregion_code == area.ecoregion_code, "geometry"].union_all()
            residual = gpd.GeoSeries([coverage.difference(area.geometry)], crs=areas.crs)
            if residual.to_crs(3035).area.iloc[0] > 1:
                raise ValueError(f"Reference coverage extends outside {area.ecoregion_code}")
        gpkg.replace(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--aoi", type=Path, default=ITALY / "ESACarbonHackathon_aoipolygon_Italy.gpkg")
    parser.add_argument("--aoi-layer", help="Layer name when the AOI GeoPackage has multiple layers")
    parser.add_argument("--sources", type=Path, help="Use an existing directory of FIRE-TRACE inputs")
    parser.add_argument("--cci-pairs", type=Path, help="Existing CSV plotted by the Italy 2015 comparison")
    parser.add_argument("--output", type=Path, default=ITALY / "italy_reference_2015.gpkg")
    args = parser.parse_args()

    areas = gpd.read_file(args.aoi, layer=args.aoi_layer).to_crs(4326).rename(columns={
        "eco_code": "ecoregion_code", "ECO_NAME": "ecoregion_name",
    })[["ecoregion_code", "ecoregion_name", "geometry"]]
    pairs = pd.read_csv(args.cci_pairs).assign(inventory_year=2015, cci_year=2015) if args.cci_pairs else None
    with ExitStack() as cleanup:
        directory = args.sources
        if directory is None:
            directory = Path(cleanup.enter_context(TemporaryDirectory()))
            download_sources(directory)
        strata = build_strata(areas, directory)
    write_reference(args.output, areas, strata, pairs)
    print(f"{args.output}: {len(areas)} study areas and {len(strata)} forest strata")


if __name__ == "__main__":
    main()
