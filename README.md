# TerrAmazon: EarthCODE Hackathon Project

### In this repository

```
terramazon/
├── README.md
├── data/
│   ├── ESACarbonHackathon_aoipolygon.gpkg   six areas of interest (WWF ecoregions)
│   ├── tile_links.txt                       URLs of the 53 public Zarr tiles (Amazon)
│   ├── maraca_reference_2019.gpkg           Maracá field plots, January 2019 census
│   └── italy_reference_2015.gpkg            Italian inventory (INFC2015) reference strata
├── data_cube_preparation/
│   ├── create_cube.py                       builds the common-grid Zarr tiles
│   └── read_public.py                       opens a public tile (example)
├── final_notebooks/
│   ├── AB Testing in R/                     disagreement analysis, CCI vs Sense4Fire (R)
│   ├── complexity/                          CCI vs GEDI structural complexity notebooks
│   ├── forest_type/                         JRC forest type and ecoregion analysis script
│   └── ground_truth_comparison/             Maracá and Italy reference comparisons
└── contributors_folder/
    └── gabriele/                            A/B comparison module, Italy reference build, figures
```

**`data_cube_preparation/create_cube.py`** builds one Zarr tile per Sense4Fire tile. For each tile it:

* reads Sense4Fire `bm_wood`, `bm_herb` and `bm_agb` from the TU Dresden S3 bucket, and adds `bm_combined` (woody plus herbaceous);
* computes annual percentiles (20th, 40th, 50th, 60th, 80th, 95th);
* matches CCI v7.0 above-ground biomass (`agb`) and its standard deviation (`agb_sd`) from the GFZ Zarr store to the tile grid, for the years both products cover;
* adds JRC Global Forest Types 2020 (percent natural, primary and planted forest, and the dominant class where one class covers at least 80%);
* adds Hansen Global Forest Change (GFC-2024-v1.12): tree cover and forest in 2000, loss before the first cube year, loss per year and cumulative loss, as a percent of cell area;
* adds GEDI L4B mean biomass (1 km, V2.1);
* writes the tile to a local folder or an S3 bucket, and skips tiles already done.

Useful options: `--aoi`, `--aoi-layer`, `--aoi-where` and `--aoi-buffer` select tiles that touch the areas of interest. `--limit N` processes the first N tiles, `--list-only` prints the selected tiles, `--overwrite` redoes finished tiles, `--scheduler` uses an existing Dask cluster, and `--out-url` and `--out-endpoint` set the output. Defaults live in the `Config` class at the top of the file.

```bash
python data_cube_preparation/create_cube.py \
  --aoi data/ESACarbonHackathon_aoipolygon.gpkg --list-only
python data_cube_preparation/create_cube.py \
  --aoi data/ESACarbonHackathon_aoipolygon.gpkg --limit 1 --out-url out
```

**`data_cube_preparation/read_public.py`** is the shortest way in: it reads `tile_links.txt` from the public bucket and opens the first tile with `xarray.open_zarr`.

**`final_notebooks/`**

| Path | What it does |
|---|---|
| `AB Testing in R/Disagreement Analysis.ipynb`, `functions.R` | Reads the cube as CSV, selects the Neotropical areas for 2021, and plots CCI biomass against Sense4Fire combined biomass by ecoregion (all pixels, and pixels above 10 kg/m²). Figures are saved in `figure/`. |
| `complexity/Complexity-CCIBiomass.ipynb`, `Complexity-Biomass-comprison.ipynb` | For a chosen WWF ecoregion (by `OBJECTID`), download and clip CCI biomass tiles for 2020 to 2022 and compare them with GEDI structural complexity. |
| `complexity/visualization_Complexity_vs_CCI_GEDI.ipynb` | Plots binned complexity results for four ecoregions and a pooled version, reading CSV tables from the shared `class10_analysis` folder. |
| `forest_type/JRC_GFT_access.py` | Ecoregion analysis script: for each WWF ecoregion it downloads and clips CCI, JRC forest type (including the primary-forest class), and GEDI rasters, and reuses them on later runs. Its docstring calls it `compare_CCI_GEDI_complexity.py`. |
| `ground_truth_comparison/maraca_field_comparison.ipynb` | Matches the 129 Maracá plots to the cube cells and compares field biomass with Sense4Fire and CCI (sections 1 to 4), and compares INFC2015 strata with CCI for southern Italy (section 5). |

**`contributors_folder/gabriele/`**

| File | What it does |
|---|---|
| `ab_official.py` | Opens the public cube tiles lazily as one common grid. |
| `ab_analysis.py` | Paired differences between products, relative difference to CCI, a scorecard and sampled pairs. |
| `ab_outputs.py` | Map previews, agreement and Bland-Altman plots, and reproducible exports. |
| `build_italy_reference.py` | Rebuilds `data/italy_reference_2015.gpkg` from the pinned FIRE-TRACE inputs. |
| `real_output/` | Figures from the real data: Maracá scatter and the Italy INFC versus CCI scatter. |
| `README.md`, `real_output/italy_reference/README.md` | Method notes and how to run the comparison notebook. |

## Terramazon

Terramazon compares two open above-ground biomass products, the ESA Climate Change Initiative (CCI) biomass map (v7.0) and Sense4Fire woody biomass, on a common grid. We ask where they disagree and whether the gaps are larger near fire and forest loss. We also test the products against the little ground data that is open. The project is a study of how EarthCODE tools such as xcube can make this comparison efficient. We draw no conclusions from the results: they are what we observed, not what we know.

## Collaborators

| Name                | Role                |
|---------------------|---------------------|
| Participant 1       |  Chaneil James
| Participant 2       |  Daniel Kinalczyk
| Participant 3       |  Gabriele Galli
| Participant 4       |  Raul de Paula Pires
| Participant 5       |  Sivasankar Arul

## Planning

* Initial idea: compare CCI biomass with Sense4Fire woody biomass on one grid, with forest loss and forest type layers alongside.
* Ideation Slide: Add link
* Slack channel: #TerrAmazon
* Final presentation: Add link

## Background

Forest carbon numbers drive climate policy, and they depend on which satellite product is used. CCI biomass is built mainly from radar (Sentinel-1, ALOS PALSAR, Envisat) with lidar calibration, and it is validated against independent field plots. Sense4Fire estimates woody biomass from canopy height and leaf area index, and its current version is calibrated with Sentinel-5P fire emissions. Because the two are built and checked differently, they can disagree, and a gap between them does not say which one is closer to the forest.

## Goals

1. Put both products, plus forest loss, forest type and GEDI layers, on one shared grid that anyone can open.
2. Describe where and by how much the products differ, area by area.
3. Check the products against ground data where it exists (Maracá Island in Brazil, the Italian national forest inventory).
4. Record what was easy and what was hard in EarthCODE.

## Datasets

| Data | Used for | Source |
|---|---|---|
| WWF Terrestrial Ecoregions | Six areas of interest | WWF-US, Olson et al. 2001 |
| CCI biomass v7.0 | Satellite biomass and uncertainty, 2005 to 2012 and 2015 to 2024 | doi:10.5285/6429d1aafe1e43b9b414e4a5a7f8b903 (Zarr store at GFZ) |
| Sense4Fire woody biomass | Data-model biomass, 300 m, to October 2021 | TU Dresden. Not reliable for Europe. |
| GEDI | Independent reference (L4B biomass, structural complexity) | NASA, ORNL DAAC |
| Hansen Global Forest Change | Forest loss | Hansen et al. 2013, GFC-2024-v1.12 |
| JRC Global Forest Types 2020 | Natural, primary and planted forest | JRC open data |
| Maracá Island forest plots | Ground data, Brazil (research plots, not national) | doi:10.17632/2j354jtddx.2 |
| Italian National Forest Inventory | Ground data, Italy (INFC2015 estimates by forest class) | via FIRE-TRACE, Aquino et al. 2026 |

Licences and citations for each source are listed in `data_licenses.txt`. Sense4Fire has no stated licence on its website. The WWF ecoregion file has no open licence stated, so we publish derived results only.

## Workflow/Roadmap

1. Define the six areas of interest (`data/ESACarbonHackathon_aoipolygon.gpkg`). Central Africa is a stretch goal.
2. Build the common-grid cube with `create_cube.py`, one tile at a time, and publish the tiles (`tile_links.txt`).
3. Describe the disagreement between CCI and Sense4Fire area by area (R notebook, Python A/B module).
4. Compare with ground data (Maracá, Italy) and with GEDI structural complexity.
5. Write up, make the figures and present on Friday 4 December.

Before running the code: several notebooks and scripts contain paths from individual machines (`/home/raudep/...`, `/shared/bucket/ShivaCarbon/...`, a local GEDI folder in `create_cube.py`), so change them first. The complexity notebooks need a WWF ecoregion file (`wwf_terr_ecos.gpkg`) that is not in this repository. Writing tiles to S3 needs output credentials in `Config`; keep them out of git.

## Results/Findings

* Cube: 53 public Sense4Fire tiles for the Amazon, with CCI, forest type, forest loss and GEDI layers matched to each tile.
* Maracá, 2019: all 129 plots fall in 82 cells of tile W61.5N3. The comparison pairs one field mean per cell with Sense4Fire and CCI.
* Southern Italy, 2015: 40 mapped forest strata; the scatter has 21 forest-class pairs, with an overall Pearson correlation of 0.56 between INFC and CCI.
* Disagreement near fire and forest loss: [fill in the main number or pattern].

These are what we observed, not what we know. Plots are small compared with grid cells, plot dates may not match the map year, and plot biomass comes from allometric equations, so field data are a check and not the truth. Sense4Fire is not reliable for Europe, so the two Italian areas use CCI, Hansen, GEDI and the inventory only.

## Lessons Learned

* The platform works once you are in. Python and R run side by side in one environment, packages are easy to install, several environments are set up, and a universal interface avoids handling many S3 buckets.
* What would help most: better access to external data, especially NASA and GEDI, and clearer entry points for xcube and the Earth System Data Lab.
* Sense4Fire is not in a data store, so tiles had to be fetched and harmonised by hand. It has no stated licence or DOI.
* Reference data are scarce and sources do not line up in grid or date, so the merged data have gaps. Agricultural fires are small and fast and are easily missed by satellite fire layers.

## References

* Araza, A. et al. 2022. A comprehensive framework for assessing the accuracy and uncertainty of global above-ground biomass maps. Remote Sensing of Environment 272, 112917. https://doi.org/10.1016/j.rse.2022.112917
* Aquino, M. et al. 2026. An Earth Observation-based Tier 3 framework for monitoring greenhouse gas emissions from forest fires in Italy. Scientific Reports 16, 24295. https://doi.org/10.1038/s41598-026-55318-x
* Perpinyà-Vallès, M. et al. 2025. High-resolution aboveground biomass mapping: the benefits of biome-specific deep learning models. Remote Sensing 17(7), 1268. https://doi.org/10.3390/rs17071268
* Hansen, M.C. et al. 2013. High-resolution global maps of 21st-century forest cover change. Science 342, 850-853. https://doi.org/10.1126/science.1244693
* Olson, D.M. et al. 2001. Terrestrial ecoregions of the world: a new map of life on Earth. BioScience 51(11), 933-938.
* Forkel, M. et al. 2025. https://doi.org/10.1038/s41561-024-01637-5
