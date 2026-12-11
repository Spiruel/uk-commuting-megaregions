# UK Commuting Megaregions (real data)

England & Wales only for now. Built from ONS Census 2021 ODWP01EW (MSOA-to-MSOA commuting).

## Data sources

| File | Source | Path |
|---|---|---|
| ODWP01EW_MSOA.csv | ONS Census 2021 origin-destination (Nomis bulk zip, ~77 MB) | `data/raw/odwp01ew/` |
| MSOA_2021_EW_BSC_V2.geojson | ONS Open Geography Portal, MSOA (Dec 2021) Boundaries EW BSC | `data/raw/` |
| msoa_pwc.geojson | ONS Open Geography Portal, MSOA (Dec 2021) Population Weighted Centroids | `data/raw/` |
| MSOA21_LAD21_EW_LU.csv | ONS Open Geography Portal, MSOA to LAD (2021) lookup | `data/raw/` |

## Download (run in your own terminal)

```sh
mkdir -p data/raw/odwp01ew
curl -L -o data/raw/odwp01ew/ODWP01EW.zip "https://www.nomisweb.co.uk/output/census/2021/ODWP01EW.zip"
unzip data/raw/odwp01ew/ODWP01EW.zip -d data/raw/odwp01ew
```

The three ONS Open Geography files are on geoportal.statistics.gov.uk. Search for the names above and download the GeoJSON or CSV. Save them under `data/raw/` with the names in the table.

Check the header of the unzipped CSV. The script prints the column names it sees on startup. If the residence or workplace columns are not found, it stops and shows what it has.

## Run

```sh
uv run build_megaregions.py
```

Outputs `docs/megaregions.geojson` and `docs/flows.json`, which the GitHub Pages site serves.

## Not yet included

- Scotland: Census 2022 via National Records of Scotland (Table 5a/6a). Different geography (Intermediate Zones).
- Northern Ireland: NISRA ODWP, published at LGD level only.
- Census 2011 WU03UK comparison.
