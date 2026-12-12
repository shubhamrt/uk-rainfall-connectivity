# UK daily rainfall connectivity from 1961 to 2020: network outputs and code

Data and code accompanying:

> Tiwari, S., Turnbull, L., Wainwright, J. (2026). The spatial connectivity of UK daily rainfall contracted over six decades: A complex network analysis. *Journal of Hydrology*, 137000. https://doi.org/10.1016/j.jhydrol.2026.137000

This release contains the derived rainfall networks and summary metrics behind the paper's figures, plus the core code used to compute them. It does not redistribute the input rainfall data, which are available from CEDA (see *Source data*).

## Analysis domain

713 grid cells of the 12 km HadUK-Grid v1.3.1 daily rainfall product, retained because at least one MIDAS Open (v202507) rain gauge operated within the cell for at least 80% of the years 1961–2020. Periods are 1961–1990 and 1991–2020.

## Data files (`data/`)

| File | Contents | Paper |
|---|---|---|
| `pairwise_correlations.csv` | All 253,828 cell pairs: `cell_i`, `cell_j`, great-circle `distance_km`, and Spearman correlation of daily rainfall for each period (`r_1961_1990`, `r_1991_2020`). All days, including dry days, are used. Thresholding these at any CT reproduces the period networks. | Fig. 3, 5 |
| `nodes.csv` | The 713 cells: `cell_id` (matches `cell_i`/`cell_j`), centre `lat`/`lon`, gauge completeness class (`100`, `>=90`, `>=80` %), and strength centrality, mean link distance (km) and number of long-range links (>300 km) at CT = 0.5 for each period. | Fig. 5, Table S3 |
| `annual_network_metrics.csv` | One row per year (1961–2020): mean pairwise correlation, and network density, mean edge weight and global efficiency at CT = 0.5 and CT = 0.9, each from a network built from that year's daily rainfall. | Fig. 4, Table S1 |
| `seasonal_network_metrics.csv` | One row per year: network density and global efficiency at CT = 0.5 for each meteorological season (DJF, MAM, JJA, SON). | Fig. 6, Table S4 |
| `extreme_coincidence_summary.csv` | For the 90th, 95th, 97.5th and 99th percentiles and each period: extreme events per cell, mean coincidence strength Q, link density and global efficiency of the Q ≥ 0.20 network, and days per year on which more than 5, 10, 20 and 30% of the domain had an extreme. | Fig. 7, Table S7 |

Period-difference percentages in the paper (e.g. −5.3% density) are computed from the annual values in `annual_network_metrics.csv`. Distance-band changes reported in the paper (Fig. 3c, Table S2) are computed from annual band medians, so they differ slightly from medians taken directly from the period correlations in `pairwise_correlations.csv`.

## Code (`code/`)

Python 3, requires `numpy` and `scipy`.

- `network_metrics.py` — Spearman correlation matrix, great-circle distances, weighted adjacency at a correlation threshold (Eq. 2), mean correlation, network density, mean edge weight, global efficiency, strength centrality, mean link distance and long-range links (Table 1).
- `event_coincidence.py` — extreme-event identification (wet day > 0.25 mm and above the cell's full-record wet-day percentile), event coincidence within ±2 days, normalised coincidence strength Q (Eq. 3) and metrics of the Q ≥ 0.20 network.

Run either file directly for a small synthetic example.

## Source data

- HadUK-Grid v1.3.1, 12 km daily rainfall: Met Office, via the Centre for Environmental Data Analysis (CEDA). https://data.ceda.ac.uk/badc/ukmo-hadobs/data/insitu/MOHC/HadOBS/HadUK-Grid/v1.3.1.ceda/12km/rainfall/day/v20250415
- MIDAS Open UK daily rainfall, v202507: Met Office (2025), CEDA. https://doi.org/10.5285/8ddfd4dd5af443f9ad382cd77366d877

Contains Met Office data © Crown copyright, licensed under the Open Government Licence v3.0.

## Licence

Data files: Creative Commons Attribution 4.0 International (CC BY 4.0). Code: MIT Licence (see `LICENSE`). Please cite the paper above and this release.

## Contact

Shubham Tiwari, Durham University — shubham.tiwari@durham.ac.uk
