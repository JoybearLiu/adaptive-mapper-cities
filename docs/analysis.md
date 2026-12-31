# Analysis guide

Run these commands from the repository root after the [data setup](../README.md#reproduce-the-study). Paths in the text are relative to that directory. See the [source register](supplementary_sources.csv) for the 56 supplementary entries.

## Running individual steps

To rebuild only the original analysis, run the commands below in order. For the subsequent refits, permutation tests and verification, see the [sensitivity instructions](../sensitivity/README.md). Keep assertions enabled when running scripts individually.

```text
python check_inputs.py
python reproduce.py
python summarize.py
python peer_reversals.py
python triangles.py
python layout.py
```

The reference run is `frequency_local_5_20_42`. It uses five equal-frequency intervals per axis, a 20% extension on each side, local cluster counts and base seed 42. Each tested cluster count has 20 starts. Five seeds and nine cover settings give 45 adaptive fits. The three other cover and clustering combinations at the reference resolution and extension add 15 fits. The reference is included once in these 60 fits.

### Urban transitions and sensitivity to peer selection

The [additional analyses](../sensitivity/README.md) use 45 refits without four industrial indicators and 90 fits without 12 economic indicators. There are 195 Mapper networks including the 60 original fits. We also evaluate nine unclustered covers after withholding the 12 indicators. They share one cross-section of 291 cities. A transition is an intermediate mean for the cities in an overlap compared with the two exclusive groups. Its presence depends on the indicator.

- Figure 4g shows the 15 cities shared by nodes 34 and 44 in the reference setting of the 12-indicator holdout. Seven city values fall between the two exclusive means. Three reverse on expansion. Figure 4h uses 45 locally clustered fits with 12 indicators withheld and a minimum of three cities per set. Figure 4i uses a minimum of five per set and counts a shared city once per edge. The GDP-stratified permutation tests recalculate both the intermediate status and the reversals in panel i.
- Figure 5g uses 39 original groups and one union. Moran's I uses reversal rates at eligible locations.
- Proposition 1 applies to all outcomes in the absence of ties. Figure 8 illustrates industrial revenue. Table 7 compares both service and industrial revenue with two sets of nearest neighbors, matching peer counts within each analysis.
- Table 4 compares the transition and reversal tests under several null models, cluster choices and the unclustered covers. Table 9 reports alternative weighting rules. Both use 9,999 permutations. The extended output also retains the first 1,999 draws as a numerical check. The industrial correlation tests use a separate set of 1,999 permutations.

Use the archived standardized.csv without spreadsheet conversion, rounding or reordering. The seed calculation includes CRC32 of the ordered, little-endian float64 bytes of each local matrix. Changing the data precision, package versions, platform or numerical libraries can change a partition. reproduce.py limits numerical threads, verifies the PCA scores and compares all 69 distinct reference memberships with input/reference.csv before the sensitivity runs. The reference has 80 local clusters in 25 cells and 192 edges after identical sets are merged. A mismatch stops the analysis.

The equal-frequency cover follows the approach of [Sakmapper](https://github.com/RabadanLab/sakmapper/blob/c93fb07e72f8f26069f7f83e0823b6ed4cf945eb/sakmapper/network.py) with a change to the internal boundaries. We sort each axis, split the ranks into consecutive groups, and take midpoints between adjacent groups. Sakmapper uses sample percentiles. Each interval extends by the specified fraction of its own width at both ends. The cluster score uses within-cluster sample variances.

## Inputs

| File in input | Contents |
| --- | --- |
| standardized.csv | One-based city ID, city name and 48 standardized Mapper inputs in original row order. |
| indicators.csv | Labels and units of v01 through v48 before standardization. |
| scores.csv | Two principal component scores in the orientation used for the cover. |
| reference.csv | Archived reference node IDs and space-delimited city IDs. |
| reference_cells.csv | All 80 archived local clusters, keyed by cover cell, with node IDs after merging. |
| profiles.csv | Eighteen city-level indicators for interpretation in their stated units. |
| profile_columns.csv | Units, original column in the 72-indicator set and IDs of imputed entries for each profile variable. A blank list means none. |
| city_regions.csv | City, province-level region and administrative code for the 297 candidate cities. The six excluded cities have a blank ID and a count of missing indicators out of 72. |
| centroids.csv | Geographic coordinates of area centroids for 291 administrative units, keyed by city ID and administrative code. The repair flag marks invalid polygons corrected after projection. See the [spatial notes](../sensitivity/README.md). |

The processed matrix in `sensitivity/inputs.npz` contains all 72 indicators for the retained cities before imputation. `check_inputs.py` uses it to verify the 180 gaps and all 18 profile fields. The regional checks cover the 19 of 23 cities in the union of nodes 10 and 13 that lie in Hunan, Guangdong or Guangxi, the 14 regions represented in node 62, and the regional composition of node 68. The city register uses Ordos, Changzhou and Shigatse for the source spellings Erdos, Chanzhou and Xigaze.

The NPZ arrays are `values` (291 × 72, float64), `city_id` (291 one-based integer IDs), `columns` (72 original spreadsheet column names) and `labels` (72 indicator descriptions). Missing entries are NaN. Use `numpy.load` with `allow_pickle=False`.

The three sector shares were retained at their recorded precision. The sums for Tieling (99.88%) and Yichun, Heilongjiang (99.98%) appear in the merged data and have not been rescaled. The transition networks omit all three before processing. The boundary file used for the area centroids gives no provider, vintage or explicit CRS. Treat the dates as observation years for the socioeconomic indicators.

## Results and checks

| Files in tables | Contents |
| --- | --- |
| environment.json, topology.json | Package versions, component sizes, simplex counts, Betti numbers and graph checks. The component tuple lists component count, largest node count and distinct cities in that component. |
| nodes.csv, edges.csv, nerve.csv | Reference node profiles, shared cities, bridges and all 643 nonempty simplices through dimension five with their common cities. |
| grids.csv, runs.csv | Base and extended cell counts, local cluster counts and statistics for each of the 60 fits. |
| local_scores.csv | All 100 candidate partitions in the 25 extended reference cells. Each row gives the cell indices, city count, candidate k, unrounded Sakmapper score D, selection flag and cluster sizes. Table 8 uses cells (1,1) and (3,1). For their other seed choices, filter grids.csv to frequency_local_5_20 runs. |
| merge_topology.csv | Counts of vertices, edges and triangular faces, graph cycle dimensions, triangle boundary ranks and the first two Betti numbers before and after merging identical member sets. |
| memberships.csv, matches.csv | City sets in each fit and the closest match for each reference node. Node numbers are local to each fit. Ties go to the smaller index. Different reference nodes may select the same match. |
| designs.csv | Minimum, median and maximum by design. The across_seed_jaccard column is the median across the ten unordered pairs of different seeds within the design. pair_jaccard compares city-pair sets to the seed-42 reference. |
| case_recurrence.csv | Smallest node containing each shared set, distinct matches, service-share ordering and the four-edge path check. Empty size fields mean no node contained the complete set. |
| contrasts.csv | Unweighted city means and medians of GDP and service revenue per resident for disjoint groups, their unions, the full sample, cities outside node 62, and node 68 and its complement. The final row excludes Beijing from the cities exclusive to node 56 in the 56/59 pair. The beds and physicians columns use counts per 10,000 residents. |
| node62_ranges.csv | City IDs, counts and percentages within four inclusive intervals and their joint intersection. The ranges describe the 49 members after fitting. Units are percent for urbanization and sector shares, and yuan per resident for GDP. |
| peer_comparisons.csv | Each city in the intersection of nodes 64 and 68 compared with the other shared cities and with the other members of node 68. Revenue is industrial operating revenue per resident in yuan for enterprises above the designated size. The peer mean excludes the focal city. Recurrence counts how many of the 45 adaptive fits contain the entire set, including the focal city, in at least one node. |
| peer_reversal_details.csv | All 984 distinct comparisons in the reference fit at a minimum overlap of five cities. The shared IDs and the expanded node include the focal city. Both peer means exclude it. The last two columns flag the direction of each reversal. |
| peer_reversal_fits.csv | Counts and percentages for each of 45 adaptive fits at each of six minimum overlap sizes. Eligibility and peer sets are recalculated within each fit. |
| peer_reversal_summary.csv | Data for Table 10. Each row gives the reference results for one minimum overlap size, then the number of fits, median and range of the city percentages and range of eligible city counts. |
| edge_support.csv | Reference edges filtered at each minimum number of shared cities, with all nodes retained. |
| triangle_matches.csv, triangle_summary.csv, triangle_rank.json | All 20 unfilled reference triangles matched across 45 fits, frequency of each outcome and the joint rank calculation. |
| layout.csv | Common coordinates for the three network views, derived from graph distances and a symbol separation step. Isolates occupy a separate row. |

### Comparing peer groups

To regenerate just the three peer reversal tables, run `python peer_reversals.py` with Python 3.10 or later and the staged input and result files. No additional packages are needed. The script reads the memberships of all adaptive fits, checks the reference memberships and uses industrial operating revenue per resident from profiles.csv. This indicator is also Mapper input v22.

For each shared city, expand the intersection of two nodes to each strictly larger endpoint in turn. Count the same focal city, intersection and expanded set only once within a fit. A reversal requires the city value to lie strictly between the unrounded peer means. The city percentage counts each eligible city once if any comparison reverses. The comparison percentage counts each distinct comparison once. The range across fits describes sensitivity to the cover and seed on a fixed sample.

### Topological checks

To check the effect of merging, reproduce.py first gives each of the 80 local clusters a separate vertex. It constructs the full nerve on these vertices and repeats the calculation on the 69 distinct sets. It computes the rank of the triangle boundary matrix over the two-element field by column reduction and checks the resulting first Betti numbers against GUDHI. Each graph has nine connected components. Merging lowers the graph cycle dimension from 148 to 132 and the boundary rank from 138 to 122, leaving the first Betti number at 10.

To test an unfilled triangle we add its face to a fresh copy of the nerve over the two-element field. A drop in the first Betti number by one means that its cycle represented a nonzero class. The label `boundary` denotes an unfilled triangle whose cycle already bounds a chain of faces. Adding all 20 faces together lowers the reference first Betti number from 10 to 2. A matched triangle in another fit is a comparison of member sets and their classes within each nerve. The procedure does not construct an induced homology map between fits.
