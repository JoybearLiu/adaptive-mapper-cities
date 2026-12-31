# Transitions between urban profiles and sensitivity to the choice of peers

These materials support Sections 2.3–2.5 and 3.2–3.5, Proposition 1, Figures 4f–i, 5g and 8, and Tables 4, 7, 9 and 10. All fits use the same 291 cities observed in 2024. Node IDs are local to a fit. The 45 settings provide sensitivity checks on this sample.

## Reproduction

Install the [project requirements](../requirements.txt) and follow the [data instructions](../README.md#reproduce-the-study). These scripts need the processed study inputs and the original network tables in the parent directory. Run the six main steps in the [analysis guide](../docs/analysis.md) first or import the archived results. From this directory, run the following commands in order.

```text
python -m pip install -r ../requirements.txt
python refit.py
python filtration.py
python permutation.py --n 1999
python analyze.py
python transition_fits.py
python transitions.py
python peer_checks.py
python transition_permutations.py
python service_cases.py
python transition_robustness.py
python spatial.py
python cuts.py
python verify.py
python verify_extensions.py
python verify_service.py
```

The scripts overwrite their corresponding results in `tables/`. For a quick check with the archived tables, run just the last four scripts. Leave Python assertions enabled. The helper modules `topology.py` and `deletion.py` implement the set operations, correlations and homology calculations. See the [figure instructions](../figures/README.md) for the drawing scripts and optional map inputs.

## Inputs and designs

- `original` uses the 45 adaptive networks in `../tables/memberships.csv`. These use 48 inputs, including industrial operating revenue per resident.
- `refit` starts from `inputs.npz`. This archive contains one-based city IDs, original column identifiers, indicator labels and the 291 by 72 numeric matrix from the Per Capita sheet at preprocessing step 4 (columns C through BV). Units have been converted and missingness screened. The 180 missing entries are stored as NaN. IDs follow `../input/profiles.csv`.
- `refit.py` checks the archived 48-column matrix, then drops columns AG through AJ before calculating means, standard deviations, imputation neighborhoods and correlations. The omitted series are industrial operating revenue, assets and profits per resident and the growth rate of operating revenue. Screening the remaining 68 indicators retains 45. The script repeats PCA and calls the fitting functions from `../reproduce.py`.
- `transition_fits.py` withholds P–U and AG–AL before preprocessing. These 12 columns cover GDP in total, per capita and growth terms, the three sector shares, four industrial series and two service enterprise series. Screening the other 60 columns retains 39. The script recomputes PCA and constructs 45 networks with local cluster counts and 45 with a target of three clusters per cell.
- The reference setting is `frequency_local_5_20_42` in each design. The other runs vary the number of intervals per axis (4, 5 or 6), extension on each side (15%, 20% or 25%) and seed (42 through 46). Node indices apply only to their design and run.

## Reading the results

Each comparison expands a shared set C to a strictly larger parent node B. The main threshold of five cities includes the focal city. A reversal occurs when the focal value lies strictly between the two peer means computed without that city. Equation (13) allows the same sign test with full means.

| Files in tables | Key fields and interpretation |
| --- | --- |
| screen.csv, refit_matrix.csv, refit_memberships.csv, refit_diagnostics.json | Screening flags, standardized inputs, fitted member sets and numerical checks. |
| cities.csv, edges.csv | One row per eligible city or edge within a fit. For each city, `opportunities` is the distinct comparison count and `rate` is its fraction of reversals. `mean_J` averages Jaccard similarity first over edges producing the same expansion, then over distinct expansions. For an edge, `rate` weights each permitted direction equally. `D` denotes the mean fraction added. |
| by_fit.csv, associations.csv | Fit statistics and distributions across fits. `edge_J_vs_rate` and `edge_J_given_size` give the unadjusted and adjusted edge correlations. The city counterparts are `city_mean_J_vs_rate` and `mean_J_rate_given_T_sizes`. `J_delta` stores the mean for J at least 0.5 minus the mean for J below 0.5. The paper reports the excess in the lower-overlap group, equal to minus this field in percentage points after multiplication by 100. |
| cuts_by_city.csv, cuts_by_fit.csv | Local graph order, size, components, signs, crossing counts, Laplacian energy and spectral bounds. A `gap` of one for a city means that opposite signs occur only in separate components. The fit table counts such cases. |
| dimension_by_city.csv, dimension_by_fit.csv | The first dimension at which any two eligible peer means straddle the city value. The code uses 0 for full nodes, 1 for pairwise intersections, 2 for triple intersections and −1 for infinity. The search includes all qualifying full nodes, even isolated ones. `pair_first` counts cities first detected at dimension 1. Fields such as `dim_5pct` require a 5% margin on each side. |
| edge_cases_reference.csv, expansions_reference.csv | Reference examples and unique expansions in each design. Peer means exclude the focal city. The columns `mu_C` and `mu_B` use full means. `normal_benchmark` is the fixed-set probability in (14). |
| thresholds.csv, threshold_summary.csv | Sensitivity to minimum shared counts of 3, 4, 5, 6, 8 and 10. |
| permutation_draws.csv, permutation_summary.csv | Replicate medians, quantiles and tail probabilities. `median45` summarizes all 45 settings in one design and `reference` uses only the reference fit. |
| cycle_economics.csv | Economic profiles of eligible cities on edges of nonzero triangular cycles and of the other eligible cities. In cities.csv, `delta_beta1` measures the change after removing a city while keeping all other memberships fixed. |
| transition_screen.csv, transition_memberships.csv | Flags on the 72 inputs and all sets for each of the 90 networks built without the 12 indicators. |
| transition_edges.csv, transition_rates.csv | At reference settings the first file gives the three disjoint means for each qualifying edge and all four outcomes. The second gives per-fit counts and proportions, with the three-set minimum at 3 or 5. |
| transition_null.csv | Observed median fraction, permutation median and quantiles, upper-tail probability and Holm adjustment over the four indicators per rule, minimum and permutation scheme. |
| transition_peers.csv, transition_example.csv | Figure 4i counts by intermediate status within each fit, and service revenue comparisons for all 15 cities shared by nodes 34 and 44 of the local 12-indicator exclusion network at the reference settings. |
| transition_peer_null.csv | Median paired difference in percentage points, GDP-stratified permutation summaries and adjusted probabilities over four outcomes at two margins. |
| peer_checks.csv | Outcomes for margins of 0, 1, 5 and 10 percent. Table 7 uses the medians of `city_pct`, `comparison_pct` and `balanced_pct` for the industrial refits. |
| peer_common.csv, peer_identity_reference.csv, peer_gaps_reference.csv | Membership of the two affected sets among cities eligible in both analyses, maximum relative gap per city at reference settings (blank if ineligible), and comparison-level gaps. |
| spatial_groups.csv, spatial_reversals.csv | Mean pairwise great-circle distances for the 39 reference nodes with at least five cities plus the union of 10 and 13, and Moran's I for two sets of eligible cities and three neighborhood sizes. |

Correlations are Spearman correlations computed within each fit. Partial correlations use the residuals from linear regressions on ranked controls with an intercept. A single generator initialized with seed 420526 produces 1,999 permutations per scheme. The same assignment of revenue values is used for all fits in a replicate. The schemes permute globally (`shuffle`) and within quintiles of GDP per capita (`GDP5`). Each tail probability includes ties and adds one to the numerator and denominator. Twice the smaller tail probability, capped at one, gives the two-sided value. The text focuses on the refits because the original networks use the outcome in their construction.

## Transition tests and comparisons

For each pair of overlapping nodes, compare the unweighted mean of the shared cities with those of the cities exclusive to each side. Require strict ordering and give each qualifying edge equal weight. For Figure 4h use the four outcomes in `transition_null.csv` with `design=local`, `minimum=3` and `scheme=gdp5`. Use the same 9,999 assignments for all networks in each permutation scheme (seed 520427). Only the outcome labels change.

For Figure 4i require at least five cities in each of the three sets. For each shared city and edge, test both expansions for service revenue. The city contributes one event if either comparison reverses. Overlaps with an intermediate mean cannot have two reversals for the same city in the absence of ties. `one` and `two` count these two possibilities separately. `memberships` counts observations of cities within edges. A city may contribute to several edges. This differs from the deduplicated expansions used in each city's graph.

For each outcome and margin, subtract the percentage of shared cities with an event on other overlaps from that on overlaps with intermediate means, within each fit. Take the median of these 45 differences. It need not equal the difference of the separate medians. Recompute both edge status and reversals for every GDP-stratified draw. Exclude a fit from that draw if either group of edges is empty. In the main quintile-stratified analysis this excludes 125 of 449,955 permuted fits for the service share and one for service revenue. All observed contrasts in the main analysis use all 45 fits. `p_holm` in `transition_peer_null.csv` corrects the eight upper-tail probabilities jointly.

The relative gap is zero without a reversal. Otherwise it is the smaller absolute leave-one-out gap divided by the city's own outcome. Both gaps must exceed the specified margin in the same expansion. The earlier `dim_5pct` statistic allows any two sets and answers a different question. In the four-indicator refits, `within` keeps the full parent and takes its nearest peers for the smaller group. `national` uses nested sets of nationwide neighbors. Both use Euclidean distances over 45 inputs and exclude the focal city. The balanced comparison rate averages over repeats of a size pair, then distinct size pairs per city and finally cities.

## Additional transition checks

The additional scripts import the same preprocessing and comparison functions as the main analyses. All city IDs in the tables are one-based. The case of Rizhao in Figure 4g uses service revenue in the 12-indicator holdout. Figure 8f uses industrial revenue in the four-indicator refit.

| Files in tables | Interpretation |
| --- | --- |
| service_case.csv, service_groups.csv | Service revenue for each of the 15 shared cities, its position relative to the two exclusive means and group profiles in the 34/44 example. |
| service_influence.csv | Hold memberships fixed and remove each added peer once from Rizhao's expanded set. The shared mean stays fixed. |
| service_city_counts.csv, service_by_fit.csv | Counts for each city in each fit, including zeros, and the fit-level summaries. Columns ending in 5pct impose the two-sided margin. The individual position check uses at least three per set. Reversal statistics use at least five. |
| shared_recurrence.csv | Co-membership in any node, coincident best matches and retention of the entire original shared set in two distinct matched nodes. |
| service_neighbors.csv | Matched peer counts under the general comparison rule, using 39 retained columns for distances in the service analysis in Table 7. |
| grid_memberships.csv | Nine covers with one group per distinct nonempty extended cell. Same 39-input projection as the clustered service networks. No seed variation. |
| transition_robustness.csv | Alternative tests for all four outcomes. Select permutations=9999 for the paper. The 1999 rows reproduce the initial draws. |

The numerator for intermediate_pct counts edges with a strictly intermediate shared mean. For city_edge_pp each shared city contributes once per qualifying edge. For equal_city_pp first average events within a city and type of edge, then average the city rates of each type. For within_city_pp use only cities observed in both types. The latter two reclassify the eligible cities in every permutation. The difference is the rate for intermediate edges minus the rate for the remaining edges, in percentage points. Fewer eligible cities in the paired analysis may change the population represented. A fit with no estimable difference is omitted from that draw. positive_fits counts positive observed statistics and fewest_fits gives the minimum number of usable fits per permutation.

For each stratification, the seeded generator first produces 1,999 global draws and then the 1,999 draws within strata, in block order. It repeats this sequence with 8,000 further draws. All models at a given stratification use identical assignments. The 1,999- and 9,999-draw summaries appear in separate rows for traceability. Only the extended sample of 9,999 is used in the paper. Apply the upper-tail plus-one correction and Holm adjustment separately within each design, scheme, weighting rule and draw count. There are four outcomes for the intermediate test and eight outcome-by-margin combinations for each reversal test. The different designs need not have the same eligible edges. Their individual null tests do not compare methods directly.

The gdp5, gdp10 and gdp20 strata split cities in ascending GDP per capita order into equal-frequency groups. The gdp5_region scheme crosses national quintiles with four regions, using the first two digits of each city's administrative code. The eastern codes are 11, 12, 13, 31, 32, 33, 35, 37, 44 and 46. Central codes are 14, 34, 36, 41, 42 and 43. Western codes are 15, 45, 50, 51, 52, 53, 54, 61, 62, 63, 64 and 65. Northeastern codes are 21, 22 and 23. The sample sizes are 86, 80, 91 and 34. A singleton stratum remains fixed.

## Spatial analysis

The administrative area centroids in the separate supplement were derived from the local city boundary file matched by administrative code. Its geographic coordinates were treated as approximate WGS84. Polygons were projected to Lambert azimuthal equal-area centered at 105° E, 35° N. After geometry repair where needed, the area centroids were transformed back and rounded to six decimals. These locations represent jurisdictions. The distance calculation uses a sphere of radius 6,371.0088 km.

The concentration test permutes locations globally with seed 620427 and counts distances at or below the observed group mean. Moran's I uses row-standardized weights for the nearest 4, 8 or 12 eligible cities by geographic distance. Permute rates at fixed locations using seeds 620428 and 620429 and compare absolute deviations from the randomization expectation. Both procedures use 9,999 draws and the plus-one correction. Holm adjustment applies separately to the 40 distance tests and the six autocorrelation tests.

## Verification

`analyze.py` matches the 984 original reference comparisons and all 270 original fit and threshold combinations against Table 10 inputs. `cuts.py` checks the identity, component criterion, spectral bounds and the degree sum in (12). `verify.py` directly computes leave-one-out comparisons and the first detection dimensions. It checks all 90 first Betti numbers and 2,221 deletion cases with GUDHI. It also verifies the covariance and angle in (14) for the reference sizes and runs four Gaussian simulations. The 134,568 comparisons and 17,875 city records count observations within fits. `verify_extensions.py` checks reference means, city identities, distance calculations, the two expansions on each qualifying edge and the paired reversal contrasts against separate calculations.

`verify_service.py` compares the extended permutations with the main tests and the independent scalar calculations with the vectorized statistics. It checks one-at-a-time peer removals, the matched nodes, the city counts, the nine unclustered covers, peer counts for the service analysis and the two sector-share totals flagged in Appendix A.1.
