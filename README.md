# Adaptive Mapper for cities

**Mapping Transitions Between Urban Socioeconomic Profiles in China with Adaptive Mapper**

Yiyang Hu, Yunan He and Jian Liu · Chongqing University of Technology

When a city belongs to two groups, does its assessment change when the peer group expands? This repository builds overlapping groups with Mapper, computes the homology of their nerve, and measures how often the sign of a city’s comparison with its peers reverses.

![Synthetic observations, the resulting Mapper network and a comparison that reverses](docs/example.png)

In this simulation, city 76 scores 100.02. It falls below its four shared peers’ mean of 105.29 and above the mean of 92.80 after expanding to node 9. The first panel shows the base grid before extension. The highlighted nodes in the network contain city 76, with node 9 in rust.

## Try the synthetic example

Use a fresh Python 3.13 environment. The study was tested with Python 3.13.9. Run the following commands from the repository root.

```sh
python -m pip install -r requirements.txt
python demo.py
python -m unittest discover -s tests -v
```

The demo generates 120 observations with six features and a separate outcome. It fits local clusters on a 3 × 3 cover, counts intermediate overlaps and checks the graph Laplacian identity for every eligible observation. It requires no study files. On the reference environment it gives 37 nodes, 137 edges and 14 reversals in 106 comparisons. Numerical libraries can affect cluster assignments.

For a focal city, a vertex in its comparison graph is a peer group. An edge expands an overlap to one of its parent groups. Each sign compares the city’s outcome with the mean of the **other** members. For $T_i>0$ comparisons with no ties, the reversal fraction is

$$R_i = \frac{s_i^{\mathsf T} L(G_i) s_i}{4T_i}.$$

An edge with opposite signs contributes four to the numerator. The synthetic demo checks this calculation against direct counts.

## Reproduce the study

The paper uses a 2024 cross-section of 291 cities. A transition means that the shared group’s mean lies strictly between the two exclusive group means on the indicator being tested. This describes differences between groups in the same year.

**Data access.** The public repository contains the code, [source register](docs/supplementary_sources.csv) and checksums. The processed city observations, geographic coordinates, map exports and archived results are separate. The analysis starts after source collection and unit conversion. The principal source is the *China City Statistical Yearbook 2025*. For questions about access to the processed supplement, contact the corresponding author, [Jian Liu](mailto:liujian@cqut.edu.cn). Redistribution is subject to the applicable source terms.

With an authorized copy of `Reproduction.zip`, replace the example path below with the path to the ZIP or its extracted `Reproduction` directory. Choose one workflow per clean checkout.

**Rebuild from the ten processed input files**

```sh
python prepare_data.py /path/to/Reproduction.zip
python run_all.py
```

The full run writes 24 files under `tables/` and 42 under `sensitivity/tables/`. It includes 195 Mapper fits, nine unclustered covers, 9,999 draws for the transition tests and 1,999 for the industrial correlation tests. The final message is `All checks passed.` Running again replaces generated tables.

**Check existing results without refitting**

```sh
python prepare_data.py /path/to/Reproduction.zip --with-results
python run_all.py --check
```

The importer verifies [SHA-256 checksums](docs/manifest.json) before copying the selected files. It skips identical files and refuses to replace a differing file. The quick check regenerates two graph-cut tables. Both workflows run offline once dependencies and inputs are in place. Leave assertions enabled.

## Navigate the results

| Question | Where to look |
| --- | --- |
| How are the cover and local cluster counts chosen? | [Mapper implementation](reproduce.py) and [analysis guide](docs/analysis.md) |
| Which triangles represent nonzero classes? | [Triangle tests](triangles.py) and `tables/triangle_summary.csv` |
| How often does a benchmark reverse? | [Peer comparisons](peer_reversals.py) and [cut identity](sensitivity/cuts.py) |
| Do the findings persist under alternative peer groups and permutations? | [Sensitivity guide](sensitivity/README.md) and `sensitivity/tables/transition_robustness.csv` |
| How are the figures generated? | [Plotting instructions](figures/README.md) |

The reference network has 69 nodes, 192 edges, nine components and first Betti number 10. For the service revenue analysis with 12 indicators withheld, the median share of eligible overlaps with intermediate means is 57.9%. The median paired difference in reversal rates is 14.2 percentage points. The latter uses a minimum of five cities per set. See the sensitivity guide for the distinct denominators and weighting rules.

## Citation and use

Please cite the study above and identify the code revision used. [CITATION.cff](CITATION.cff) provides the software metadata. The repository does not grant an open-source license. For reuse permissions, contact the authors. Third-party packages and source materials retain their own terms.
