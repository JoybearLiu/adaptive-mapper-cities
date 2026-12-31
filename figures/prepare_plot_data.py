"""Extract the rows and columns needed for the eight paper figures."""
import argparse
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_SOURCE = HERE.parent
REF = "frequency_local_5_20_42"
SENS = "sensitivity/tables/"
METRICS = ("edge_J_vs_rate", "edge_J_given_size", "city_mean_J_vs_rate",
           "mean_J_rate_given_T_sizes")


def extract(root):
    data = {}

    def select(name, fields, keep=None):
        with (root / name).open(encoding="utf-8-sig", newline="") as stream:
            rows = [{k: row[k] for k in fields.split()}
                    for row in csv.DictReader(stream) if keep is None or keep(row)]
        if not rows:
            raise ValueError(f"No figure data selected from {name}")
        data[name] = rows

    def adaptive(row):
        return row["mode"] == "frequency" and row["method"] == "local"

    select("input/scores.csv", "id PC1 PC2")
    select("input/indicators.csv", "code")
    select("tables/nodes.csv", "node size urban urban_rank tertiary_rank gdp_rank")
    select("tables/layout.csv", "node x y")
    select("tables/edges.csv", "u v shared cities")
    select("tables/grids.csv", "run pc1 pc2 base extended k",
           lambda r: r["run"] in (REF, "width_local_5_20_42"))
    select("tables/nerve.csv", "dimension nodes common_cities",
           lambda r: r["dimension"] == "2")
    select("tables/triangle_summary.csv", "reference reference_state")
    select("tables/peer_reversal_details.csv",
           "city shared_ids expanded_node industrial_revenue shared_peer_mean expanded_peer_mean",
           lambda r: r["city"] == "Ningbo")
    select("tables/runs.csv", "mode method r g seed b0 b1 pair_jaccard", adaptive)
    ranges = " ".join(key + "_" + agg for key in ("b0", "b1", "pair_jaccard")
                      for agg in ("min", "median", "max"))
    select("tables/designs.csv", "mode method r g across_seed_jaccard " + ranges, adaptive)
    select(SENS + "edges.csv", "run design u v J rate", lambda r: r["run"] == REF)
    select(SENS + "by_fit.csv", "design run " + " ".join(METRICS))
    select(SENS + "associations.csv", "design metric reference minimum q25 median q75 maximum",
           lambda r: r["metric"] in METRICS)
    select(SENS + "dimension_by_fit.csv", "design run pair_first")
    select(SENS + "permutation_summary.csv", "variant aggregation statistic shuffle null_median p_two",
           lambda r: (r["variant"], r["aggregation"], r["statistic"]) ==
           ("refit", "median45", "edge_J"))
    select(SENS + "permutation_draws.csv", "replicate refit_edge_J_shuffle refit_edge_J_GDP5")
    cuts = SENS + "cuts_by_city.csv"
    select(cuts, "design run city city_id vertices edges flips energy",
           lambda r: r["run"] == REF and (r["design"], r["city"]) in
           {("original", "Ningbo"), ("refit", "Rizhao"), ("refit", "Ganzhou")})
    ids = {r["city_id"] for r in data[cuts] if r["design"] == "refit"}
    members = SENS + "refit_memberships.csv"
    select(members, "run node members",
           lambda r: r["run"] == REF and bool(ids.intersection(r["members"].split())))
    peers = {i for r in data[members] for i in r["members"].split()}
    select(SENS + "transition_null.csv", "metric median45 q025 null_median q975",
           lambda r: (r["design"], r["minimum"], r["scheme"]) == ("local", "3", "gdp5"))
    select(SENS + "service_case.csv", "city_id service_revenue left_mean shared_mean right_mean between_exclusive")
    select(SENS + "transition_example.csv", "city_id reversals")
    select(SENS + "transition_peers.csv", "run intermediate any_pct margin5_pct")
    select("input/reference.csv", "node members", lambda r: r["node"] in {"56", "59"})
    ids = {i for r in data["input/reference.csv"] for i in r["members"].split()}
    select("input/profiles.csv", "id industrial_revenue service_revenue gdp",
           lambda r: r["id"] in peers | ids)
    select(SENS + "spatial_groups.csv", "node distance_km null_mean p_holm")
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", type=Path, default=DEFAULT_SOURCE,
                        help="Directory containing input/, tables/ and sensitivity/")
    parser.add_argument("--check", action="store_true",
                        help="Compare the saved figure inputs to the analysis without writing.")
    args = parser.parse_args()
    target = HERE / "plot_data.json"
    try:
        data = extract(args.source)
    except FileNotFoundError as exc:
        parser.error(f"Missing {exc.filename}. Stage paper inputs and build results first.")
    if args.check:
        if json.loads(target.read_text(encoding="utf-8")) != data:
            raise SystemExit("The figure inputs differ from this analysis.")
        print("All figure inputs match the analysis.")
    else:
        target.write_text(json.dumps(data, ensure_ascii=False, separators=(",", ":")) + "\n",
                          encoding="utf-8")
        print("Saved", len(data), "table extracts in", target.name)
