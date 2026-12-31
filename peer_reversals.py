"""Compare peers in a node intersection with peers in each larger endpoint.

Run after reproduce.py, or on locally staged tables with Python 3.10+.
The analysis uses only the standard library and no fitted node matching.
"""
import csv
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from statistics import fmean, median

ROOT = Path(__file__).resolve().parent
REFERENCE = "frequency_local_5_20_42"
MINIMUM = 5
THRESHOLDS = (3, 4, 5, 6, 8, 10)


def read(filename):
    with (ROOT / filename).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write(filename, rows):
    with (ROOT / "tables" / filename).open("w", encoding="utf-8", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def comparisons(nodes, revenue):
    # Several edges can generate the same intersection and expanded set.
    # Deduplicate by memberships before iterating over the focal cities.
    seen = set()
    for a, b in combinations(sorted(nodes), 2):
        common = nodes[a] & nodes[b]
        if len(common) < min(THRESHOLDS):
            continue
        for endpoint in (a, b):
            full = nodes[endpoint]
            if common == full or (common, full) in seen:
                continue
            seen.add((common, full))
            for i in sorted(common):
                before = fmean(revenue[j] for j in common if j != i)
                after = fmean(revenue[j] for j in full if j != i)
                above_to_below = before < revenue[i] < after
                below_to_above = after < revenue[i] < before
                yield dict(city_id=i, shared=len(common), expanded=len(full),
                           shared_ids=" ".join(map(str, sorted(common))),
                           expanded_node=endpoint, industrial_revenue=revenue[i],
                           shared_peer_mean=before, expanded_peer_mean=after,
                           above_to_below=int(above_to_below),
                           below_to_above=int(below_to_above))


def summarize(rows):
    counts = Counter(row["city_id"] for row in rows)
    affected = {row["city_id"] for row in rows if row["above_to_below"] or row["below_to_above"]}
    down = sum(row["above_to_below"] for row in rows)
    up = sum(row["below_to_above"] for row in rows)
    return dict(eligible=len(counts), cities_reversed=len(affected),
                city_pct=100 * len(affected) / len(counts), comparisons=len(rows),
                reversals=down + up, comparison_pct=100 * (down + up) / len(rows),
                above_to_below=down, below_to_above=up,
                min_per_city=min(counts.values()), max_per_city=max(counts.values()))


def main():
    profiles = {int(row["id"]): row for row in read("input/profiles.csv")}
    revenue = {i: float(row["industrial_revenue"]) for i, row in profiles.items()}
    runs = defaultdict(dict)
    for row in read("tables/memberships.csv"):
        if row["run"].startswith("frequency_local_"):
            runs[row["run"]][int(row["node"])] = frozenset(map(int, row["members"].split()))
    reference = {int(row["node"]): frozenset(map(int, row["members"].split()))
                 for row in read("input/reference.csv")}
    assert len(runs) == 45 and len(revenue) == 291 and runs[REFERENCE] == reference

    per_fit, details = [], []
    for run, nodes in sorted(runs.items()):
        data = list(comparisons(nodes, revenue))
        for minimum in THRESHOLDS:
            rows = [row for row in data if row["shared"] >= minimum]
            per_fit.append(dict(run=run, min_shared=minimum, **summarize(rows)))
            if run == REFERENCE and minimum == MINIMUM:
                details = [dict(city=profiles[row["city_id"]]["city"], **row) for row in rows]

    summary = []
    for minimum in THRESHOLDS:
        fits = [row for row in per_fit if row["min_shared"] == minimum]
        ref = next(row for row in fits if row["run"] == REFERENCE)
        rates = [row["city_pct"] for row in fits]
        summary.append(dict(**ref, fits=len(fits), median_city_pct=median(rates),
                            min_city_pct=min(rates), max_city_pct=max(rates),
                            min_eligible=min(row["eligible"] for row in fits),
                            max_eligible=max(row["eligible"] for row in fits)))

    main_row = next(row for row in summary if row["min_shared"] == MINIMUM)
    assert (main_row["eligible"], main_row["cities_reversed"]) == (192, 49)
    assert (len(details), main_row["above_to_below"], main_row["below_to_above"]) == (984, 71, 37)
    ningbo = {row["expanded_node"]: row for row in details if row["city"] == "Ningbo"}
    assert set(ningbo) == {64, 68} and ningbo[68]["above_to_below"] == 1
    assert ningbo[64]["expanded_peer_mean"] < ningbo[64]["shared_peer_mean"]
    write("peer_reversal_details.csv", details)
    write("peer_reversal_fits.csv", per_fit)
    write("peer_reversal_summary.csv", summary)
    print("Minimum shared, reference cities and comparisons, city percentages across fits")
    for r in summary:
        print(f"{r['min_shared']}  {r['cities_reversed']}/{r['eligible']} ({r['city_pct']:.1f}%)  "
              f"{r['reversals']}/{r['comparisons']} ({r['comparison_pct']:.1f}%)  "
              f"{r['median_city_pct']:.1f}% [{r['min_city_pct']:.1f}, {r['max_city_pct']:.1f}]")


if __name__ == "__main__":
    main()
