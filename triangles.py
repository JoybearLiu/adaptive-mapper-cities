"""Test unfilled triangles of the reference nerve and their node matches.

Each test starts from the original complex for the fit. Only the joint rank
test at the end adds more than one triangle to the same complex.
"""
from reproduce import OUT, read, write, nerve, make_graph
from collections import defaultdict, Counter
from itertools import combinations
import csv
import json
import networkx as nx

REFERENCE = "frequency_local_5_20_42"

def rows(name):
    with (OUT / name).open(encoding="utf-8", newline="") as src:
        yield from csv.DictReader(src)

def joined(values):
    return " ".join(map(str, values))

def betti1(tree):
    tree.compute_persistence(homology_coeff_field=2, persistence_dim_max=True)
    return tree.betti_numbers()[1]

def main():
    ref = {int(r["node"]): set(map(int, r["members"].split()))
           for r in read("reference.csv")}
    graph = make_graph(ref)
    triples = sorted(t for t in combinations(ref, 3)
                     if all(graph.has_edge(i, j) for i, j in combinations(t, 2))
                     and not set.intersection(*(ref[i] for i in t)))
    assert len(triples) == 20
    # Three faces through node 62 have the indicated cycle as their boundary.
    assert (35, 37, 51) in triples
    assert all(ref[i] & ref[j] & ref[62] for i, j in combinations((35, 37, 51), 2))

    runs = [r["run"] for r in rows("runs.csv")
            if r["mode"] == "frequency" and r["method"] == "local"]
    nodes = {run: {} for run in runs}
    matches = {run: {} for run in runs}
    for r in rows("memberships.csv"):
        if r["run"] in nodes:
            nodes[r["run"]][int(r["node"])] = set(map(int, r["members"].split()))
    for r in rows("matches.csv"):
        if r["run"] in matches:
            matches[r["run"]][int(r["reference"])] = (
                int(r["matched"]), float(r["jaccard"]))
    assert len(runs) == 45 and nodes[REFERENCE] == ref

    data = defaultdict(list)
    for run in runs:
        members = nodes[run]
        st, b = nerve(members)
        for t in triples:
            idx, similarities = zip(*(matches[run][i] for i in t))
            sets = [members[i] for i in idx]
            after = None
            if len(set(idx)) < 3:
                state = "merged"
            elif not all(a & bset for a, bset in combinations(sets, 2)):
                state = "missing_edge"
            elif set.intersection(*sets):
                state = "filled"
            else:
                test = st.copy()
                test.insert(idx)
                after = betti1(test)
                assert b[1] - after in (0, 1)
                state = "nonzero" if b[1] > after else "boundary"
            data[t].append(dict(reference=joined(t), run=run, matched=joined(idx),
                                min_jaccard=min(similarities), state=state,
                                b1=b[1], b1_with_face=after))
    write("triangle_matches.csv", (x for t in triples for x in data[t]))
    summary = []
    for t, records in data.items():
        counts = Counter(r["state"] for r in records)
        reference = next(r for r in records if r["run"] == REFERENCE)
        summary.append(dict(reference=joined(t), reference_state=reference["state"],
                            merged=counts["merged"], missing_edge=counts["missing_edge"],
                            filled=counts["filled"], boundary=counts["boundary"],
                            nonzero=counts["nonzero"],
                            nonzero_min_jaccard_ge_half=sum(r["state"] == "nonzero"
                                  and r["min_jaccard"] >= 0.5 for r in records)))
    write("triangle_summary.csv", summary)
    base, b = nerve(ref, full=True)
    for t in triples:
        base.insert(t)
    residual = betti1(base)
    nonzero = sum(r["reference_state"] == "nonzero" for r in summary)
    report = dict(unfilled=len(triples), nonzero=nonzero, b1=b[1],
                  b1_all_triangles_filled=residual, triangle_span=b[1]-residual)
    assert nonzero == b[1] - residual == 8
    example = [r["run"] for r in data[16, 21, 39] if r["state"] == "nonzero"]
    assert example == [f"frequency_local_5_20_{s}" for s in range(42, 47)]
    (OUT / "triangle_rank.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print("Triangle tests", report, "across", len(runs), "adaptive fits")

if __name__ == "__main__":
    main()
