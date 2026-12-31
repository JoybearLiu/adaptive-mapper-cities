"""Profile transitions in overlapping city groups, including twelve-indicator holdout fits."""
from collections import defaultdict
from itertools import combinations
import numpy as np
from topology import OUT, N, profiles, gdp, read, save, memberships, indicator

SEED = 520427
PILOT = 1999
DRAWS = 9999
METRICS = ("tertiary", "gdp", "industrial_revenue", "service_revenue")


def holdouts():
    groups = {"local":defaultdict(dict), "fixed":defaultdict(dict)}
    for row in read(OUT/"transition_memberships.csv"):
        nodes = groups[row["rule"]][row["run"]]
        nodes[int(row["node"])] = frozenset(int(x)-1 for x in row["members"].split())
    assert len(groups["local"]) == len(groups["fixed"]) == 45
    for fits in groups.values():
        for ns in fits.values():
            assert set().union(*ns.values()) == set(range(N))
    return groups


def assignments(groups=None):
    """Continue the initial draws without changing their order or assignments."""
    if groups is None:
        groups = np.array_split(np.argsort(gdp, kind="stable"), 5)
    assert np.array_equal(np.sort(np.concatenate(groups)), np.arange(N))
    rng = np.random.default_rng(SEED)
    global_draws, stratified_draws = [], []
    for count in (PILOT, DRAWS - PILOT):
        global_draws.append(np.array([rng.permutation(N) for _ in range(count)]))
        stratified = np.tile(np.arange(N), (count,1))
        for group in groups:
            if len(group) > 1:
                stratified[:,group] = [rng.permutation(group) for _ in range(count)]
        stratified_draws.append(stratified)
    return np.vstack(global_draws + stratified_draws)


def rates_by_batch(mat, n, vals):
    # Limit the size of the edge-by-permutation matrix during an extended run.
    blocks = []
    for start in range(0, vals.shape[1], 2048):
        means = np.round((mat @ vals[:, start:start+2048]) / n, 9)
        left, common, right = means[::3], means[1::3], means[2::3]
        mid = (left-common)*(right-common) < 0
        blocks.append(mid.mean(axis=0))
    return np.concatenate(blocks)


def main():
    # The same permutations are used for all networks and both clustering rules.
    perm = assignments()
    Y = np.array([[float(r[k]) for k in METRICS] for r in profiles])
    assert np.isfinite(Y).all()
    vals = np.ascontiguousarray(np.column_stack([Y]+[x[perm].T for x in Y.T]))
    fits, examples, summary = [], [], []
    for design,networks in dict(original=memberships("original"), **holdouts()).items():
        for cutoff in (3,5):
            all_rates = []
            for run,nodes in networks.items():
                sets, keys = [], []
                for u,v in combinations(sorted(nodes),2):
                    a,b = nodes[u],nodes[v]
                    parts = (a-b, a&b, b-a)
                    if min(map(len,parts)) >= cutoff:
                        sets.extend(parts)
                        keys.append((u,v))
                assert keys
                # Round only to remove numerical noise at exact ties.
                mat = indicator(sets)
                n = np.array(list(map(len,sets)))[:,None]
                means = np.round((mat @ Y) / n, 9)
                left,common,right = means[::3],means[1::3],means[2::3]
                mid = (left-common)*(right-common) < 0
                rates = mid.mean(axis=0)
                if design != "original":
                    all_rates.append(rates_by_batch(mat, n, vals))
                base = dict(design=design, run=run, minimum=cutoff, edges=len(keys))
                for j,metric in enumerate(METRICS):
                    fits.append(dict(**base, metric=metric, intermediate=int(mid[:,j].sum()),
                                     fraction=rates[j]))
                if cutoff==3 and run.endswith("_5_20_42"):
                    for i,(u,v) in enumerate(keys):
                        a,c,b = sets[3*i:3*i+3]
                        for j,metric in enumerate(METRICS):
                            examples.append(dict(design=design, run=run, u=u, v=v, metric=metric,
                                                 left=len(a), shared=len(c), right=len(b),
                                                 left_mean=left[i,j], shared_mean=common[i,j],
                                                 right_mean=right[i,j], intermediate=int(mid[i,j])))
            if design=="original":
                continue  # The original fit uses tertiary share directly.
            m = np.median(np.stack(all_rates),axis=0)
            for h,metric in enumerate(METRICS):
                for i,scheme in enumerate(("all","gdp5")):
                    j = len(METRICS)+(2*h+i)*DRAWS
                    null = m[j:j+DRAWS]
                    p = (1+np.count_nonzero(null>=m[h]-1e-12))/(1+DRAWS)
                    lo,med,hi = np.quantile(null,[.025,.5,.975])
                    summary.append(dict(design=design, metric=metric, minimum=cutoff, scheme=scheme,
                                        seed=SEED, permutations=DRAWS, median45=m[h], null_median=med,
                                        q025=lo, q975=hi, p_upper=p))
    # Holm within each rule, cutoff and permutation scheme (four indicators).
    for d in ("local","fixed"):
        for k in (3,5):
            for s in ("all","gdp5"):
                family = [v for v in summary if (v["design"],v["minimum"],v["scheme"])==(d,k,s)]
                assert len(family)==len(METRICS)
                adj = 0.
                for j,v in enumerate(sorted(family, key=lambda x:x["p_upper"])):
                    adj = max(adj, min(1., (len(family)-j)*v["p_upper"]))
                    v["p_holm"] = adj
                    print(d,k,s,v["metric"],v["median45"],v["null_median"],v["p_upper"],adj)
    save("transition_edges.csv",examples)
    save("transition_rates.csv",fits)
    save("transition_null.csv",summary)


if __name__ == "__main__":
    main()
