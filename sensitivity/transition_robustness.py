"""Weighting, spatial strata and a grid-only baseline for the 12-indicator design."""
from itertools import combinations, product
import numpy as np
from threadpoolctl import threadpool_limits

from topology import N, SUPP, profiles, gdp, read, save, indicator
from transitions import METRICS, PILOT, DRAWS, SEED, assignments, holdouts, rates_by_batch
from transition_permutations import edge_groups, contrast
from transition_fits import inputs, PCA, rp


def covers(features, local):
    """Use one group per distinct nonempty extended cell. No random starts."""
    lens = PCA(n_components=2, svd_solver="full").fit_transform(features)
    networks, rows = {}, []
    for r, g in product((4, 5, 6), (15, 20, 25)):
        cells = rp.cover(lens, r, g / 100, "frequency")
        unique = dict.fromkeys(frozenset(cell) for cell in cells if cell)
        nodes = dict(enumerate(unique, 1))
        assert set().union(*nodes.values()) == set(range(N))
        for seed in range(42, 47):
            run = f"frequency_local_{r}_{g}_{seed}"
            assert all(any(a <= b for b in nodes.values()) for a in local[run].values())
        key = f"frequency_grid_{r}_{g}"
        networks[key] = nodes
        for node, ids in nodes.items():
            rows.append(dict(run=key, node=node, members=" ".join(str(i+1) for i in sorted(ids))))
    save("grid_memberships.csv", rows)
    return networks


def geography():
    # National Bureau of Statistics four-region grouping by provincial code.
    codes = {"east": (11,12,13,31,32,33,35,37,44,46), "central": (14,34,36,41,42,43),
             "west": (15,45,50,51,52,53,54,61,62,63,64,65), "northeast": (21,22,23)}
    region = {code:k for k, group in codes.items() for code in group}
    cities = [r for r in read(SUPP/"input"/"city_regions.csv") if r["id"]]
    assert [r["city"] for r in cities] == [r["city"] for r in profiles]
    return np.array([region[int(r["adcode"][:2])] for r in cities])


def strata():
    rank = np.argsort(gdp, kind="stable")
    groups = {f"gdp{k}":np.array_split(rank, k) for k in (5,10,20)}
    loc = geography()
    groups["gdp5_region"] = [g[loc[g] == region] for g in groups["gdp5"]
                             for region in ("east","central","west","northeast")]
    return groups


def effects(groups, values):
    """Run both equal-city estimates on the identical permutations and endpoints."""
    mat, n, edges, ci = groups
    cities, code = np.unique(ci, return_inverse=True)
    means = (mat @ values) / n
    a, o, b = np.round(means[::3], 9), np.round(means[1::3], 9), np.round(means[2::3], 9)
    first = ((a-o)*(b-o) < 0)[edges, :]
    y = values[ci, :]
    left, shared, right = [np.round((means[ix, :]-y)*n[ix]/(n[ix]-1), 9)
                           for ix in (3*edges, 3*edges+1, 3*edges+2)]
    width, size = y.shape[1], len(cities)
    flat = code[:,None]*width + np.arange(width)

    def totals(mask):
        return np.bincount(flat[mask], minlength=size*width).reshape(size, width)

    n1 = totals(first)
    n0 = np.bincount(code)[:,None] - n1
    common = (n1 > 0) & (n0 > 0)
    k1, k0, kc = (n1 > 0).sum(0), (n0 > 0).sum(0), common.sum(0)
    result = []
    for frac in (0., .05):
        t = y*frac
        case = ((shared < -t) & (np.maximum(left, right) > t)) | (
                (shared > t) & (np.minimum(left, right) < -t))
        r1 = totals(case & first)/np.maximum(n1, 1)
        r0 = totals(case & ~first)/np.maximum(n0, 1)
        diff = r1.sum(0)/np.maximum(1, k1) - r0.sum(0)/np.maximum(1, k0)
        paired = ((r1-r0)*common).sum(0)/np.maximum(1, kc)
        result.extend((np.where((k1 > 0) & (k0 > 0), 100*diff, np.nan),
                       np.where(kc > 0, 100*paired, np.nan)))
    return np.stack(result)


def summarize(design, scheme, statistic, values):
    # Shape is outcome (or outcome x margin), fit, observed + replicates.
    result = []
    assert values.shape[0] in (4,8) and values.shape[2] == DRAWS+1
    available = np.isfinite(values).sum(axis=1)
    assert available.min() > 0
    observed = np.nanmedian(values, axis=1)
    for count in (PILOT, DRAWS):
        rows = []
        for j, (value, *null) in enumerate(observed[:, :count+1]):
            exceed = int(np.count_nonzero(np.array(null) >= value-1e-10))
            lo, med, hi = np.quantile(null, [.025,.5,.975])
            if len(values) == 4:
                metric, margin = METRICS[j], ""
            else:
                metric, margin = METRICS[j//2], 5*(j%2)
            rows.append(dict(design=design, scheme=scheme, statistic=statistic, metric=metric,
                             margin_pct=margin, seed=SEED, permutations=count, fits=values.shape[1],
                             observed_fits=available[j,0], fewest_fits=available[j,1:count+1].min(),
                             positive_fits=int((values[j,:,0]>1e-10).sum()), observed=value,
                             null_median=med, q025=lo, q975=hi, exceedances=exceed,
                             p_upper=(1+exceed)/(1+count)))
        adj = 0.
        for j, row in enumerate(sorted(rows, key=lambda x:x["p_upper"])):
            adj = max(adj, min(1., (len(rows)-j)*row["p_upper"]))
            row["p_holm"] = adj
        result.extend(rows)
    return result


def test(design, networks, scheme, take):
    print("Testing", design, scheme, flush=True)
    mid, rev = [], []
    for nodes in networks.values():
        sets = [s for a,b in combinations(nodes.values(), 2) if min(len(a-b),len(a&b),len(b-a)) >= 3
                for s in (a-b,a&b,b-a)]
        mid.append((indicator(sets), np.array(list(map(len,sets)))[:,None]))
        rev.append(edge_groups(nodes))
    transitions, ordinary, weighted = [], [], []
    for metric in METRICS:
        x = np.array([float(r[metric]) for r in profiles])
        v = np.ascontiguousarray(x[take.T])
        transitions.append(np.stack([100*rates_by_batch(mat,n,v) for mat,n in mid]))
        chunks = np.array_split(v, 40, axis=1)

        def by_fit(fun):
            return np.stack([np.concatenate([fun(group,p) for p in chunks], axis=1)
                             for group in rev], axis=1)

        ordinary.append(by_fit(contrast))
        if design == "local" and scheme == "gdp5":
            weighted.append(by_fit(effects))
    rows = summarize(design, scheme, "intermediate_pct", np.stack(transitions))
    rows += summarize(design, scheme, "city_edge_pp", np.concatenate(ordinary))
    if weighted:
        scores = np.concatenate(weighted)
        for k, name in enumerate(("equal_city_pp","within_city_pp")):
            rows += summarize(design, scheme, name, scores[k::2])
    for r in rows:
        if r["metric"] == "service_revenue" and r["permutations"] == DRAWS:
            print(r["statistic"],r["margin_pct"],r["observed"],r["null_median"],r["p_holm"],flush=True)
    return rows


def main():
    models = holdouts()
    models["grid"] = covers(inputs()[-1], models["local"])
    rows = []
    for scheme, blocks in strata().items():
        take = np.vstack((np.arange(N), assignments(blocks)[DRAWS:]))
        for design in (models if scheme == "gdp5" else ["local"]):
            rows.extend(test(design, models[design], scheme, take))
    save("transition_robustness.csv", rows)


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
