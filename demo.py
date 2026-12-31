"""Fit adaptive Mapper and check benchmark reversals on invented observations."""
from collections import defaultdict
from itertools import combinations
from statistics import fmean

from reproduce import (PCA, cluster_function, cover, fit, make_graph, nerve,
                       np, nx, threadpool_limits)
from peer_reversals import comparisons


def local_cut(rows, nodes):
    """Return the numbers of comparisons, reversals and the Laplacian energy."""
    graph = nx.Graph()
    for row in rows:
        common = frozenset(map(int, row["shared_ids"].split()))
        parent = nodes[row["expanded_node"]]
        for group, field in [(common, "shared_peer_mean"), (parent, "expanded_peer_mean")]:
            sign = int(np.sign(row["industrial_revenue"] - row[field]))
            if not sign:
                raise ValueError("This example requires nonzero comparisons.")
            graph.add_node(group, sign=sign)
        graph.add_edge(common, parent)
    order = list(graph)
    s = np.array([graph.nodes[u]["sign"] for u in order])
    energy = int(s @ (nx.laplacian_matrix(graph, nodelist=order) @ s))
    flips = sum(row["above_to_below"] + row["below_to_above"] for row in rows)
    assert graph.number_of_edges() == len(rows)
    assert energy == 4 * flips
    return len(rows), flips, energy


def example(show_case=False):
    rng = np.random.default_rng(43)
    x = rng.normal(size=(120, 6))
    x = (x - x.mean(axis=0)) / x.std(axis=0)
    y = dict(enumerate(100 + 20 * rng.normal(size=len(x)), 1))
    lens = PCA(n_components=2, svd_solver="full").fit_transform(x)
    cells = cover(lens, 3, 0.25, "frequency")
    nodes, _ = fit(cells, cluster_function(x), 42, "local")
    graph = make_graph(nodes)
    _, betti = nerve(nodes, full=True)
    assert set().union(*nodes.values()) == set(y)
    assert nx.number_connected_components(graph) == betti[0]

    # Use the same three-group criterion as the paper. Here the outcome is synthetic.
    intermediate = []
    for a, b in combinations(nodes.values(), 2):
        groups = (a - b, a & b, b - a)
        if min(map(len, groups)) >= 3:
            left, shared, right = (fmean(y[i] for i in group) for group in groups)
            intermediate.append(min(left, right) < shared < max(left, right))

    by_city = defaultdict(list)
    for row in comparisons(nodes, y):
        if row["shared"] >= 5:
            by_city[row["city_id"]].append(row)
    if show_case:
        for case in by_city.get(76, []):
            if case["expanded_node"] == 9 and case["shared"] == 5:
                print("City 76: {industrial_revenue:.2f}, shared peer mean "
                      "{shared_peer_mean:.2f}, node 9 peer mean {expanded_peer_mean:.2f}".format(**case))
    totals = [local_cut(rows, nodes) for rows in by_city.values()]
    count, flips, energy = map(sum, zip(*totals))
    return dict(cities=len(x), nodes=len(graph), edges=graph.number_of_edges(),
                b0=betti[0], b1=betti[1], qualifying=len(intermediate),
                intermediate=sum(intermediate), comparisons=count,
                reversals=flips, energy=energy)


if __name__ == "__main__":
    print("Synthetic example (no yearbook data)")
    with threadpool_limits(limits=1):
        result = example(show_case=True)
    print("Mapper: {cities} cities, {nodes} nodes, {edges} edges, "
          "Betti numbers b0={b0}, b1={b1}".format(**result))
    print("Intermediate overlaps: {intermediate}/{qualifying}".format(**result))
    print("Reversals: {reversals}/{comparisons} comparisons".format(**result))
    print("Laplacian identity verified for each eligible city. "
          "Total energy = {energy} = 4 x {reversals}.".format(**result))
