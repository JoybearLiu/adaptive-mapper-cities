"""Rebuild two sets of covers without output, sector shares or enterprise revenues."""
from itertools import product
from refit import raw_matrix, preprocess, rp, PCA, np, save, threadpool_limits


def inputs():
    labels, ids, X = raw_matrix()
    drop = {i for i in ids if labels[i].startswith(("2-6 ", "2-7 ", "2-13 ", "2-14 ", "2-15 "))}
    assert drop == set("PQRSTU") | {"AG","AH","AI","AJ","AK","AL"}
    cols = [i for i,k in enumerate(ids) if k not in drop]
    selected, features = preprocess(X[:,cols])
    kept = [ids[cols[j]] for j in selected]
    assert len(kept) == 39
    return labels, ids, drop, kept, features


def main():
    labels, ids, drop, kept, features = inputs()
    print("Transition checks:", features.shape, "features", kept, flush=True)
    save("transition_screen.csv", [dict(column=k, label=labels[k], withheld=int(k in drop),
                                        kept=int(k in kept)) for k in ids])
    lens = PCA(n_components=2, svd_solver="full").fit_transform(features)
    cluster = rp.cluster_function(features)
    out = []
    for r,g,s in product((4,5,6), (15,20,25), range(42,47)):
        cells = rp.cover(lens,r,g/100,"frequency")
        for rule in ("local","fixed"):
            nodes,_ = rp.fit(cells,cluster,s,rule)
            assert set().union(*nodes.values())==set(range(1,292))
            for k,v in nodes.items():
                out.append(dict(rule=rule, run=f"frequency_{rule}_{r}_{g}_{s}",
                                node=k, members=" ".join(map(str,sorted(v)))))
        if s==46:
            print("Completed local and fixed", r,g, flush=True)
    save("transition_memberships.csv",out)


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
