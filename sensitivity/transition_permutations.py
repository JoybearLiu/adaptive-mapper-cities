"""GDP-stratified permutations for the contrast in reversal rates by transition status."""
from itertools import combinations

import numpy as np
from topology import profiles, save, indicator
from transitions import assignments, holdouts, METRICS, DRAWS, SEED

MARGINS = (0,5)


def edge_groups(nodes):
    sets = []
    for a,b in combinations(nodes.values(),2):
        if min(len(a-b),len(a&b),len(b-a))>=5:
            sets.extend((a,a&b,b))
    counts = np.array(list(map(len,sets)))[:,None]
    e,i = np.array([(j,i) for j,g in enumerate(sets[1::3]) for i in sorted(g)]).T
    return indicator(sets), counts, e, i


def contrast(groups, outcomes):
    groups_matrix, n, edges, cities = groups
    # Full means have the same ordering relative to the shared mean as the
    # exclusive means. Scale the gaps to recover leave-one-out comparisons.
    means = (groups_matrix @ outcomes) / n
    a,c,b = np.round(means[::3],9), np.round(means[1::3],9), np.round(means[2::3],9)
    intermediate = ((a-c)*(b-c)<0)[edges,:]
    y = outcomes[cities,:]
    diffs = []
    for j in range(3):
        idx = 3*edges+j
        diffs.append(np.round((means[idx,:]-y)*n[idx]/(n[idx]-1),9))
    left,shared,right = diffs
    count = intermediate.sum(axis=0)
    valid = (count>0)&(count<len(cities))
    out = []
    for margin in MARGINS:
        threshold = y*(margin/100)
        up = (shared < -threshold) & (np.maximum(left,right) > threshold)
        down = (shared > threshold) & (np.minimum(left,right) < -threshold)
        event = up | down
        first = (intermediate & event).sum(axis=0)
        second = event.sum(axis=0)-first
        delta = 100*(first/np.maximum(1,count)-second/np.maximum(1,len(cities)-count))
        out.append(np.where(valid,delta,np.nan))
    return np.stack(out)


def main():
    # Use the identical assignments as the intermediate-mean test. Recompute
    # both the classification of each edge and all reversal flags on each draw.
    perm = assignments()[DRAWS:]
    designs = [edge_groups(g) for g in holdouts()["local"].values()]
    rows = []
    for metric in METRICS:
        y = np.array([float(r[metric]) for r in profiles])
        values = np.column_stack([y,y[perm].T])
        deltas = np.stack([np.concatenate([contrast(g,p) for p in np.array_split(values,40,axis=1)],axis=1)
                           for g in designs])
        # A fit is comparable only if it contains both types of edges.
        available = np.isfinite(deltas).sum(axis=0)
        assert available.min()>0
        for j,margin in enumerate(MARGINS):
            observed,*null = np.nanmedian(deltas[:,j,:],axis=0)
            q025,med,q975 = np.quantile(null,[.025,.5,.975])
            p = (1+np.count_nonzero(np.array(null)>=observed-1e-10))/(1+DRAWS)
            rows.append(dict(metric=metric,margin_pct=margin,seed=SEED,permutations=DRAWS,
                             observed_fits=available[j,0],fewest_fits=available[j,1:].min(),
                             excluded_permuted_fits=int((45-available[j,1:]).sum()),
                             median_diff_pp=observed,null_median=med,q025=q025,q975=q975,p_upper=p))
    adjusted = 0.
    for j,row in enumerate(sorted(rows,key=lambda r:r["p_upper"])):
        adjusted = max(adjusted,min(1.,(len(rows)-j)*row["p_upper"]))
        row["p_holm"] = adjusted
    save("transition_peer_null.csv",rows)
    for r in rows:
        print(*r.values())


if __name__=="__main__":
    main()
