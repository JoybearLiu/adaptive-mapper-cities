"""Evaluate reversal margins, common eligibility and size-matched neighbor benchmarks."""
from collections import defaultdict
from itertools import combinations
from statistics import mean
import numpy as np
from topology import OUT, N, REF, names, y, profiles, read, save, memberships
from transitions import holdouts

MARGINS = (0,1,5,10)


def gaps(v, first, second):
    # Relative distance on the smaller side of a sign change.
    return min(abs(first-v),abs(second-v))/v if (first-v)*(second-v)<0 else 0.


def transitions_and_peers(run, nodes, values):
    """Link the two expansions of each edge to the ordering of service revenue."""
    totals = {flag:dict(edges=0, memberships=0, one=0, two=0, any_5pct=0) for flag in (0,1)}
    example = []
    def avg(s):
        return mean(values[i] for i in sorted(s))
    for u,v in combinations(sorted(nodes),2):
        a,b = nodes[u],nodes[v]
        c = a & b
        if min(len(a-c),len(c),len(b-c))<5:
            continue
        left,shared,right = map(avg,(a-c,c,b-c))
        mid = int((left-shared)*(right-shared)<0)
        assert mid==int((avg(a)-shared)*(avg(b)-shared)<0)
        row = totals[mid]
        row["edges"] += 1
        for i in sorted(c):
            x = values[i]
            m,l,r = [avg(group-{i}) for group in (c,a,b)]
            assert min(abs(x-z) for z in (m,l,r))>1e-8
            gaps_i = [gaps(x,m,z) for z in (l,r)]
            count = sum(g>0 for g in gaps_i)
            if mid:
                assert count==int((l-x)*(r-x)<0)
            row["memberships"] += 1
            row["one"] += int(count==1)
            row["two"] += int(count==2)
            row["any_5pct"] += int(max(gaps_i)>.05)
            if run==REF and (u,v)==(34,44):
                example.append(dict(run=run,u=u,v=v,city_id=i+1,city=names[i],service_revenue=x,
                                    peer_u=l,peer_shared=m,peer_v=r,reversals=count))
    results = []
    for mid,r in totals.items():
        results.append(dict(run=run,intermediate=mid,**r,
                            any_pct=100*(r["one"]+r["two"])/r["memberships"],
                            margin5_pct=100*r["any_5pct"]/r["memberships"]))
    return results,example


def compare(ns, values, rank=None, neighbor_mean=None):
    """Each (intersection, larger member set, city) contributes one comparison."""
    trials = sorted({(tuple(sorted(x&z)),tuple(sorted(b)))
                     for x,z in combinations(ns.values(),2) if len(x&z)>=5
                     for b in (x,z) if x&z < b})
    out = {"mapper":defaultdict(list)}
    if rank is not None:
        out.update({k:defaultdict(list) for k in ("national","within")})
    for c,b in trials:
        total_c,total_b = sum(values[i] for i in c),sum(values[i] for i in b)
        k,h = len(c)-1,len(b)-1
        for i in c:
            v = values[i]
            a,full = (total_c-v)/k,(total_b-v)/h
            out["mapper"][i].append((k,h,gaps(v,a,full)))
            if rank is not None:
                other = sorted((t for t in b if t!=i),key=rank[i].__getitem__)
                near = sum(values[t] for t in other[:k])/k
                out["within"][i].append((k,h,gaps(v,near,full)))
                # Cumulative means exclude the city itself.
                a0,b0 = neighbor_mean[i,k-1],neighbor_mean[i,h-1]
                out["national"][i].append((k,h,gaps(v,a0,b0)))
    return out


def summarize(rows, design, outcome, method, run, margin):
    m = margin/100
    by_size = defaultdict(list)
    counts = {}
    for i,seq in rows.items():
        counts[i] = sum(g>m for k,h,g in seq)
        for k,h,g in seq:
            by_size[i,k,h].append(int(g>m))
    hits = sum(v>0 for v in counts.values())
    trials = sum(len(v) for v in rows.values())
    # Collapse repeated sizes to one stratum per city, then average over cities.
    per_city = defaultdict(list)
    for (i,k,h),events in by_size.items():
        per_city[i].append(mean(events))
    return dict(design=design, outcome=outcome, method=method, run=run, margin_pct=margin,
                eligible=len(rows), affected=hits, city_pct=100*hits/len(rows),
                comparisons=trials, flips=sum(counts.values()), comparison_pct=100*sum(counts.values())/trials,
                unique_size_pairs=len(by_size), balanced_pct=100*mean(mean(v) for v in per_city.values()))


def main():
    data = read(OUT/"refit_matrix.csv")
    assert [int(v["id"]) for v in data]==list(range(1,N+1))
    x = np.array([[float(z) for k,z in v.items() if k!="id"] for v in data])
    assert x.shape==(N,45)
    dist = ((x[:,None]-x)**2).sum(axis=2)
    np.fill_diagonal(dist,np.inf)
    order = np.argsort(dist,axis=1,kind="stable")
    assert np.all(order[:,-1]==np.arange(N))
    rank = np.argsort(order,axis=1)
    neighbor_mean = np.cumsum(y[order[:,:-1]],axis=1)/np.arange(1,N)
    expected = {(r["design"],r["run"],int(r["city_id"])-1):int(r["reversals"])
                for r in read(OUT/"cities.csv")}
    records, identities, common, ref_trials = [],[],[],[]
    flags = {}
    for design in ("original","refit"):
        for run,groups in memberships(design).items():
            results = compare(groups,y,rank if design=="refit" else None,neighbor_mean)
            for method,rows in results.items():
                for margin in MARGINS:
                    records.append(summarize(rows,design,"industrial_revenue",method,run,margin))
                if run==REF:
                    for i,seq in sorted(rows.items()):
                        for j,(k,h,g) in enumerate(seq):
                            ref_trials.append(dict(design=design,method=method,city_id=i+1,
                                comparison=j+1,small_peers=k,large_peers=h,gap=g))
            marks = {}
            for i,seq in results["mapper"].items():
                assert sum(g>0 for k,h,g in seq)==expected[design,run,i]
                marks[i] = max(g for k,h,g in seq)
            flags[design,run] = marks
    assert len(expected)==sum(len(t) for t in flags.values())
    for run in sorted(r for d,r in flags if d=="original"):
        a,b = flags["original",run],flags["refit",run]
        both = a.keys() & b.keys()
        if run==REF:
            for i in sorted(a.keys()|b.keys()):
                identities.append(dict(city_id=i+1,city=names[i],original=a.get(i),refit=b.get(i)))
        for m in MARGINS:
            left = {i for i in both if a[i]>m/100}
            right = {i for i in both if b[i]>m/100}
            common.append(dict(run=run,margin_pct=m,eligible=len(both),original=len(left),refit=len(right),
                               both=len(left&right),only_original=len(left-right),only_refit=len(right-left),
                               neither=len(both-left-right),jaccard=len(left&right)/len(left|right) if left|right else None))
    # Use the same withholding of 12 columns for all three economic outcomes.
    linked, example = [], []
    for run,ns in holdouts()["local"].items():
        for metric in ("industrial_revenue","service_revenue","gdp"):
            values = np.array([float(r[metric]) for r in profiles])
            assert np.all(values>0)
            if metric=="service_revenue":
                counts, trials = transitions_and_peers(run,ns,values)
                linked.extend(counts)
                example.extend(trials)
            rows = compare(ns,values)["mapper"]
            for m in MARGINS:
                records.append(summarize(rows,"holdout12",metric,"mapper",run,m))
    save("peer_checks.csv",records)
    save("peer_gaps_reference.csv",ref_trials)
    save("peer_common.csv",common)
    save("peer_identity_reference.csv",identities)
    save("transition_peers.csv",linked)
    save("transition_example.csv",example)
    print("Checked comparison counts in",len(flags),"original and industrial-exclusion fits.")
    for r in common:
        if r["run"]==REF: print(r)


if __name__=="__main__":
    main()
