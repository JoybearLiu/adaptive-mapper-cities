"""Direct checks of service overlaps, city weighting and recurrence of shared sets."""
from itertools import combinations
from statistics import mean, median
import numpy as np
from threadpoolctl import threadpool_limits

from topology import N, REF, profiles, names, save, memberships
from transitions import holdouts
from transition_fits import inputs
from peer_checks import compare, summarize, gaps, MARGINS


def recurrence():
    networks = memberships("original")
    ref = networks[REF]
    rows = []
    for u,v in [(56,59),(64,68)]:
        core = ref[u] & ref[v]
        for run, nodes in networks.items():
            def best(s):
                return min(nodes, key=lambda j:(-len(nodes[j]&s)/len(nodes[j]|s),j))
            i,j = best(ref[u]), best(ref[v])
            c = nodes[i] & nodes[j]
            rows.append(dict(run=run, u=u, v=v, match_u=i, match_v=j,
                             together=int(any(core<=a for a in nodes.values())),
                             same_match=int(i==j), overlap_size=len(c) if i!=j else 0,
                             still_shared=int(i!=j and core<=c)))
    save("shared_recurrence.csv", rows)


def service_cases(fits, y):
    members, fits_out, sample = [], [], []
    selected = set()
    for run,nodes in fits.items():
        mid_edges = none = majority = eligible = intermediate = 0
        count = np.zeros((2,N),dtype=int)
        flipped = np.zeros((2,2,N),dtype=int)
        for (u,a),(v,b) in combinations(sorted(nodes.items()),2):
            c = a & b
            parts = (a-b,c,b-a)
            minimum = min(map(len,parts))
            if minimum < 3:
                continue
            l,m,r = [mean(y[i] for i in sorted(g)) for g in parts]
            mid = int((l-m)*(r-m)<0)
            within = {i for i in c if min(l,r)<y[i]<max(l,r)}
            if mid:
                mid_edges += 1
                none += int(not within)
                majority += int(2*len(within)>len(c))
            if run==REF and (u,v)==(34,44):
                for i in sorted(c):
                    sample.append(dict(city=names[i], city_id=i+1, service_revenue=y[i],
                                       left_mean=l, shared_mean=m, right_mean=r,
                                       between_exclusive=int(i in within)))
            if minimum < 5:
                continue
            eligible += 1
            intermediate += mid
            selected.update(c)
            for i in sorted(c):
                small, left, right = [mean(y[t] for t in sorted(g-{i})) for g in (c,a,b)]
                gap = max(gaps(y[i],small,left),gaps(y[i],small,right))
                count[mid,i] += 1
                flipped[0,mid,i] += int(gap>0)
                flipped[1,mid,i] += int(gap>.05)
        for i in range(N):
            members.append(dict(run=run, city_id=i+1, city=names[i],
                                mid_edges=count[1,i], other_edges=count[0,i],
                                mid_flips=flipped[0,1,i], other_flips=flipped[0,0,i],
                                mid_5pct=flipped[1,1,i], other_5pct=flipped[1,0,i]))
        both = (count>0).all(axis=0)
        row = dict(run=run, intermediate_min3=mid_edges, none_between=none, majority_between=majority,
                   edges_min5=eligible, intermediate_min5=intermediate, records=count.sum(),
                   cities=(count.sum(0)>0).sum(), cities_in_both=both.sum(), max_edges=count.sum(0).max())
        for j,suffix in enumerate(("", "_5pct")):
            per_city = flipped[j]/np.maximum(count,1)
            rates = [x[k>0].mean() for x,k in zip(per_city,count)]
            raw = flipped[j].sum(1)/count.sum(1)
            row["city_edge_pp"+suffix] = 100*(raw[1]-raw[0])
            row["equal_city_pp"+suffix] = 100*(rates[1]-rates[0])
            row["within_city_pp"+suffix] = 100*np.mean(per_city[1,both]-per_city[0,both])
        fits_out.append(row)
    print("Distinct eligible shared cities",len(selected))
    print("Cities between exclusive means",sum(r["between_exclusive"] for r in sample))
    save("service_city_counts.csv",members)
    save("service_by_fit.csv",fits_out)
    save("service_case.csv",sample)


def case_profiles(fits,y):
    """Keep the network fixed when omitting one added peer at a time."""
    nodes = fits[REF]
    a,b = nodes[34], nodes[44]
    c = a&b
    i = names.index("Rizhao")
    assert i in c
    groups = []
    for label, g in (("34 only",a-c),("shared",c),("44 only",b-c)):
        row = dict(group=label, cities=len(g), median_service=median(y[j] for j in sorted(g)))
        for field in ("service_revenue","tertiary","gdp","exports","retail"):
            row[field] = mean(float(profiles[j][field]) for j in sorted(g))
        groups.append(row)
    save("service_groups.csv",groups)
    rows = []
    before = mean(y[j] for j in sorted(c-{i}))
    for v in (34,44):
        peers = nodes[v]-{i}
        full = mean(y[j] for j in sorted(peers))
        for j in sorted(peers-c):
            without = mean(y[t] for t in sorted(peers-{j}))
            rows.append(dict(node=v, focal=names[i], service_revenue=y[i], shared_peers=len(c)-1,
                             shared_mean=before, full_peers=len(peers), full_mean=full,
                             removed=names[j], removed_service=y[j], revised_mean=without,
                             original_flip=int(gaps(y[i],before,full)>0),
                             revised_flip=int(gaps(y[i],before,without)>0)))
    save("service_influence.csv",rows)


def nearest(fits, y):
    x = inputs()[-1]
    assert x.shape==(N,39)
    dist = ((x[:,None]-x)**2).sum(axis=2)
    np.fill_diagonal(dist,np.inf)
    order = np.argsort(dist,axis=1,kind="stable")
    assert np.all(order[:,-1]==np.arange(N))
    rank = np.argsort(order,axis=1)
    neighbor_mean = np.cumsum(y[order[:,:-1]],axis=1)/np.arange(1,N)
    records = []
    for run,ns in fits.items():
        results = compare(ns,y,rank,neighbor_mean)
        for method,rows in results.items():
            for margin in MARGINS:
                records.append(summarize(rows,"holdout12","service_revenue",method,run,margin))
    save("service_neighbors.csv",records)
    for method in ("mapper","within","national"):
        for margin in (0,5):
            keep = [r for r in records if r["method"]==method and r["margin_pct"]==margin]
            print(method,margin,[round(median(r[k] for r in keep),3)
                                 for k in ("city_pct","comparison_pct","balanced_pct")])


def main():
    recurrence()
    fits = holdouts()["local"]
    values = np.array([float(r["service_revenue"]) for r in profiles])
    service_cases(fits,values)
    case_profiles(fits,values)
    nearest(fits,values)


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
