"""Independent accounting checks for the additional service-revenue analyses."""
from collections import Counter, defaultdict
from statistics import median
import math
from topology import N, OUT, SUPP, profiles, read
from transitions import DRAWS, PILOT


def table(name):
    return read(OUT/(name+".csv"))


def close(x,y):
    return math.isclose(float(x),float(y),abs_tol=1e-8)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    results = table("transition_robustness")
    fits = table("service_by_fit")
    assert len(results)==176 and len(fits)==45
    groups = defaultdict(list)
    for r in results:
        groups[r["design"],r["scheme"],r["statistic"],int(r["permutations"])].append(r)
    for (design, scheme, stat, draws), rows in groups.items():
        assert draws in (DRAWS,PILOT)
        assert len(rows)==(4 if stat=="intermediate_pct" else 8)
        adj = 0.
        for j,r in enumerate(sorted(rows,key=lambda a:float(a["p_upper"]))):
            assert 0<int(r["fewest_fits"])<=int(r["fits"])==(9 if design=="grid" else 45)
            assert close(r["p_upper"],(1+int(r["exceedances"]))/(draws+1))
            adj = max(adj,min(1.,(len(rows)-j)*float(r["p_upper"])))
            assert close(r["p_holm"],adj)
            if design=="local" and stat!="intermediate_pct" and r["metric"]=="service_revenue":
                field=stat+("_5pct" if r["margin_pct"]=="5" else "")
                values=[float(f[field]) for f in fits]
                assert close(median(values),r["observed"])
                assert sum(v>1e-10 for v in values)==int(r["positive_fits"])
            if draws!=DRAWS or scheme!="gdp5" or design=="grid":
                continue
            if stat=="intermediate_pct":
                ref,=[t for t in table("transition_null") if t["design"]==design and
                      t["scheme"]==scheme and t["minimum"]=="3" and t["metric"]==r["metric"]]
                scale, key=100,"median45"
            elif design=="local" and stat=="city_edge_pp":
                ref,=[t for t in table("transition_peer_null") if t["metric"]==r["metric"]
                      and t["margin_pct"]==r["margin_pct"]]
                scale, key=1,"median_diff_pp"
            else:
                continue
            assert close(r["observed"],scale*float(ref[key]))
            for k in ("null_median","q025","q975","p_upper","p_holm"):
                assert close(r[k],float(ref[k])*(1 if k.startswith("p_") else scale))
    grid=defaultdict(set)
    for r in table("grid_memberships"):
        grid[r["run"]].update(map(int,r["members"].split()))
    assert len(grid)==9 and all(v==set(range(1,N+1)) for v in grid.values())
    groups = table("service_groups")
    assert [round(float(r["median_service"])) for r in groups]==[9529,13634,14378]
    assert [round(float(r["service_revenue"])) for r in groups]==[11038,17419,24116]
    changed=table("service_influence")
    assert len(changed)==24
    for r in changed:
        n=int(r["full_peers"])
        assert close((n*float(r["full_mean"])-float(r["removed_service"]))/(n-1),r["revised_mean"])
    w, = [r for r in changed if r["removed"]=="Wenzhou"]
    assert [round(float(w[k])) for k in ("removed_service","full_mean","revised_mean")]==[102848,21107,18471]
    assert (w["original_flip"],w["revised_flip"])==("1","0")
    case = table("service_case")
    assert len(case)==15
    assert sum(int(r["between_exclusive"]) for r in case)==7
    assert all(int(r["between_exclusive"])==int(float(r["left_mean"])<float(r["service_revenue"])
                                                <float(r["right_mean"])) for r in case)
    members = table("service_city_counts")
    assert len(members)==N*45
    used = [r for r in members if int(r["mid_edges"])+int(r["other_edges"])]
    assert len({r["city_id"] for r in used})==261
    riz=[r for r in used if r["city"]=="Rizhao"]
    assert len(riz)==40 and sum(int(r["mid_flips"])+int(r["other_flips"])>0 for r in riz)==21
    for f in fits:
        subset = [r for r in used if r["run"]==f["run"]]
        assert len(subset)==int(f["cities"])
        assert sum(int(r["mid_edges"])>0 and int(r["other_edges"])>0 for r in subset)==int(f["cities_in_both"])
        for rec in table("transition_peers"):
            if rec["run"]!=f["run"]:
                continue
            kind="mid" if rec["intermediate"]=="1" else "other"
            counts=[sum(int(r[kind+s]) for r in subset) for s in ("_edges","_flips","_5pct")]
            assert counts==[int(rec["memberships"]),int(rec["one"])+int(rec["two"]),int(rec["any_5pct"])]
    for k,target in (("records",25921),("none_between",171),("intermediate_min3",2359),
                     ("edges_min5",2419),("intermediate_min5",1519)):
        assert sum(int(r[k]) for r in fits)==target
    links=table("shared_recurrence")
    matches={(r["run"],r["reference"]):r["matched"] for r in read(SUPP/"tables"/"matches.csv")}
    for row in links:
        for k in ("u","v"):
            assert matches[row["run"],row[k]]==row["match_"+k]
    for node,nshared,same in (("56",15,19),("64",11,25)):
        selected=[r for r in links if r["u"]==node]
        assert [sum(int(r[k]) for r in selected) for k in ("together","still_shared","same_match")]==[45,nshared,same]
    ref={(r["run"],r["margin_pct"]):r for r in table("peer_checks") if
         r["design"]=="holdout12" and r["outcome"]=="service_revenue"}
    counts=Counter()
    for r in table("service_neighbors"):
        key=r["run"],r["margin_pct"]
        counts[key]+=1
        assert all(r[k]==ref[key][k] for k in ("eligible","comparisons","unique_size_pairs"))
        if r["method"]=="mapper":
            assert all(close(r[k],ref[key][k]) for k in ("city_pct","comparison_pct","balanced_pct"))
    assert len(counts)==180 and set(counts.values())=={3}
    exceptions={r["city"]:round(sum(float(r[k]) for k in ("primary","secondary","tertiary")),2)
                for r in profiles if abs(sum(float(r[k]) for k in ("primary","secondary","tertiary"))-100)>.015}
    assert exceptions=={"Tieling":99.88,"Yichun (Heilongjiang)":99.98}
    print("Verified 45 fits, 9 unclustered covers, city weights, matched sets, neighbors and permutation tables.")


if __name__=="__main__":
    main()
