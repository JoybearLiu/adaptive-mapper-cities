"""Check archived transition, distance, size matching and margin results."""
from collections import Counter, defaultdict
from statistics import mean, median
from itertools import combinations
from topology import OUT, SUPP, REF, profiles, read, memberships
from transitions import holdouts
from spatial import distances


def table(name):
    return read(OUT/(name+".csv"))


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    designs = {"original":memberships("original"),**holdouts()}
    assert sum(int(row["kept"]) for row in table("transition_screen"))==39
    rates = table("transition_rates")
    assert len(rates)==1080
    for r in rates:
        assert abs(float(r["fraction"])-int(r["intermediate"])/int(r["edges"]))<1e-12
    for row in table("transition_null"):
        fractions = [float(r["fraction"]) for r in rates
                     if all(r[k]==row[k] for k in ("minimum","metric","design"))]
        assert len(fractions)==45 and median(fractions)==float(row["median45"])
        assert 0<float(row["p_upper"])<=float(row["p_holm"])<=1
    # Recalculate all reference cases using disjoint sets and scalar means.
    examples = table("transition_edges")
    for rec in examples:
        g = designs[rec["design"]][rec["run"]]
        x,z = g[int(rec["u"])],g[int(rec["v"])]
        v = []
        for key,part in zip(("left","shared","right"),(x-z,x&z,z-x)):
            val = mean(float(profiles[i][rec["metric"]]) for i in part)
            assert len(part)==int(rec[key])>=3
            assert abs(val-float(rec[key+"_mean"]))<1e-8
            v.append(val)
        assert (min(v[0],v[2])<v[1]<max(v[0],v[2]))==bool(int(rec["intermediate"]))
    for r in rates:
        if r["run"].endswith("_5_20_42") and r["minimum"]=="3":
            selected = [z for z in examples if all(z[k]==r[k] for k in ("design","run","metric"))]
            assert len(selected)==int(r["edges"])
            assert sum(int(z["intermediate"]) for z in selected)==int(r["intermediate"])
    dist = distances()
    ref = designs["original"][REF]
    contrasts = {r["group"]:r for r in read(SUPP/"tables/contrasts.csv")}
    cases = ["56 minus 59", "56 and 59", "59 minus 56", "56 minus 59 excluding Beijing"]
    assert [round(float(contrasts[k]["median_service_revenue"])) for k in cases[:3]]==[130226,77085,30805]
    assert [round(float(contrasts[k]["service_revenue"])) for k in cases]==[240387,74940,33853,117830]
    linked=table("transition_peers")
    assert len(linked)==90
    for run,nodes in designs["local"].items():
        results={int(r["intermediate"]):r for r in linked if r["run"]==run}
        expected=next(r for r in rates if (r["design"],r["metric"],r["minimum"],r["run"])==
                      ("local","service_revenue","5",run))
        assert int(results[1]["edges"])==int(expected["intermediate"])
        assert sum(int(r["edges"]) for r in results.values())==int(expected["edges"])
        assert int(results[1]["two"])==0
        # Independently check crossing counts with full group means.
        value=lambda i:float(profiles[i]["service_revenue"])
        average=lambda s:mean(value(i) for i in s)
        counts=Counter()
        for a,b in combinations(nodes.values(),2):
            c=a&b
            if min(len(a-c),len(c),len(b-c))<5:
                continue
            l,m,r=map(average,(a,c,b))
            mid=int((l-m)*(r-m)<0)
            for i in c:
                x=value(i)
                n=sum((x-m)*(x-z)<0 for z in (l,r))
                counts[mid,n]+=1
        for k,row in results.items():
            assert counts[k,1]==int(row["one"]) and counts[k,2]==int(row["two"])
            assert sum(counts[k,j] for j in (0,1,2))==int(row["memberships"])
    example=table("transition_example")
    assert len(example)==15 and sum(int(r["reversals"]) for r in example)==3
    sample=next(r for r in example if r["city"]=="Rizhao")
    assert [round(float(sample[k])) for k in ("service_revenue","peer_u","peer_shared","peer_v")]==[19932,15379,17240,21107]
    null=table("transition_peer_null")
    assert len(null)==8
    adjusted=0.
    for i,r in enumerate(sorted(null,key=lambda r:float(r["p_upper"]))):
        assert 0<int(r["fewest_fits"])<=int(r["observed_fits"])==45
        adjusted=max(adjusted,min(1.,(8-i)*float(r["p_upper"])))
        assert abs(adjusted-float(r["p_holm"]))<1e-12
        if r["metric"]=="service_revenue":
            field="any_pct" if r["margin_pct"]=="0" else "margin5_pct"
            groups={(z["run"],z["intermediate"]):float(z[field]) for z in linked}
            diffs=[groups[k,"1"]-groups[k,"0"] for k in designs["local"]]
            assert min(diffs)>0 and int(r["fewest_fits"])>=44
            assert abs(median(diffs)-float(r["median_diff_pp"]))<1e-10
    for row in table("spatial_groups"):
        k = row["node"]
        g = ref[10]|ref[13] if k=="10+13" else ref[int(k)]
        assert abs(mean(dist[i,j] for i,j in combinations(g,2))-float(row["distance_km"]))<1e-8
    assert len(table("spatial_reversals"))==6
    audited = {(r["design"],r["run"]):r for r in table("by_fit")}
    gaps = defaultdict(list)
    for r in table("peer_gaps_reference"):
        gaps[r["design"],r["method"]].append((r["city_id"],float(r["gap"])))
    assert len(gaps)==4
    trials=Counter()
    checks=table("peer_checks")
    assert len(checks)==1260
    for r in checks:
        key=(r["design"],r["run"])
        eps=int(r["margin_pct"])/100
        if key in audited:
            orig=audited[key]
            assert all(int(r[k])==int(orig[k]) for k in ("eligible","comparisons"))
            if eps==0 and r["method"]=="mapper":
                assert int(r["flips"])==int(orig["reversals"])
                assert int(r["affected"])==int(orig["cities_reversed"])
            if r["run"]==REF:
                sel=[i for i,v in gaps[r["design"],r["method"]] if v>eps]
                assert len(sel)==int(r["flips"]) and len(set(sel))==int(r["affected"])
            if r["design"]=="refit":
                trials[r["run"],r["margin_pct"]]+=1
    assert len(trials)==180 and set(trials.values())=={3}
    for row in table("peer_common"):
        assert sum(int(row[k]) for k in ("both","only_original","only_refit","neither"))==int(row["eligible"])
        if row["run"]==REF and row["margin_pct"]=="0":
            assert [int(row[k]) for k in ("eligible","both","only_original","only_refit","neither")]==[172,26,18,21,107]
    print("Verified the transition, geographic, comparison and common-city tables.")


if __name__=="__main__":
    main()
