"""Summarize fits and compute city-level contrasts. Run after reproduce.py."""
from reproduce import OUT,read,write,jaccard,make_graph,nerve,city_pairs,PATH
import csv
import json
from itertools import combinations
from statistics import median,mean
from collections import defaultdict
import networkx as nx

def results(name):
    with (OUT/name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))

ref={int(x['node']):set(map(int,x['members'].split())) for x in read('reference.csv')}
G=make_graph(ref)
st,b=nerve(ref,True)
assert b[1]==10
assert not st.find([16,21,39]) and st.find([10,13,26])
st.insert([16,21,39])
st.compute_persistence(homology_coeff_field=2,persistence_dim_max=True)
assert st.betti_numbers()[1]==9
assert not nx.has_path(nx.subgraph(G,[56,59,64,68]),56,68)
assert nx.has_path(nx.subgraph(G,[x for x in G if x!=62]),56,68)
runs=results("runs.csv")
sets=defaultdict(dict)
for r in results('memberships.csv'):
    sets[r['run']][int(r['node'])]=set(map(int,r['members'].split()))
X={int(t['id']):t for t in read('standardized.csv')}
M=defaultdict(dict)
for row in results("matches.csv"):
    M[row['run']][int(row['reference'])]=int(row['matched'])
cases=[]
designs=defaultdict(list)
for row in runs:
    run=row["run"]
    nodes=sets[run]
    designs[(row['mode'],row['method'],row['r'],row['g'])].append(row)
    summary=dict(run=run)
    for i,j in [(56,59),(64,68),(10,13)]:
        members=ref[i]&ref[j]
        sizes=[len(v) for v in nodes.values() if members<=v]
        summary[f"smallest_node_containing_{i}_{j}"]=min(sizes) if sizes else ""
    first=ref[56]&ref[59]
    second=ref[64]&ref[68]
    summary["includes_both_groups"]=int(any(first|second<=s for s in nodes.values()))
    summary["four_distinct_matches"]=int(len({M[run][i] for i in (56,59,64,68)})==4)
    summary["ordered_path"]=row["case_path"]
    summary["path_all_jaccards_ge_half"]=int(int(row["case_path"]) and min(float(row['J'+str(i)]) for i in PATH)>=0.5)
    def triple(i):return mean(float(X[j]['v14']) for j in nodes[M[run][i]])
    summary["higher_tertiary_in_both"]=int(min(triple(56),triple(59))>max(triple(64),triple(68)))
    cases.append(summary)
write("case_recurrence.csv",cases)
def summarize():
    for (mode,method,r,g),subset in designs.items():
        pairs=[city_pairs(sets[s['run']]) for s in subset]
        within=[jaccard(a,b) for a,b in combinations(pairs,2)]
        stats=dict(mode=mode,method=method,r=r,g=g,across_seed_jaccard=median(within))
        for key in ('nodes','edges','b0','b1','largest_cities','multi','pair_jaccard','J62'):
            a=[float(q[key]) for q in subset]
            for f in (min,median,max):
                stats[key+'_'+f.__name__]=f(a)
        yield stats
write('designs.csv',summarize())
profile={int(r['id']):{k:float(v) for k,v in r.items() if k not in ('id','city')} for r in read('profiles.csv')}
def profile_mean(ids):
    return {col:mean(profile[i][col] for i in ids) for col in profile[1]}
def group(label,ids):
    return dict(group=label,n=len(ids),**profile_mean(ids),
                median_gdp=median(profile[i]['gdp'] for i in ids),
                median_service_revenue=median(profile[i]['service_revenue'] for i in ids))
groups=[group("Full sample",set(profile))]
for i,j in [(56,59),(64,68),(10,13)]:
    groups.extend([group(f"{i} minus {j}",ref[i]-ref[j]),group(f"{i} and {j}",ref[i]&ref[j]),
                   group(f"{j} minus {i}",ref[j]-ref[i]),group(f"{i} or {j}",ref[i]|ref[j])])
groups.append(group("Outside 62",set(profile)-ref[62]))
groups.extend([group("Node 68",ref[68]),group("Outside 68",set(profile)-ref[68])])
beijing, = (int(r['id']) for r in read('profiles.csv') if r['city']=='Beijing')
assert beijing in ref[56]-ref[59]
groups.append(group("56 minus 59 excluding Beijing",ref[56]-ref[59]-{beijing}))
write("contrasts.csv",groups)

# The intervals describe the fitted group. They play no role in fitting Mapper.
intervals=[("urban",60,75),("gdp",70000,120000),("secondary",35,50),("tertiary",45,60)]
def interval_row(field,low,high,ids):
    return dict(field=field,lower=low,upper=high,count=len(ids),total=len(ref[62]),
                percent=100*len(ids)/len(ref[62]),members=" ".join(map(str,sorted(ids))))
rows=[]
joint=ref[62].copy()
for field,low,high in intervals:
    within={i for i in ref[62] if low<=profile[i][field]<=high}
    rows.append(interval_row(field,low,high,within))
    joint.intersection_update(within)
rows.append(interval_row("all_four","","",joint))
assert [r["count"] for r in rows]==[35,35,40,37,20]
links=ref[62] & (ref[59] | ref[64])
assert len(links)==4 and all(profile[i]['urban']>75 for i in links)
write("node62_ranges.csv",rows)

# Compare each focal city with the other shared cities and then with all
# remaining members of node 68. Recurrence refers to the complete set,
# including the focal city, even when the fitted node has extra members.
shared=ref[64]&ref[68]
peers=[]
for label,members in [("64 and 68",shared),("68",ref[68])]:
    recurrence=sum(any(members<=s for s in nodes.values())
                   for run,nodes in sets.items() if run.startswith("frequency_local_"))
    for i in sorted(shared):
        others=members-{i}
        peers.append(dict(city=X[i]['city'],comparison=label,other_cities=len(others),
                          peers=' | '.join(X[j]['city'] for j in sorted(others)),
                          industrial_revenue=profile[i]['industrial_revenue'],
                          peer_mean=mean(profile[j]['industrial_revenue'] for j in others),
                          fits_containing_full_set=recurrence))
ningbo=[row for row in peers if row["city"]=="Ningbo"]
assert [row["fits_containing_full_set"] for row in ningbo]==[45,33]
assert ningbo[0]["peer_mean"] < ningbo[0]["industrial_revenue"] < ningbo[1]["peer_mean"]
write("peer_comparisons.csv",peers)

averages={i:profile_mean(s) for i,s in ref.items()}
def ranks(i):
    return {col+"_rank":1+sum(v[col]>averages[i][col] for v in averages.values()) for col in ("urban","tertiary","gdp")}
write("nodes.csv",[dict(node=i,size=len(s),degree=G.degree(i),**averages[i],**ranks(i),
            names=" | ".join(X[p]['city'] for p in sorted(s))) for i,s in ref.items()])
adaptive=[s for s in cases if s["run"].startswith("frequency_local_")]
assert len(adaptive)==45 and len(cases)==60
print("Checks on the 45 adaptive fits")
for key in list(cases[0])[1:]:
    z=[int(a[key] or 0) for a in adaptive]
    print(key,"nonzero",sum(t>0 for t in z),"range",min(z),max(z))
print("Verified triangle 16, 21, 39 by attaching a face. First Betti number fell from 10 to 9.")
