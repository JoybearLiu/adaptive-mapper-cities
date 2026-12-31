"""Reproduce the Mapper fits, overlap and homology tables for the city study.

Run with Python 3.13 after installing requirements.txt. Use the archived 48-column
standardized matrix and lens scores. Check the PCA, all 25 reference partitions
and all higher-order intersections before reporting perturbation results.
"""
from pathlib import Path
import csv
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","LOKY_MAX_CPU_COUNT"):
    os.environ[key] = "1"
from collections import Counter, defaultdict
from itertools import combinations
from functools import lru_cache
import zlib
import json
import platform
import gudhi
import networkx as nx
import scipy
import sklearn
import numpy as np
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.metrics import pairwise_distances
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
DATA = HERE / "input"
OUT = HERE / "tables"
CASES = (10,13,56,59,62,64,68)
PATH = (56,59,62,64,68)
def read(file):
    with (DATA / file).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))

def write(file, rows):
    rows = list(rows)
    with (OUT / file).open("w",encoding="utf-8",newline="") as stream:
        writer=csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def jaccard(a,b):
    return len(a&b) / len(a|b)

def cover(lens,r,g,mode):
    bands=[]
    for z in lens.T:
        if mode=="frequency":
            parts=np.array_split(np.argsort(z,kind="stable"),r)
            a=np.array([z[p[-1]] for p in parts[:-1]])
            b=np.array([z[p[0]] for p in parts[1:]])
            limits=np.r_[z.min(), a+(b-a)*0.5, z.max()]
            assert np.all(b>a), "Unexpected tie across reference quantile boundaries"
        else:
            assert mode=="width"
            limits=np.linspace(z.min(),z.max(),r+1)
        if g==0:
            bands.append(np.searchsorted(limits[1:-1],z,side="right")[:,None]==np.arange(r))
        else:
            ext=g*np.diff(limits)
            bands.append((limits[:-1]-ext<=z[:,None]) & (z[:,None]<=limits[1:]+ext))
    mask=(bands[0][:,:,None] & bands[1][:,None,:]).reshape(len(lens),r*r)
    assert np.all(mask.any(axis=1))
    return [tuple(map(int,np.flatnonzero(col))) for col in mask.T]

def score(x,labels,centers):
    # Sakmapper dispersion uses the sum of sample variances (n_a - 1).
    # This differs from sklearn.metrics.davies_bouldin_score.
    sigma=np.zeros(len(centers))
    for j in range(len(centers)):
        a=x[labels==j]
        if len(a)>1:
            sigma[j]=np.sqrt(np.var(a,axis=0,ddof=1).sum())
    d=pairwise_distances(centers)
    np.fill_diagonal(d,np.inf)
    assert d.min()>np.finfo(float).eps
    return ((sigma[:,None]+sigma[None,:])/d).max(axis=1).mean()

def cluster_function(X):
    @lru_cache(maxsize=16384)
    def partition(idx,seed,k):
        x=np.ascontiguousarray(X[list(idx)],dtype='<f8')
        rnd=(seed+zlib.crc32(x.tobytes())+1009*k)%(2**32-1)
        model=KMeans(n_clusters=k,algorithm="lloyd",random_state=rnd,n_init=20,
                     max_iter=300,tol=1e-4,init="k-means++")
        labels=model.fit_predict(x)
        clusters=[frozenset(idx[j]+1 for j in np.flatnonzero(labels==i)) for i in range(k)]
        assert all(clusters)
        clusters.sort(key=min)
        return float(score(x,labels,model.cluster_centers_)),k,clusters
    def candidates(idx,seed,method):
        m=len(idx)
        if m==1:
            return [(0.,1,[frozenset([idx[0]+1])])]
        ks=range(2,max(2,min(m//2,5))+1) if method=="local" else [min(3,m)]
        return [partition(idx,seed,k) for k in ks]
    return candidates

def select(candidates):
    # Compare unrounded D(k), breaking an exact tie by choosing the smaller k.
    return min(candidates,key=lambda obj:obj[:2])

def fit(cells,cluster,seed,method):
    groups=[]
    counts=[]
    for idx in cells:
        if not idx:
            counts.append(0)
            continue
        _,k,partition=select(cluster(idx,seed,method))
        groups.extend(partition)
        counts.append(k)
    nodes=dict(enumerate(dict.fromkeys(groups),1))
    return nodes,counts

def make_graph(nodes):
    g=nx.Graph()
    g.add_nodes_from(nodes)
    for i,j in combinations(nodes,2):
        overlap=nodes[i]&nodes[j]
        if overlap:
            g.add_edge(i,j,shared=len(overlap))
    return g

def memberships(nodes):
    inv=defaultdict(list)
    for i,S in nodes.items():
        for city in S:
            inv[city].append(i)
    return inv

def nerve(nodes,full=False):
    # Each city's incidence set generates a simplex. For H_0 and H_1
    # only vertices, edges and triangles are needed in the perturbation runs.
    st=gudhi.SimplexTree()
    for ids in memberships(nodes).values():
        if full or len(ids)<=3:
            st.insert(ids)
        else:
            for t in combinations(ids,3):
                st.insert(t)
    st.compute_persistence(homology_coeff_field=2,persistence_dim_max=True)
    b=st.betti_numbers()
    return st,b

def components(g,nodes):
    cc=list(nx.connected_components(g))
    largest=max(cc,key=lambda C:(len(C),len(set.union(*(set(nodes[i]) for i in C)))))
    return len(cc),len(largest),len(set.union(*(set(nodes[i]) for i in largest)))

def city_pairs(nodes):
    return {p for S in nodes.values() for p in combinations(sorted(S),2)}

def merge_check(raw,merged):
    """Compare the nerve on all local clusters with the one on distinct city sets."""
    assert dict(enumerate(dict.fromkeys(raw.values()),1))==merged
    repeated={s:m for s,m in Counter(raw.values()).items() if m>1}
    assert len(repeated)==7 and all(len(s)==1 and m in (2,3) for s,m in repeated.items())
    rows=[]
    for stage,nodes in [('before',raw),('after',merged)]:
        graph=make_graph(nodes)
        tree,betti=nerve(nodes,full=True)
        edges={tuple(sorted(e)):i for i,e in enumerate(graph.edges())}
        # Reduce the triangle boundary columns over F_2 independently of GUDHI.
        pivots={}
        triangles=0
        for simplex,_ in tree.get_skeleton(2):
            if len(simplex)!=3:
                continue
            triangles+=1
            column=sum(1<<edges[e] for e in combinations(sorted(simplex),2))
            while column:
                pivot=column.bit_length()-1
                if pivot not in pivots:
                    pivots[pivot]=column
                    break
                column^=pivots[pivot]
        cycles=len(edges)-len(nodes)+nx.number_connected_components(graph)
        assert cycles-len(pivots)==betti[1] and not any(betti[2:])
        rows.append(dict(stage=stage,nodes=len(nodes),edges=len(edges),faces_2=triangles,
                         graph_cycle_dimension=cycles,boundary_rank_2=len(pivots),
                         b0=betti[0],b1=betti[1]))
    assert city_pairs(raw)==city_pairs(merged)
    assert all(r['b0']==9 and r['b1']==10 for r in rows)
    write('merge_topology.csv',rows)
    print('Nerves before and after merging',rows,flush=True)

def ref_tables(nodes,names):
    g=make_graph(nodes)
    st,b=nerve(nodes,True)
    inv=memberships(nodes)
    faces=Counter(len(s)-1 for s,_ in st.get_simplices())
    assert b==[9,10,0,0,0,0] and list(map(faces.get,range(6)))==[69,192,211,123,41,7]
    assert set(inv)==set(range(1,292))
    assert list(nx.all_shortest_paths(g,56,68))==[list(PATH)]
    bridges={tuple(sorted(e)) for e in nx.bridges(g)}
    report=dict(components=components(g,nodes),nodes=len(g),edges=g.number_of_edges(),
                cities=len(inv),memberships=sum(map(len,inv.values())),
                membership_counts=dict(Counter(map(len,inv.values()))),
                sizes=dict(Counter(map(len,nodes.values()))),isolates=sorted(nx.isolates(g)),
                bridge_count=len(bridges),triangles=sum(nx.triangles(g).values())//3,
                faces=dict(faces),betti=b,city_pairs=len(city_pairs(nodes)),
                articulations=sorted(nx.articulation_points(g)))
    print('Reference',report,flush=True)
    (OUT/'topology.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    write('edges.csv',(dict(u=i,v=j,shared=len(nodes[i]&nodes[j]),union=len(nodes[i]|nodes[j]),
        jaccard=jaccard(nodes[i],nodes[j]),bridge=int((i,j) in bridges),
        cities=' | '.join(names[p] for p in sorted(nodes[i]&nodes[j]))) for i,j in sorted(g.edges)))
    write('nerve.csv',(dict(dimension=len(s)-1,nodes=' '.join(map(str,s)),
        common_cities=' | '.join(names[p] for p in sorted(set.intersection(*(set(nodes[i]) for i in s)))))
        for s in sorted([s for s,_ in st.get_simplices()],key=lambda s:(len(s),s))))
    cuts=[]
    for t in (1,2,3,4,5):
        h=g.copy()
        h.remove_edges_from([(u,v) for u,v,d in g.edges(data=True) if d['shared']<t])
        ncc,m,cm=components(h,nodes)
        cuts.append(dict(min_shared=t,edges=h.number_of_edges(),components=ncc,largest_nodes=m,
                         largest_cities=cm,isolates=nx.number_of_isolates(h),
                         connected_56_68=int(nx.has_path(h,56,68)),connected_10_13=int(nx.has_path(h,10,13))))
    write('edge_support.csv',cuts)
    return g

def run():
    OUT.mkdir(exist_ok=True)
    data=read('standardized.csv')
    X=np.asarray([list(map(float,list(r.values())[2:])) for r in data])
    names={int(r['id']):r['city'] for r in data}
    lens=np.asarray([(float(r["PC1"]),float(r["PC2"])) for r in read('scores.csv')])
    check=PCA(n_components=2,svd_solver="full")
    assert X.shape==(291,48) and np.allclose(lens,check.fit_transform(X),rtol=0,atol=1.e-10)
    archived={int(r['node']):frozenset(map(int,r['members'].split())) for r in read('reference.csv')}
    cluster=cluster_function(X)
    refcells=cover(lens,5,.20,"frequency")
    ref,ks=fit(refcells,cluster,42,"local")
    if ref!=archived:
        raise RuntimeError("Reference memberships differ. Check the exact input, software versions and thread settings.")
    expected=defaultdict(set)
    for row in read("reference_cells.csv"):
        q=5*(int(row["pc1"])-1)+int(row["pc2"])-1
        expected[q].add(archived[int(row["node"])])
    assert set(expected)==set(range(25))
    raw=[]
    scores=[]
    for q,idx in enumerate(refcells):
        candidates=cluster(idx,42,"local")
        _,best_k,groups=select(candidates)
        if set(groups)!=expected[q]:
            raise RuntimeError(f"Local partition mismatch for reference cell {q//5+1}, {q%5+1}")
        raw.extend(groups)
        for d,k,partition in candidates:
            scores.append(dict(pc1=q//5+1,pc2=q%5+1,extended=len(idx),k=k,
                               D=d,selected=int(k==best_k),
                               sizes=' '.join(str(len(s)) for s in partition)))
    print("All 25 local partitions agree with the archived city assignments.",flush=True)
    assert len(raw)==sum(ks)==80 and Counter(ks)=={2:10,3:5,4:5,5:5}
    write('local_scores.csv',scores)
    merge_check(dict(enumerate(raw,1)),ref)
    ref_tables(ref,names)
    pairs0=city_pairs(ref)
    results=[]; matches=[]; all_nodes=[]; grids=[]
    def evaluate(r,gain,seed,mode="frequency",method="local"):
        label=f"{mode}_{method}_{r}_{int(100*gain)}_{seed}"
        base=cover(lens,r,0,mode)
        cells=cover(lens,r,gain,mode)
        nodes,counts=fit(cells,cluster,seed,method)
        G=make_graph(nodes)
        st,b=nerve(nodes)
        inv=memberships(nodes)
        assert st.num_vertices()==len(nodes) and b[0]==nx.number_connected_components(G) and len(inv)==291
        best={i:max(nodes,key=lambda v:jaccard(nodes[v],S)) for i,S in ref.items()}
        J={i:jaccard(S,nodes[best[i]]) for i,S in ref.items()}
        cc,nc,cm=components(G,nodes)
        for i,v in best.items():
            matches.append(dict(run=label,reference=i,matched=v,jaccard=J[i]))
        for i,S in nodes.items():
            all_nodes.append(dict(run=label,node=i,members=' '.join(map(str,sorted(S)))))
        for q,(m0,m,k) in enumerate(zip(base,cells,counts)):
            grids.append(dict(run=label,pc1=q//r+1,pc2=q%r+1,base=len(m0),extended=len(m),k=k))
        row=dict(run=label,mode=mode,method=method,r=r,g=gain,seed=seed,empty_base=base.count(()),
                 min_base=min(map(len,base)),max_base=max(map(len,base)),
                 empty_extended=cells.count(()),min_extended=min(map(len,cells)),
                 max_extended=max(map(len,cells)),cover_memberships=sum(map(len,cells)),clusters=sum(counts),
                 nodes=len(nodes),edges=G.number_of_edges(),b0=cc,b1=b[1],largest_nodes=nc,largest_cities=cm,
                 isolated=nx.number_of_isolates(G),multi=sum(len(s)>1 for s in inv.values()),
                 singletons=sum(len(s)==1 for s in nodes.values()),bridges=len(list(nx.bridges(G))),
                 pair_jaccard=jaccard(pairs0,city_pairs(nodes)),mean_best_jaccard=np.mean(list(J.values())),
                 mean_case_jaccard=np.mean([J[i] for i in CASES]),identical=sum(v==1 for v in J.values()))
        row.update({f"J{i}":J[i] for i in CASES})
        for i,j in [(10,13),*zip(PATH,PATH[1:])]:
            row[f"link_{i}_{j}"]=int(G.has_edge(best[i],best[j]))
        row['case_path']=int(len({best[i] for i in PATH})==len(PATH) and
                             all(G.has_edge(best[i],best[j]) for i,j in zip(PATH,PATH[1:])))
        results.append(row)
        print(label,*(row[k] for k in ('nodes','edges','b0','b1','largest_cities','multi')),
              f"pair={row['pair_jaccard']:.3f}", 'path',row['case_path'],flush=True)
    for r in (4,5,6):
        for gain in (.15,.2,.25):
            for seed in (42,43,44,45,46):
                evaluate(r,gain,seed)
    for mode,method in [('width','fixed'),('width','local'),('frequency','fixed')]:
        for seed in (42,43,44,45,46):
            evaluate(5,.20,seed,mode,method)
    write('runs.csv',results)
    write('matches.csv',matches)
    write('memberships.csv',all_nodes)
    write('grids.csv',grids)
    (OUT/'environment.json').write_text(json.dumps(dict(python=platform.python_version(),numpy=np.__version__,
        scipy=scipy.__version__,sklearn=sklearn.__version__,gudhi=gudhi.__version__,networkx=nx.__version__),indent=2))
if __name__=="__main__":
    with threadpool_limits(limits=1):
        run()
