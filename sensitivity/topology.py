"""City-level and local topological features under the archived and revenue-excluded designs."""
from pathlib import Path
import os, csv
from collections import defaultdict, Counter
from itertools import combinations, product
from statistics import mean, median
HERE=Path(__file__).resolve().parent
OUT=HERE/'tables'
SUPP=HERE.parent
SEED=420526
REF="frequency_local_5_20_42"
THREADS=('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS')
for key in THREADS: os.environ[key]='1'
import numpy as np
from scipy.stats import rankdata
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

def read(f):
    with f.open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream))

def save(name, rows):
    rows=list(rows)
    with (OUT/name).open('w',encoding='utf-8-sig',newline='') as dst:
        w=csv.DictWriter(dst,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

profiles=read(SUPP/'input/profiles.csv')
names=[r['city'] for r in profiles]
y=np.array([float(r['industrial_revenue']) for r in profiles])
gdp=np.array([float(r['gdp']) for r in profiles])
N=len(y)
assert [int(r['id']) for r in profiles]==list(range(1,N+1))
archive={r['run']:r for r in read(SUPP/'tables/runs.csv')}
table4={(r['run'],int(r['min_shared'])):r for r in read(SUPP/'tables/peer_reversal_fits.csv')}
def memberships(design):
    source=SUPP/'tables/memberships.csv' if design=='original' else OUT/'refit_memberships.csv'
    runs=defaultdict(dict)
    for row in read(source):
        if row['run'].startswith('frequency_local_'):
            runs[row['run']][int(row['node'])]=frozenset(int(s)-1 for s in row['members'].split())
    assert len(runs)==45
    return runs

def reduce_chain(z,pivots):
    while z:
        h=z.bit_length()-1
        if h not in pivots:break
        z^=pivots[h]
    return z

def topology(nodes):
    """Compute edge support of nonbounding triangular cycles over F_2 in each fit."""
    inv=[[] for _ in range(N)]
    for a,S in sorted(nodes.items()):
        for i in S:inv[i].append(a)
    assert all(inv)
    edges={(a,b):nodes[a]&nodes[b] for a,b in combinations(sorted(nodes),2) if nodes[a]&nodes[b]}
    neigh=defaultdict(set)
    for a,b in edges:
        neigh[a].add(b);neigh[b].add(a)
    ids={e:1<<j for j,e in enumerate(edges)}
    pivots={}; open_tri=[]; faces=Counter()
    for (a,b),common in edges.items():
        for c in sorted(neigh[a]&neigh[b]):
            if c<=b:continue
            tri=((a,b),(a,c),(b,c))
            z=sum(ids[e] for e in tri)
            if common & nodes[c]:
                faces.update(tri)
                z=reduce_chain(z,pivots)
                if z:pivots[z.bit_length()-1]=z
            else:open_tri.append((tri,z))
    cycles=[tri for tri,z in open_tri if reduce_chain(z,pivots)]
    support={e for t in cycles for e in t}
    flag=np.zeros(N,dtype=int)
    for e in support:
        flag[list(edges[e])]=1
    aa,bb=zip(*edges)
    n_nodes=len(nodes)
    A=csr_matrix((np.ones(len(aa)),(np.array(aa)-1,np.array(bb)-1)),shape=(n_nodes,n_nodes))
    b0=connected_components(A,directed=False,return_labels=False)
    info=dict(nodes=n_nodes,edges=len(edges),faces=sum(faces.values())//3,b0=b0,
              b1=len(edges)-n_nodes+b0-len(pivots),nonzero_triangles=len(cycles),
              support_cities=int(flag.sum()))
    return inv,edges,faces,support,flag,info

def indicator(groups):
    return csr_matrix((np.ones(sum(map(len,groups))),[i for g in groups for i in sorted(g)],
                      np.r_[0,np.cumsum(list(map(len,groups)))]),shape=(len(groups),N))

def compute(nodes,minimum=5,topo=None):
    inv,edges,faces,support,flag,info=topo or topology(nodes)
    m=np.array(list(map(len,inv)))
    assignments=defaultdict(list)
    for (a,b),c in edges.items():
        if len(c)<minimum:continue
        for v in (a,b):
            if len(c)<len(nodes[v]):
                assignments[c,v].append((a,b))
    keys=list(assignments)
    C=[s for s,v in keys]; B=[nodes[v] for s,v in keys]
    # One observation per unique expansion and focal city. Average scores over
    # generating edges if several pairs give exactly the same (C, B).
    J={e:len(s)/len(nodes[e[0]]|nodes[e[1]]) for e,s in edges.items()}
    j=np.array([mean(J[e] for e in es) for es in assignments.values()])
    face=np.array([mean(faces[e] for e in es) for es in assignments.values()])
    cyc=np.array([mean(float(e in support) for e in es) for es in assignments.values()])
    n=np.array(list(map(len,C)))
    b=np.array(list(map(len,B)))
    d=1-n/b
    I=indicator(C)
    Q=indicator(B)
    trip=I.indices
    exp=np.repeat(np.arange(len(n)),n)
    counts=np.bincount(trip,minlength=N)
    ok=np.where(counts>0)[0]
    yc=I@y/n
    yb=Q@y/b
    rev=((y[trip]-yc[exp])*(y[trip]-yb[exp])<0).astype(float)
    r=np.bincount(trip,rev,minlength=N)
    def cityavg(x):
        return np.asarray(I.T@x)[ok]/counts[ok]
    # E[R_i] under independent Gaussian outcomes and fixed memberships.
    # Averaging over distinct expansions needs no independence across tests.
    theory=np.arcsin(np.sqrt((b-n)/(n*(b-1))))/np.pi
    city=dict(m=m[ok],opportunities=counts[ok],cycle=flag[ok],mean_J=cityavg(j),
              gaussian_score=cityavg(theory),
              mean_D=cityavg(d),mean_faces=cityavg(face),mean_overlap=cityavg(n.astype(float)),
              any_flip=(r[ok]>0).astype(int),rate=r[ok]/counts[ok])
    g=np.bincount(exp,rev)/n
    # Rate per undirected edge, with each available direction weighted equally.
    by_edge=defaultdict(list)
    for k,es in enumerate(assignments.values()):
        for e in es:by_edge[e].append(k)
    ekeys=list(by_edge)
    E=csr_matrix(([1/len(by_edge[e]) for e in ekeys for _ in by_edge[e]],
                  [k for e in ekeys for k in by_edge[e]],
                  np.r_[0,np.cumsum([len(by_edge[e]) for e in ekeys])]),shape=(len(ekeys),len(keys)))
    edge=dict(J=np.array([J[e] for e in ekeys]),shared=np.array([len(edges[e]) for e in ekeys]),
              faces=np.array([faces[e] for e in ekeys]),cycle=np.array([int(e in support) for e in ekeys]),
              D=E@d,rate=E@g)
    overall=dict(**info,eligible=len(ok),cities_reversed=int(sum(r>0)),comparisons=len(trip),
                 reversals=int(sum(rev)),city_risk=city['any_flip'].mean(),equal_city_rate=city['rate'].mean(),
                 comparison_rate=rev.mean(),expansions=len(keys),eligible_edges=len(ekeys))
    return locals()

def corr(x,z):
    x=np.asarray(x,dtype=float);z=np.asarray(z,dtype=float)
    x=x-x.mean(); z=z-z.mean()
    denom=np.linalg.norm(x)*np.linalg.norm(z)
    return x@z/denom if denom>1.e-10 else np.nan

def ranks(x,axis=None):
    # Mathematically equal count ratios should tie in floating-point arithmetic.
    return rankdata(np.round(x,12),axis=axis)

def rank_corr(x,z):
    return corr(ranks(x),ranks(z))

def adjust(x,z,controls,rank=True):
    if rank:
        x,z=ranks(x),ranks(z)
        controls=[ranks(w) for w in controls]
    if np.ptp(x)==0 or np.ptp(z)==0:return np.nan
    design=np.column_stack([np.ones(len(z)),*controls])
    def res(a):
        return a-design@np.linalg.lstsq(design,a,rcond=1.e-8)[0]
    a,b=res(x),res(z)
    if np.linalg.norm(a)<1e-8 or np.linalg.norm(b)<1e-8:return np.nan
    return corr(a,b)

def measures(obj):
    c=obj['city']; e=obj['edge']; n=obj['n'];d=obj['d'];g=obj['g']
    out={}
    for k in ['m','opportunities','mean_J','mean_D','cycle','mean_faces','gaussian_score']:
        for v in ['any_flip','rate']:
            out['city_'+k+'_vs_'+v]=rank_corr(c[k],c[v])
    out['m_any_given_T']=adjust(c['m'],c['any_flip'],[c['opportunities']])
    out['m_rate_given_T']=adjust(c['m'],c['rate'],[c['opportunities']])
    out['mean_J_rate_given_T']=adjust(c['mean_J'],c['rate'],[c['opportunities']])
    out['gaussian_score_rate_given_T']=adjust(c['gaussian_score'],c['rate'],[c['opportunities']])
    out['m_rate_given_T_sizes']=adjust(c['m'],c['rate'],[c['opportunities'],c['mean_overlap'],c['mean_D']])
    out['mean_J_rate_given_T_sizes']=adjust(c['mean_J'],c['rate'],[c['opportunities'],c['mean_overlap'],c['mean_D']])
    out['cycle_rate_given_T_sizes_m']=adjust(c['cycle'],c['rate'],[c['opportunities'],c['m'],c['mean_overlap'],c['mean_D']])
    for k in ['J','shared','faces','cycle','D']:
        out['edge_'+k+'_vs_rate']=rank_corr(e[k],e['rate'])
    out['edge_J_given_size']=adjust(e['J'],e['rate'],[e['shared'],e['D']])
    out['edge_faces_given_size']=adjust(e['faces'],e['rate'],[e['shared'],e['D']])
    out['expansion_D_vs_rate']=rank_corr(d,g)
    out['expansion_D_given_size']=adjust(d,g,[n])
    out['expansion_J_vs_rate']=rank_corr(obj['j'],g)
    out['expansion_J_given_size']=adjust(obj['j'],g,[n,d])
    out['expansion_D_vs_shift']=rank_corr(d,abs(obj['yb']-obj['yc']))
    out['cycle_n']=int(c['cycle'].sum())
    out['cycle_edges']=int(e['cycle'].sum())
    out['cycle_delta']=delta(c['cycle'],c['rate'])
    out['m_delta']=delta(c['m']>=3,c['rate'])
    out['m_any_delta']=delta(c['m']>=3,c['any_flip'])
    out['J_delta']=delta(e['J']>=.5,e['rate'])
    out['D_delta']=delta(d>=.5,g)
    return out

def delta(flag,v):
    mask=np.asarray(flag,dtype=bool)
    return v[mask].mean()-v[~mask].mean() if mask.any() and not mask.all() else np.nan
