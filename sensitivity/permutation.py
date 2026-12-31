"""City-label randomization for topology and reversals, fixed Mapper memberships.
Each replicate reuses a SINGLE reassignment of the 291 revenues for all networks.
The first column is observed data, never counted in the simulated quantiles.
"""
from topology import (OUT, REF, N, SEED, np, y, gdp, ranks, compute, memberships, save, csr_matrix, indicator)
import argparse, time
from threadpoolctl import threadpool_limits

def permutations(number):
    rng=np.random.default_rng(SEED)
    order=np.argsort(gdp,kind='stable')
    bands=np.array_split(order,5)
    P=np.column_stack([rng.permutation(y) for _ in range(number)])
    W=np.repeat(y[:,None],number,axis=1)
    for group in bands:
        W[group,:]=np.column_stack([rng.permutation(y[group]) for _ in range(number)])
    return np.column_stack([y,P,W])

def corr_batch(x,values):
    v=ranks(values,axis=0)
    u=ranks(x)
    u-=u.mean()
    v-=v.mean(axis=0)
    divisor=np.sqrt((u@u)*np.sum(v*v,axis=0))
    return np.divide(u@v,divisor,out=np.full_like(divisor,np.nan),where=divisor>0)

def simulate(o,values,step=192):
    I,Q,E=o['I'],o['Q'],o['E']
    trip,exp=o['trip'],o['exp']
    n,b=o['n'],o['b']
    ok,counts=o['ok'],o['counts']
    edge=o['edge']
    c=o['city']
    L=csr_matrix((np.ones(len(trip)),(exp,np.arange(len(trip)))),shape=(len(n),len(trip)))
    F=csr_matrix((np.ones(len(trip)),(trip,np.arange(len(trip)))),shape=(N,len(trip)))[ok]
    nodes=[v for v in o['nodes'].values() if len(v)>=5]
    common=list(dict.fromkeys(o['C']))
    M=indicator(nodes+common)
    sizes=np.array(list(map(len,nodes+common)))
    idx=M.indices
    ep=np.repeat(np.arange(len(sizes)),sizes)
    cutoff=int(M.indptr[len(nodes)])
    G=csr_matrix((np.ones(len(idx)),(idx,np.arange(len(idx)))),shape=(N,len(idx)))[ok]
    G0=G[:,:cutoff]
    out={}
    for start in range(0,values.shape[1],step):
        Y=values[:,start:start+step]
        low=I@Y/n[:,None]; high=Q@Y/b[:,None]
        rv=((Y[trip]-low[exp])*(Y[trip]-high[exp])<0).astype(float)
        per_exp=(L@rv)/n[:,None]
        per_edge=E@per_exp
        per_city=(F@rv)/counts[ok,None]
        grp=M@Y/sizes[:,None]
        above=(Y[idx]>grp[ep]).astype(float)
        below=(Y[idx]<grp[ep]).astype(float)
        count0=G0@above[:cutoff]
        count1=G@above
        on_nodes=(count0>0)&(G0@below[:cutoff]>0)
        on_edges=(count1>0)&(G@below>0)
        first_on_edge=(on_edges&(~on_nodes)).sum(axis=0)
        tag=c['cycle'].astype(bool)
        if start==0:
            assert np.allclose(per_city[:,0],c['rate']) and np.allclose(per_edge[:,0],edge['rate'])
        delta_cycle=per_city[tag].mean(axis=0)-per_city[~tag].mean(axis=0) if tag.any() and not tag.all() else np.full(Y.shape[1],np.nan)
        results=dict(edge_J=corr_batch(edge['J'],per_edge),city_m=corr_batch(c['m'],per_city),
           city_J=corr_batch(c['mean_J'],per_city),city_gaussian=corr_batch(c['gaussian_score'],per_city),
           pair_first=first_on_edge,
           D_rate=corr_batch(o['d'],per_exp),cycle_delta=delta_cycle,
           city_risk=(per_city>0).mean(axis=0),comparison_rate=rv.mean(axis=0),
           mean_flip_rate=per_city.mean(axis=0))
        for k,v in results.items():out.setdefault(k,[]).append(v)
    return {k:np.concatenate(v) for k,v in out.items()}

def quantify(a):
    v=a[0]
    b=a[1:]
    assert np.isfinite(a).all()
    lo,md,hi=np.quantile(b,[.025,.5,.975])
    pmin=(1+np.sum(b<=v+1.e-12))/(len(b)+1)
    pmax=(1+np.sum(b>=v-1.e-12))/(len(b)+1)
    return dict(observed=v,q025=lo,null_median=md,q975=hi,
                p_left=pmin,p_right=pmax,p_two=min(1,2*min(pmin,pmax)))

def test(number):
    T=time.perf_counter()
    values=permutations(number)
    summary=[];all_draws=[]
    for design in ['refit','original']:
        data={}
        for i,(label,nodes) in enumerate(memberships(design).items()):
            o=compute(nodes)
            data[label]=simulate(o,values)
            if (i+1)%15==0:print(design,i+1,round(time.perf_counter()-T,1),flush=True)
        for metric in data[REF]:
            full=np.array([row[metric] for row in data.values()])
            for estimand,x in [('median45',np.nanmedian(full,axis=0)),('reference',data[REF][metric])]:
                if not np.isfinite(x).all():raise RuntimeError('Undefined statistic')
                for scheme,z in [('shuffle',x[1:number+1]),('GDP5',x[number+1:])]:
                    row=dict(variant=design,statistic=metric,aggregation=estimand,shuffle=scheme,
                             permutations=number,seed=SEED,**quantify(np.r_[x[0],z]))
                    summary.append(row)
                    if estimand=='median45':
                        if metric in ['edge_J','D_rate','cycle_delta','city_m','comparison_rate','pair_first']:
                            print(design,metric,scheme,*(round(row[k],4) for k in ['observed','q025','null_median','q975','p_two']),flush=True)
                        all_draws.append((design+'_'+metric+'_'+scheme,z))
    save('permutation_summary.csv',summary)
    save('permutation_draws.csv',[dict(replicate=i+1,**{k:v[i] for k,v in all_draws}) for i in range(number)])

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--n',type=int,default=1999)
    with threadpool_limits(limits=1):
        test(parser.parse_args().n)
