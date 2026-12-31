"""Minimum simplex dimension revealing a sign change, with fixed-support thresholds.
Uses nested families of all admissible intersections. Table 10 is a separate endpoint test.
"""
from topology import *
from analyze import intersection_test

def order_test(obj,minimum=5):
    V=obj['nodes']
    margins=(0,.01,.05,.10)
    mu={}; first=np.full((N,len(margins)),-1,dtype=int)
    rows=[];simplex=set()
    for i,g in enumerate(obj['inv']):
        low=np.inf;high=-np.inf
        n_all=0; seen=set();edge_eligible=False
        record=dict(city_id=i+1,city=names[i],membership_count=len(g))
        for k in range(1,len(g)+1):
            for sub in combinations(g,k):
                core=frozenset.intersection(*(V[u] for u in sub))
                if len(core)<minimum:continue
                simplex.add(sub)
                edge_eligible |= k==2
                if core in seen:continue
                seen.add(core)
                if core not in mu:mu[core]=sum(y[j] for j in sorted(core))
                benchmark=(mu[core]-y[i])/(len(core)-1)
                low=min(low,benchmark);high=max(high,benchmark);n_all+=1
            if k==1:
                record.update(min_full_peer=low if seen else None, max_full_peer=high if seen else None,
                             full_groups=n_all)
            if k==2:record.update(min_pair_or_full=low if seen else None,max_pair_or_full=high if seen else None)
            for h,t in enumerate(margins):
                if first[i,h]<0 and low<y[i]*(1-t) and high>y[i]*(1+t):first[i,h]=k-1
        if edge_eligible:
            record.update(value=y[i],min_peer=low,max_peer=high,all_distinct_groups=n_all,
                          dimension=first[i,0],dim_1pct=first[i,1],dim_5pct=first[i,2],dim_10pct=first[i,3])
            rows.append(record)
    ok=obj['ok']
    assert len(ok)==len(rows)
    assert {i+1 for i in ok}=={r['city_id'] for r in rows}
    sdim=Counter(len(t)-1 for t in simplex)
    all_d=first[ok]
    # This is a stronger definition than the edge-local endpoint check.
    # A city cannot be newly detected by the full-to-pair comparison if
    # some other sufficiently large full node already reverses its sign.
    inc=set(np.where(first[:,0]==1)[0])
    direct,both,_=intersection_test(obj,'','',[])
    assert inc<=both-direct
    s=dict(eligible=len(ok),max_supported_dimension=max(sdim),nodes_supported=sdim[0],
           edges_supported=sdim[1],triangles_supported=sdim[2],
           endpoints_only_missed=len(both-direct),full_first=int(np.sum(all_d[:,0]==0)),
           pair_first=len(inc),higher_first=int(np.sum(all_d[:,0]>=2)),
           triple_first=int(np.sum(all_d[:,0]==2)),order4plus=int(np.sum(all_d[:,0]>=3)),
           any_order=int(np.sum(all_d[:,0]>=0)),
           never=int(np.sum(all_d[:,0]<0)),max_added=max(0,int(all_d[:,0].max())),
           pair_ge5pct_both_sides=int(np.sum((all_d[:,0]==1)&(all_d[:,2]==1))))
    s['pair_fraction_table4']=s['pair_first']/obj['overall']['cities_reversed']
    for j,t in enumerate(margins[1:],1):
        z=all_d[:,j]
        for k in (0,1,2):
            s[f'dim_{k}_margin_{round(t*100)}']=int(np.sum(z==k))
    return s,rows

def main():
    full=[];individual=[]
    for v in ['original','refit']:
        for run,ns in memberships(v).items():
            o=compute(ns)
            item,detail=order_test(o)
            full.append(dict(design=v,run=run,**item))
            for r in detail:individual.append(dict(design=v,run=run,**r))
            if run==REF:print(v,item,flush=True)
        d=[row for row in full if row['design']==v]
        for k in ['full_first','pair_first','higher_first','triple_first','order4plus','any_order',
                 'max_supported_dimension','pair_fraction_table4','pair_ge5pct_both_sides','dim_1_margin_5']:
            a=np.array([r[k] for r in d]);print(v,k,min(a),np.median(a),max(a),sum(a>0))
        print('intersection-only count vs local method matches',sum(r['pair_first']==r['endpoints_only_missed'] for r in d))
    save('dimension_by_city.csv',individual)
    save('dimension_by_fit.csv',full)

if __name__=='__main__':main()
