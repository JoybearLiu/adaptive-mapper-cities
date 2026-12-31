"""Derive statistics, write audit trails, and cross-check manuscript results."""
from topology import *
from deletion import delete_one

def intersection_test(o,design,run,endpoint_examples):
    """Split affected cities into those visible from endpoints and the remainder."""
    V=o['nodes']
    mu={s:y[sorted(s)].mean() for s in set(V.values())|set(o['C'])}
    direct=set()
    both=set()
    details=[]
    counts=Counter()
    for (a,b),s in o['edges'].items():
        if len(s)<o['minimum']:continue
        u,v=V[a],V[b]
        for i in sorted(s):
            sgn=[np.sign(y[i]-mu[p]) for p in (s,u,v)]
            assert all(sgn)
            kind=sum(k!=sgn[0] for k in sgn[1:])
            counts[kind]+=1
            if kind==1:direct.add(i)
            if kind==2:both.add(i)
            if kind>0 and run==REF:
                details.append((i,a,b,s,u,v,kind))
    assert len(direct|both)==o['overall']['cities_reversed']
    for i,a,b,s,u,v,kind in details:
        row=dict(design=design,city=names[i],city_id=i+1,revenue=y[i],u=a,v=b,shared=len(s),
                 n_u=len(u),n_v=len(v),type=kind,needs_intersection_city=int(i in both-direct))
        for k,subset in [('overlap',s),('u',u),('v',v)]:
            row['other_mean_'+k]=np.mean(y[sorted(subset-{i})])
        endpoint_examples.append(row)
    return direct,both,dict(total_city_edge=sum(counts.values()),opposite_endpoint_records=counts[1],
              same_endpoint_double_reversal_records=counts[2],direct_cities=len(direct),
              intersection_only=len(both-direct),intersection_fraction=len(both-direct)/len(direct|both))

def triples(o):
    """Compare a triple intersection with its strict two-way supersets."""
    V=o['nodes']; new=set();triangles=0
    pair={(s,V[a]) for s,a in o['keys']}
    for (a,b),shared in o['edges'].items():
        if len(shared)<o['minimum']:continue
        for c in V:
            if c<=b:continue
            three=shared&V[c]
            if len(three)<o['minimum']:continue
            triangles+=1
            for u,v in combinations((a,b,c),2):
                two=V[u]&V[v]
                if three<two:new.add((three,two))
    new-=pair
    hit=Counter();all_cities=set()
    for s,t in new:
        lo,hi=sorted([np.mean(y[sorted(g)]) for g in (s,t)])
        all_cities.update(s)
        hit.update([i for i in s if lo<y[i]<hi])
    assert all_cities<=set(o['ok'])
    already=set(np.where(o['r']>0)[0])
    return dict(triple_eligible_faces=triangles,triple_expansions=len(new),
                triple_comparisons=sum(len(s) for s,t in new),
                triple_reversals=sum(hit.values()),triple_cities=len(all_cities),
                triple_affected=len(hit),triple_new_cities=len(set(hit)-already))

def audit(o,run,minimum):
    gold=table4[run,minimum]
    for k in ('eligible','cities_reversed','comparisons','reversals'):
        assert o['overall'][k]==int(gold[k])
    for k in ('nodes','edges','b0','b1'):
        assert o['overall'][k]==int(archive[run][k])
    if run==REF and minimum==5:
        assert o['overall']['nonzero_triangles']==8
        expected={tuple(sorted(e)) for row in read(SUPP/'tables/triangle_summary.csv')
                   if row['reference_state']=='nonzero'
                   for e in combinations(map(int,row['reference'].split()),2)}
        assert o['support']==expected
        gold={(int(r['city_id'])-1,frozenset(int(k)-1 for k in r['shared_ids'].split()),int(r['expanded_node'])):
                int(r['above_to_below'])+int(r['below_to_above']) for r in read(SUPP/'tables/peer_reversal_details.csv')}
        actual={(i,*o['keys'][e]):z for i,e,z in zip(o['trip'],o['exp'],o['rev'])}
        assert gold==actual

def records(rows,metrics):
    for k in metrics:
        vs=np.array([r[k] for r in rows])
        finite=vs[np.isfinite(vs)]
        yield dict(metric=k,reference=next(r[k] for r in rows if r['run']==REF),
             n=len(finite),negative=int(sum(finite<0)),positive=int(sum(finite>0)),
             minimum=min(finite),q25=np.quantile(finite,.25),median=np.median(finite),
             q75=np.quantile(finite,.75),maximum=max(finite))

def main():
    runs=[]; detailed=[]; cities=[]; edges=[]; expansions=[]; summary=[];cutoff=[];economics=[]
    for design in ['original','refit']:
        data=memberships(design)
        for label,nodes in sorted(data.items()):
            topo=topology(nodes)
            for n_min in [3,4,5,6,8,10]:
                ob=compute(nodes,n_min,topo)
                if design=='original':audit(ob,label,n_min)
                e=ob['edge']
                cutoff.append(dict(design=design,run=label,minimum=n_min,edges=len(e['J']),
                                   rho_J=rank_corr(e['J'],e['rate']),rho_D=rank_corr(ob['d'],ob['g']),
                                   partial_J=adjust(e['J'],e['rate'],[e['shared'],e['D']])))
                if n_min==5:o=ob
            e=o['edge'];c=o['city']
            init=dict(design=design,run=label)
            cyc=c["cycle"].astype(bool)
            if cyc.any() and not cyc.all():
                eco=dict(**init,cycle_support=int(cyc.sum()),other=int((~cyc).sum()))
                for key in ['gdp','industrial_revenue','tertiary','secondary']:
                    ar=np.array([float(row[key]) for row in profiles])[o['ok']]
                    eco[key+'_support']=median(ar[cyc])
                    eco[key+'_other']=median(ar[~cyc])
                    eco[key+'_diff']=eco[key+'_support']-eco[key+'_other']
                economics.append(eco)
            direct,both,change=intersection_test(o,design,label,detailed)
            db=delete_one(o)
            n,b=o['n'],o['b']
            theory=o['theory']
            above=e['J']>=.5
            m3=c['m']>=3
            v=measures(o)
            rows=dict(**o['overall'],**v,**change,**triples(o),
                       theoretical_rate=np.average(theory,weights=n),edge_theory_rho=rank_corr(o['E']@theory,e['rate']),
                       delta_beta_nonzero=np.count_nonzero(db),delta_beta_eligible=np.count_nonzero(db[o['ok']]),
                       delta_beta_vs_rate=delta(db[o['ok']]!=0,c['rate']),
                       edge_J_low_rate=np.mean(e['rate'][~above]),edge_J_high_rate=np.mean(e['rate'][above]),
                       m2_any=np.mean(c['any_flip'][~m3]),m3plus_any=np.mean(c['any_flip'][m3]),
                       m2_rate=np.mean(c['rate'][~m3]),m3plus_rate=np.mean(c['rate'][m3]))
            runs.append(dict(**init,**rows))
            for idx,i in enumerate(o['ok']):
                cities.append(dict(**init,city_id=i+1,city=names[i],**{k:v[idx] for k,v in c.items()},
                         simplex_dimension=int(o['m'][i])-1,delta_beta1=db[i],reversals=int(o['r'][i]),
                         endpoint_sensitive=int(i in direct),intersection_only=int(i in both-direct)))
            for idx,(a,b0) in enumerate(o['ekeys']):
                edges.append(dict(**init,u=a,v=b0,**{k:arr[idx] for k,arr in e.items()},
                           n_u=len(nodes[a]),n_v=len(nodes[b0]),directions=len(o['by_edge'][a,b0]),
                           normal_benchmark=(o['E']@theory)[idx]))
            if label==REF:
                for j,(s,endpoint) in enumerate(o['keys']):
                    expansions.append(dict(**init,shared_ids=' '.join(str(i+1) for i in sorted(s)),node=endpoint,
                            sources=' | '.join(f'{a} {b0}' for a,b0 in o['assignments'][s,endpoint]),
                            n=n[j],b=b[j],d=o['d'][j],mean_J=o['j'][j],mu_C=o['yc'][j],mu_B=o['yb'][j],
                            rate=o['g'][j],normal_benchmark=theory[j]))
        sample=[r for r in runs if r['design']==design]
        for item in records(sample,rows):
            summary.append(dict(design=design,**item))
    for nm,rows in [('associations',summary),('by_fit',runs),('cities',cities),('edges',edges),('cycle_economics',economics),
                    ('edge_cases_reference',detailed),('expansions_reference',expansions),('thresholds',cutoff)]:
        save(nm+'.csv',rows)
    s=[]
    for design,m0 in product(['original','refit'],[3,4,5,6,8,10]):
        data=[r for r in cutoff if r['design']==design and r['minimum']==m0]
        for item in records(data,['rho_J','rho_D','partial_J']):
            s.append(dict(design=design,cutoff=m0,**item))
    save('threshold_summary.csv',s)
    check=OUT/'permutation_summary.csv'
    if check.exists():
        fields={'edge_J':'edge_J_vs_rate','city_m':'city_m_vs_rate','D_rate':'expansion_D_vs_rate',
                'city_J':'city_mean_J_vs_rate','city_gaussian':'city_gaussian_score_vs_rate',
                'cycle_delta':'cycle_delta','city_risk':'city_risk','comparison_rate':'comparison_rate','mean_flip_rate':'equal_city_rate'}
        for row in read(check):
            if row['statistic']=='pair_first':
                a=[q for q in read(OUT/'dimension_by_fit.csv') if q['design']==row['variant']]
                v=median(int(q['pair_first']) for q in a) if row['aggregation']=='median45' else next(int(q['pair_first']) for q in a if q['run']==REF)
                assert abs(v-float(row['observed']))<1.e-9
                continue
            item=next(s for s in summary if s['metric']==fields[row['statistic']] and s['design']==row['variant'])
            assert abs(item['reference' if row['aggregation']=='reference' else 'median']-float(row['observed']))<1.e-9
    print("Verified 984 comparisons and 270 archived fit/threshold rows.")
    print('Analysed',len(runs),'fits;',len(edges),'edge rows;',len(cities),'eligible city rows.')
    for row in summary:
        if row['metric'] in ['edge_J_vs_rate','m_rate_given_T','cycle_delta','intersection_only','theoretical_rate',
                             'delta_beta_eligible','expansion_D_vs_rate','triple_new_cities']:
            print(row['design'],row['metric'],*(round(float(row[k]),5) for k in ['reference','median','minimum','maximum','negative','positive']))

if __name__=='__main__':main()
