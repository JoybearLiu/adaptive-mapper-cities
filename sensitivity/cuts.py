"""Verify the cut identity and the role of local connected components."""
from topology import *
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

def components(k,rows):
    if not rows:return k,np.arange(k)
    a,b=zip(*rows)
    return connected_components(csr_matrix((np.ones(len(rows)),(a,b)),shape=(k,k)),directed=False)

def analyze_cell(o,i):
    V=o['nodes']
    vertices=[V[v] for v in o['inv'][i] if len(V[v])>=5]
    allowed={S:j for j,S in enumerate(vertices)}
    small=[]; large=set()
    for a,b in combinations(range(len(vertices)),2):
        c=vertices[a]&vertices[b]
        if len(c)<5:continue
        small.append((a,b))
        z=allowed.setdefault(c,len(allowed))
        for u in (a,b):
            if z!=u:large.add((z,u))
    k=len(allowed); t=len(large)
    assert t==o['counts'][i] and t>0
    b0,labels=components(k,sorted(large))
    assert b0==components(len(vertices),small)[0]
    means=np.array([sum(y[j] for j in sorted(g) if j!=i)/(len(g)-1) for g in allowed])
    sign=np.sign(y[i]-means).astype(int)
    assert np.all(sign!=0)
    incidence=np.zeros((t,k),dtype=np.int64)
    for e,(a,b) in enumerate(sorted(large)):
        incidence[e,a]=1;incidence[e,b]=-1
    lap=incidence.T@incidence
    eigen=np.linalg.eigvalsh(lap)
    assert (abs(eigen)<1.e-8).sum()==b0
    flips=int(o['r'][i])
    energy=int(sign@lap@sign)
    assert energy==4*flips
    # If full nodes agree, every opposing intersection is strictly smaller
    # than both parents. Its incident edges all cross the cut.
    if np.ptp(sign[:len(vertices)])==0:
        dissent=np.where(sign!=sign[0])[0]
        degrees=np.diag(lap)[dissent]
        assert np.all(degrees>=2) and degrees.sum()==flips
    opposite=int(np.ptp(sign)>0)
    mixed=sum(int(np.ptp(sign[labels==h])>0) for h in range(b0))
    assert (mixed>0)==(flips>0)
    gap=opposite-int(flips>0)
    assert not gap or b0>1
    lower=upper=0.
    for h in range(b0):
        idx=labels==h
        if sum(idx)<2:continue
        lv=np.linalg.eigvalsh(lap[idx,:][:,idx])
        pos=int(np.sum(sign[idx]>0)); neg=sum(idx)-pos
        lower+=lv[1]*pos*neg/sum(idx)
        upper+=lv[-1]*pos*neg/sum(idx)
    assert lower<=flips+1.e-8 and flips<=upper+1.e-8
    return dict(city_id=i+1,city=names[i],vertices=k,full_nodes=len(vertices),components=b0,edges=t,
                positive=int(sum(sign>0)),negative=int(sum(sign<0)),energy=energy,flips=flips,rate=flips/t,
                mixed_components=mixed,both_signs=opposite,gap=gap,bound_low=lower/t,bound_high=min(1.,upper/t))
def main():
    checks=[];individual=[]
    dd={(d['design'],d['run']):d for d in read(OUT/'dimension_by_fit.csv')}
    first={(d['design'],d['run'],int(d['city_id'])):int(d['dimension'])
           for d in read(OUT/'dimension_by_city.csv')}
    for v in ['original','refit']:
        for run,V in memberships(v).items():
            o=compute(V)
            rows=[analyze_cell(o,i) for i in o['ok']]
            for r in rows:
                dim=first[v,run,r['city_id']]
                assert (dim in (0,1))==bool(r['both_signs'])
                if dim==1:
                    assert r['flips']>=2
                if r['gap']:
                    assert dim==0
            connected=sum(r['components']==1 for r in rows)
            n=len(rows)
            broad=sum(r['both_signs'] for r in rows)
            selected=sum(r['flips']>0 for r in rows)
            assert broad==sum(int(dd[v,run][field]) for field in ['full_first','pair_first'])
            gap=sum(r['gap'] for r in rows)
            assert selected==o['overall']['cities_reversed'] and gap==broad-selected
            item=dict(design=v,run=run,eligible=n,connected=connected,disconnected=n-connected,
                      edge_rule=selected,all_at_d1=broad,gap=gap,
                      disconnected_fraction=1-connected/n,opposite_gap_share=gap/broad)
            checks.append(item)
            individual.extend(dict(design=v,run=run,**r) for r in rows)
            if run==REF:
                print(item)
                print([r for r in rows if r['city'] in ['Ningbo','Ya’an','Rizhao'] or r['gap']])
        d=[r for r in checks if r['design']==v]
        for key in ['disconnected','gap','opposite_gap_share']:
            a=np.array([r[key] for r in d])
            print(v,key,min(a),median(a),max(a),sum(a>0))
    save('cuts_by_fit.csv',checks)
    save('cuts_by_city.csv',individual)
    print(len(individual),'city-fit checks',sum(r['edges'] for r in individual),'comparisons')

if __name__=='__main__':main()
