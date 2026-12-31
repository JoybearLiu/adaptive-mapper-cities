from topology import reduce_chain, combinations, np
def delete_one(o):
    # Delete a city from fixed nodes (not refit). Count changes of beta_1 via boundary ranks.
    from collections import Counter
    inv=o['inv'];nodes=o['nodes'];edges=o['edges']
    ec={t:len(s) for t,s in edges.items()}
    tr=Counter(t for g in inv for t in combinations(sorted(g),3))
    col={e:1<<j for j,e in enumerate(edges)}
    bits={t:sum(col[e] for e in combinations(t,2)) for t in tr}
    permanent={}
    for t,n in tr.items():
        if n>=2:
            x=reduce_chain(bits[t],permanent)
            if x:permanent[x.bit_length()-1]=x
    short={t:bits[t] for t in tr if tr[t]==1}
    impact=[]
    for i,g in enumerate(inv):
        changes={tuple(e) for e in combinations(g,2) if ec[e]==1}
        df={t for t in combinations(g,3) if tr[t]==1}
        if not changes and not df:
            impact.append(0);continue
        if not changes:
            dim=o['info']['b0']+len(edges)-len(nodes)
        else:
            parent=list(range(len(nodes)+1))
            def find(v):
                while parent[v]!=v:v=parent[v]
                return v
            dim=0
            for e in edges:
                if e not in changes:
                    p,q=map(find,e)
                    if p==q:dim+=1
                    else:parent[p]=q
        piv=dict(permanent)
        for t,bit in short.items():
            if t not in df:
                x=reduce_chain(bit,piv)
                if x:piv[x.bit_length()-1]=x
        b1=dim-len(piv)
        impact.append(b1-o['info']['b1'])
    return np.array(impact)
