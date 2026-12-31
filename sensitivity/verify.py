"""Independent cross-checks with direct leave-one-out means and GUDHI."""
from topology import *
from deletion import delete_one
import gudhi
from math import fsum, asin, acos, pi, sqrt
from scipy.stats import spearmanr

def beta(lists):
    tree=gudhi.SimplexTree()
    for seq in lists:
        if len(seq)<=3:tree.insert(seq)
        else:
            for t in combinations(seq,3):tree.insert(t)
    tree.compute_persistence(homology_coeff_field=2,persistence_dim_max=True)
    return tree.betti_numbers()[1]

def main():
    gold={(r['design'],r['run']):r for r in read(OUT/'by_fit.csv')}
    dims={(r['design'],r['run'],int(r['city_id'])-1):int(r['dimension']) for r in read(OUT/'dimension_by_city.csv')}
    trials=0; ndel=0
    for design in ['original','refit']:
        for run,nodes in memberships(design).items():
            o=compute(nodes)
            inv=o['inv']
            b=beta(inv)
            assert b==o['info']['b1']
            db=delete_one(o)
            for i in range(N):
                if db[i] or run==REF or i%31==0:
                    assert beta(inv[:i]+inv[i+1:])-b==db[i]
                    ndel+=1
            r=gold[design,run]
            seen={}; J=[]; scores=[]; predicted=defaultdict(dict)
            for a,b0 in combinations(nodes,2):
                s=nodes[a]&nodes[b0]
                if len(s)<5:continue
                J.append(len(s)/len(nodes[a]|nodes[b0]))
                hints=[]
                for v in (a,b0):
                    t=nodes[v]
                    if t==s:continue
                    prob=asin(sqrt((len(t)-len(s))/(len(s)*(len(t)-1))))/pi
                    assert prob<=asin(sqrt((1-J[-1])/(len(s)-J[-1])))/pi+1e-12
                    hits=[]
                    for i in s:
                        predicted[i][s,t]=prob
                        lo=fsum(y[j] for j in s if j!=i)/(len(s)-1)
                        hi=fsum(y[j] for j in t if j!=i)/(len(t)-1)
                        hit=int(min(lo,hi)<y[i]<max(lo,hi))
                        hits.append(hit)
                        seen[(i,s,t)]=hit
                    hints.append(mean(hits))
                scores.append(mean(hints))
            assert len(seen)==int(r['comparisons']) and sum(seen.values())==int(r['reversals'])
            assert np.allclose([mean(predicted[i].values()) for i in o['ok']],
                               o['city']['gaussian_score'],rtol=0,atol=1.e-12)
            assert abs(spearmanr(np.round(J,12),np.round(scores,12)).statistic-float(r['edge_J_vs_rate']))<1e-9
            trials+=len(seen)
            # Enumerate all intersections by progressively adding vertices.
            for i in o['ok']:
                candidates={nodes[v] for v in inv[i] if len(nodes[v])>=5}
                cur=candidates.copy()
                k=0
                while True:
                    vals=[fsum(y[j] for j in s if i!=j)/(len(s)-1) for s in cur]
                    if min(vals)<y[i]<max(vals):break
                    new=cur | {s&c for s in cur for c in candidates if len(s&c)>=5}
                    if new==cur:
                        k=-1
                        break
                    cur=new;k+=1
                assert k==dims[design,run,i]
    print('Verified all 90 first Betti numbers,',ndel,'city deletions,',trials,'distinct within-fit comparisons and',len(dims),'city dimensions.')
    # Normalized variance is one. Compute covariance from the two coefficient
    # vectors to check which nested set determines it in the Gaussian argument.
    size_pairs={(int(r['n']),int(r['b'])) for r in read(OUT/'expansions_reference.csv')}
    for n,b in size_pairs:
        x=np.zeros(b)
        x[:n]=-1/n
        x[0]+=1
        z=np.full(b,-1/b)
        z[0]+=1
        assert abs(x@z-x@x)<1e-12 and abs(x@z-(1-1/n))<1e-12
        rho=(x@z)/sqrt((x@x)*(z@z))
        assert abs(acos(rho)-asin(sqrt((b-n)/(n*(b-1)))))<1e-12
    print('Checked covariance and angle for',len(size_pairs),'reference size pairs.')
    rng=np.random.default_rng(8371)
    for n,b in [(5,6),(5,9),(5,20),(12,29)]:
        # Bivariate Gaussian sign check using individual, other shared, additional totals.
        target=asin(sqrt((b-n)/(n*(b-1))))/pi
        x,z,u=rng.standard_normal((3,200000))
        ref=z*sqrt(n-1)
        prob=np.mean((x-ref/(n-1))*(x-(ref+u*sqrt(b-n))/(b-1))<0)
        assert abs(target-prob)<0.004
        print('Gaussian check',n,b,round(target,5),round(prob,5))

if __name__=='__main__':main()
