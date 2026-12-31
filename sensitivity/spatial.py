"""Distance concentration of reference groups and spatial association of reversal rates."""
from itertools import combinations
import numpy as np
from topology import SUPP, OUT, REF, read, save, memberships, N

SEED, DRAWS = 620427, 9999


def distances():
    coords = read(SUPP/"input/centroids.csv")
    source = [r for r in read(SUPP/"input/city_regions.csv") if r["id"]]
    assert [(v["id"],v["adcode"]) for v in coords]==[(v["id"],v["adcode"]) for v in source]
    lon,lat = np.radians([[float(r["longitude"]),float(r["latitude"])] for r in coords]).T
    z = np.sin((lat[:,None]-lat)/2)**2
    z += np.outer(np.cos(lat),np.cos(lat))*np.sin((lon[:,None]-lon)/2)**2
    D = 2*6371.0088*np.arcsin(np.sqrt(np.clip(z,0,1)))
    assert D.shape==(N,N) and np.allclose(D,D.T) and np.all(D[np.triu_indices(N,1)]>0)
    return D


def concentration(D):
    # Reassign the same 291 locations across all nodes in each draw.
    rng = np.random.default_rng(SEED)
    perms = np.vstack([np.arange(N)]+[rng.permutation(N) for _ in range(DRAWS)])
    ref = memberships("original")[REF]
    groups = {str(k):v for k,v in ref.items() if len(v)>=5}
    assert len(groups)==39
    groups["10+13"] = ref[10]|ref[13]
    out = []
    for k,group in groups.items():
        a,b = np.array(list(combinations(sorted(group),2))).T
        vals = np.concatenate([D[p[:,a],p[:,b]].mean(1) for p in np.array_split(perms,40)])
        observed,null = vals[0],vals[1:]
        p = (1+(null<=observed+1e-9).sum())/(DRAWS+1)
        out.append(dict(node=k,cities=len(group),distance_km=observed,null_mean=null.mean(),
                        null_sd=null.std(ddof=1),z=(observed-null.mean())/null.std(ddof=1),
                        p_lower=p,seed=SEED,draws=DRAWS))
    adjusted=0.
    for i,v in enumerate(sorted(out,key=lambda item:item["p_lower"])):
        adjusted=max(adjusted,min(1.,(len(out)-i)*v["p_lower"]))
        v["p_holm"]=adjusted
    save("spatial_groups.csv",out)
    print("Holm discoveries, including union:",sum(r["p_holm"]<=.05 for r in out))
    for r in out:
        if r["node"] in ["10","13","56","59","62","64","68","10+13"]:
            print(r["node"],r["distance_km"],r["null_mean"],r["z"],r["p_lower"],r["p_holm"])


def moran(D):
    # Fixed eligible locations, directed row-standardized nearest-neighbor weights.
    records = read(OUT/"cities.csv")
    out = []
    for j,design in enumerate(["original","refit"]):
        data = [r for r in records if r["design"]==design and r["run"]==REF]
        ix = [int(r["city_id"])-1 for r in data]
        n = len(ix)
        mat = D[np.ix_(ix,ix)]
        np.fill_diagonal(mat,np.inf)
        nearest = np.argsort(mat,axis=1,kind="stable")
        x = np.array([float(r["rate"]) for r in data])
        x -= x.mean()
        rng = np.random.default_rng(SEED+1+j)
        vals = np.vstack([x]+[rng.permutation(x) for _ in range(DRAWS)])
        for k in (4,8,12):
            lag = sum(vals[:,nearest[:,l]] for l in range(k))/k
            result = (vals*lag).sum(axis=1)/(x@x)
            expected = -1/(n-1)
            p = (1+(np.abs(result[1:]-expected)>=abs(result[0]-expected)-1e-12).sum())/(1+DRAWS)
            out.append(dict(design=design,n=n,neighbors=k,moran=result[0],expected=expected,
                            p_two=p,seed=SEED+1+j,draws=DRAWS))
    adjusted=0.
    for i,v in enumerate(sorted(out,key=lambda item:item["p_two"])):
        adjusted=max(adjusted,min(1.,(len(out)-i)*v["p_two"]))
        v["p_holm"]=adjusted
    save("spatial_reversals.csv",out)
    print(out)


if __name__=="__main__":
    D=distances()
    concentration(D)
    moran(D)
