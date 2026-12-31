"""Rebuild the adaptive fits from the processed 72 indicators with four held out."""
from pathlib import Path
import sys, csv, json
from itertools import product

HERE = Path(__file__).resolve().parent
SUPP = HERE.parent
sys.path.insert(0, str(SUPP))
import reproduce as rp
from threadpoolctl import threadpool_limits
import numpy as np
from sklearn.impute import KNNImputer
from sklearn.decomposition import PCA

OUT = HERE/'tables'
OUT.mkdir(exist_ok=True)
def save(file, rows):
    rows = list(rows)
    with (OUT / file).open('w',encoding='utf-8-sig', newline='') as dst:
        wr=csv.DictWriter(dst,fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)

def raw_matrix():
    # Numeric entries from the 291-city matrix after unit conversion and
    # missingness screening. NaN marks each gap before imputation.
    with np.load(HERE/'inputs.npz',allow_pickle=False) as data:
        names=data['columns'].tolist()
        header=dict(zip(names,data['labels'].tolist()))
        X=data['values']
        assert np.array_equal(data['city_id'], [int(row['id']) for row in rp.read('profiles.csv')])
    assert X.shape==(291,72) and np.isnan(X).sum()==180
    assert np.array_equal(X[:,names.index('AG')], np.array([float(r['industrial_revenue']) for r in rp.read('profiles.csv')]))
    return header, names, X

def preprocess(X):
    Z=(X-np.nanmean(X,axis=0))/np.nanstd(X,axis=0)
    Z=KNNImputer(n_neighbors=5, weights='uniform').fit_transform(Z)
    order=list(range(Z.shape[1]))
    while True:
        R=np.abs(np.corrcoef(Z[:,order],rowvar=False))
        np.fill_diagonal(R,0.)
        i,j=np.unravel_index(np.triu(R,1).argmax(),R.shape)
        if R[i,j]<=0.70:break
        order.pop(i if R[i].sum()>R[j].sum() else j)
    return order, np.ascontiguousarray(Z[:,order])

def run():
    header,names,X=raw_matrix()
    all_order,original=preprocess(X)
    original_ref=np.array([list(map(float,list(r.values())[2:])) for r in rp.read('standardized.csv')])
    assert original.shape==original_ref.shape
    delta=np.max(abs(original-original_ref))
    print("Raw to archived 48 indicators, maximum absolute difference",delta,flush=True)
    assert delta<1e-9
    drop={'AG','AH','AI','AJ'}
    assert {n for n in names if header[n].startswith(('2-13 ','2-14 '))}==drop
    inputs=[i for i,k in enumerate(names) if k not in drop]
    selected,features=preprocess(X[:,inputs])
    kept=[inputs[j] for j in selected]
    assert not drop & {names[k] for k in kept}
    assert len(kept)==45
    save('screen.csv', [dict(index=i+1,column=k,indicator=header[k],original=int(i in all_order),
               excluded=int(k in drop),refit=int(i in kept)) for i,k in enumerate(names)])
    save('refit_matrix.csv', [dict(id=i+1,**dict(zip([names[j] for j in kept],values)))
                              for i,values in enumerate(features)])
    print("Selection",features.shape,"missing before imputation",np.isnan(X[:,inputs]).sum(),flush=True)
    pca=PCA(n_components=2,svd_solver="full")
    lens=pca.fit_transform(features)
    cluster=rp.cluster_function(features)
    data=[]
    for r,g,s in product([4,5,6],[15,20,25],range(42,47)):
        run=f"frequency_local_{r}_{g}_{s}"
        cells=rp.cover(lens,r,g/100,'frequency')
        nodes,_=rp.fit(cells,cluster,s,"local")
        assert set().union(*nodes.values())==set(range(1,292))
        for key,val in nodes.items():
            data.append(dict(run=run,node=key,members=' '.join(map(str,sorted(val)))))
        if s==46:print(run,len(nodes),flush=True)
    save('refit_memberships.csv',data)
    (OUT/'refit_diagnostics.json').write_text(json.dumps(dict(max_abs_difference_v7=delta,
           retained=len(kept),missing=int(np.isnan(X[:,inputs]).sum()),pca_variance=pca.explained_variance_ratio_.tolist(),
           original_features=original.shape[1],excluded_columns=sorted(drop)),indent=2),encoding='utf-8')

if __name__=='__main__':
    with threadpool_limits(limits=1):
        run()
