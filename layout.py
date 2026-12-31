"""Assign fixed coordinates from the reference graph; no economic attributes."""
from reproduce import read,write,make_graph
import math
import networkx as nx
import numpy as np
from itertools import combinations

ref={int(x['node']):set(map(int,x['members'].split())) for x in read('reference.csv')}
G=make_graph(ref)
cc=G.subgraph(max(nx.connected_components(G),key=len)).copy()
xy=nx.kamada_kawai_layout(cc,weight=None)
V=sorted(cc)
a=np.array([xy[i] for i in V])
a=(a-a.min(axis=0))/np.ptp(a,axis=0)
a[:,1]=1-a[:,1]
a=a*np.array([189.,152.])+[12.,12.]
r=np.array([2.35+1.02*np.sqrt(len(ref[i])) for i in V])
# Separate symbols, keeping the initial graph layout as the reference.
for k in range(400):
    for i,j in combinations(range(len(V)),2):
        delta=a[i]-a[j]
        length=math.hypot(*delta)
        gap=r[i]+r[j]+2.7
        if length<gap:
            step=0.502*(gap-length)/length*delta
            a[i]+=step
            a[j]-=step
    a=np.clip(a,[10,10],[204,167])
xy={i:(float(p[0]),float(p[1])) for i,p in zip(V,a)}
for k,i in enumerate(sorted(nx.isolates(G))):
    xy[i]=(15+26.2*k,195.)
print("Smallest boundary gap:",min(math.dist(a[i],a[j])-r[i]-r[j] for i,j in combinations(range(len(V)),2)))
write('layout.csv', [dict(node=i,x=round(x,4),y=round(y,4)) for i,(x,y) in sorted(xy.items())])
