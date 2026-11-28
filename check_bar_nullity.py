"""usage: python check_bar_nullity.py L M
Numerical cross-check (not a proof). Nullity of the bar framework formed by intact-contact-line edges of the backbone K
(periodic, strain already eliminated analytically). Paper's Sections 4.2-4.3 claim nullity = 5
(translations only). Uses LOBPCG; convergence warnings are harmless if a clear gap appears."""
import sys, itertools, time
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import lobpcg
L=int(sys.argv[1]); M=int(sys.argv[2])
g=np.array(list(itertools.product(range(M),repeat=5)),dtype=np.int64)
g=g[g.sum(1)%2==0]
def inK(x):
    x=np.mod(x,M)
    return ~(np.all(x[:,:4]%L<=1,axis=1)&(x[:,4]%L==0))
K=g[inK(g)]; N=len(K)
idx=-np.ones(M**5,dtype=np.int64); w=M**np.arange(4,-1,-1)
idx[K@w]=np.arange(N)
roots=[]
for a,b in itertools.combinations(range(5),2):
    for s in (1,-1):
        v=np.zeros(5,dtype=np.int64); v[a]=1; v[b]=s; roots.append(v)
R=[];C=[];V=[];r0=0; nedge=0; nall=0
for v in roots:
    intact=np.ones(N,bool)
    for n in range(L):               # whole line x+nv in K (period L in n)
        intact&=inK(K+n*v)
    nall+=int(inK(K+v).sum())
    i=np.nonzero(intact)[0]; j=idx[np.mod(K[i]+v,M)@w]
    assert (j>=0).all()
    r=r0+np.arange(len(i)); r0+=len(i); nedge+=len(i)
    for a in range(5):
        if v[a]:
            R+= [r,r]; C+=[5*j+a,5*i+a]; V+=[np.full(len(i),float(v[a])),np.full(len(i),-float(v[a]))]
B=sp.csr_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),shape=(r0,5*N))
print(f"L={L} M={M} N={N} contacts={nall} intact-line edges={nedge}")
H=(B.T@B).tocsr()
rng=np.random.default_rng(0); X=rng.standard_normal((5*N,12))
t=time.time()
vals,vecs=lobpcg(H,X,largest=False,tol=1e-9,maxiter=4000)
vals=np.sort(vals)
print("12 smallest eigenvalues of B^T B:",np.array2string(vals,precision=3),f"({time.time()-t:.0f}s)")
print("nullity (eig<1e-6):",int((vals<1e-6).sum()))
