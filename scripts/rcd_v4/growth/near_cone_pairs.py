# Spec 46.2: pairs with at most 3 elements between, per element, in a 4D diamond sprinkling (grows like sqrt n: near-light-cone pairs)
import numpy as np
rng=np.random.default_rng(5)
def diamond(n,d=4):
    x=rng.uniform(-1,1,(6*n,d)); x=x[np.abs(x[:,0])+np.linalg.norm(x[:,1:],axis=1)<1][:n]; return x[np.argsort(x[:,0])]
for n in (500,1000,2000,4000):
    p=diamond(n); t,x=p[:,0],p[:,1:]
    dt=t[None,:]-t[:,None]; s2=dt**2-((x[None]-x[:,None])**2).sum(2); R=((dt>0)&(s2>0)).astype(np.float32)
    K=(R@R); k=K[R>0]
    # where are the k<=3 pairs? classify by the pair's "corner distance": 1-(|t|+r) of both ends
    I,J=np.nonzero(R>0); sel=k<=3
    depth=1-(np.abs(t)+np.linalg.norm(x,axis=1))
    dmin=np.minimum(depth[I[sel]],depth[J[sel]])
    tau=np.sqrt(np.maximum(s2[R>0][sel],0))
    print(n,'pairs k<=3:',sel.sum(),'per point',round(sel.sum()/n,1),' links',(k==0).sum(),
          ' frac with an end within 0.05 of boundary',round(np.mean(dmin<0.05),2), ' spatial dist median',
          round(float(np.median(np.linalg.norm(x[I[sel]]-x[J[sel]],axis=1))),3))
