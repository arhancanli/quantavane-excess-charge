# Independent test: minimise  R_N = sum_{i<j}(|xi|^s+|xj|^s)/|xi-xj| / sum|xi|^{s-1}  over N distinct points in R^3 (L-BFGS, many starts)
import numpy as np, sys, time
from scipy.optimize import minimize
def f(v,s,N):
    x=v.reshape(N,3); r=np.sqrt((x**2).sum(1)); d=x[:,None]-x[None]; q=np.sqrt((d**2).sum(-1)); np.fill_diagonal(q,np.inf)
    a=r**s; W=(a[:,None]+a[None])/q; num=W.sum()/2; den=(r**(s-1)).sum()
    g=s*r[:,None]**(s-2)*x*(1/q).sum(1)[:,None]-((W/q**2)[:,:,None]*d).sum(1); gd=(s-1)*r[:,None]**(s-3)*x
    R=num/den; return R,((g-R*gd)/den).ravel()
def start(rng,N,mode):
    y=rng.normal(size=(N,3)); y/=np.linalg.norm(y,axis=1)[:,None]
    if mode==0: rad=np.exp(rng.normal(size=N)*.3)
    elif mode==1: rad=np.where(rng.random(N)<rng.uniform(.02,.5),rng.uniform(1.2,4),1.0)
    else:                                   # few far charges on one side, bulk displaced to the other
        far=rng.random(N)<rng.uniform(.01,.2); R=rng.uniform(1.3,4); rad=np.where(far,R,1.0); y[far]=np.array([0,0,1])+.3*rng.normal(size=(far.sum(),3)); x=y*rad[:,None]; x[~far,2]-=rng.uniform(0,.5); return x
    return y*rad[:,None]
