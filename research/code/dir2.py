import numpy as np,sys,time
from scipy.optimize import minimize
from ion_direct_f import f,start
s,N,seed=float(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); rng=np.random.default_rng(seed); t=time.time(); best=9e9; n=0
while time.time()-t<(float(sys.argv[4]) if len(sys.argv)>4 else 50):
    r=minimize(f,start(rng,N,n%3).ravel(),args=(s,N),jac=True,method='L-BFGS-B',options=dict(maxiter=900,maxfun=1000)); n+=1
    if r.fun<best: best=r.fun; x=r.x.reshape(N,3)
np.save(f"../results/dir_s{s}_N{N}.npy",x)
q=np.sort(np.linalg.norm(x,axis=1)); print(f"s={s} N={N} true-min(found)={best:.4f} starts={n} radii quantiles {np.round(q[[0,N//10,N//2,9*N//10,-1]]/q[N//2],3)}",flush=True)
