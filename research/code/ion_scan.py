import numpy as np, sys, time, pickle
from ion_lp import solve, b_paper
from numpy.polynomial.legendre import legvander
def slack(c,k,sg,s,beta,nu=900,nt=361,U=9.0):
    """min over a fine grid of (G-H)/cosh((s-1)u/2) -> beta_safe = beta + min(0,slack)"""
    L=c.shape[0]-1; x=np.linspace(0,1,nu)**1.7*U; ct=np.cos(np.linspace(0,np.pi,nt)); PL=legvander(ct,L)
    R=np.cos(np.outer(x,k))*np.exp(-x**2/(2*sg**2))[:,None]; H=(R@c.T)@PL.T
    d=2*(np.cosh(x)[:,None]-ct[None]); G=np.cosh(s*x/2)[:,None]/np.sqrt(np.maximum(d,1e-300))
    D=G/np.cosh((s-1)*x/2)[:,None]-beta-H/np.cosh((s-1)*x/2)[:,None]; i=np.unravel_index(np.argmin(D),D.shape)
    return D.min(),x[i[0]],np.degrees(np.arccos(ct[i[1]]))
L=int(sys.argv[1]); s=float(sys.argv[2]); sg=float(sys.argv[3]); kmax=float(sys.argv[4]); nk=int(sys.argv[5]); nu=int(sys.argv[6]); nt=int(sys.argv[7])
t=time.time(); be,r,k=solve(s,L=L,sg=sg,kmax=kmax,nk=nk,nu=nu,nt=nt); c=np.maximum(r.x[:-1],0).reshape(L+1,-1); m=slack(c,k,sg,s,be); bs=be+min(0,m[0])
print(f"s={s} L={L} sg={sg} grid-beta={be:.6f} fine-slack={m[0]:.1e}@u={m[1]:.2f},th={m[2]:.0f} beta_safe={bs:.6f} CONST={1/bs:.5f} (paper {b_paper(s):.5f}) H0={c.sum():.2f} nnz={(c>1e-9).sum()} t={time.time()-t:.0f}",flush=True)
pickle.dump(dict(s=s,L=L,sg=sg,k=k,c=c,beta=be,beta_safe=bs),open(f"../results/ion_s{s}_L{L}_sg{sg}.pkl","wb"))
