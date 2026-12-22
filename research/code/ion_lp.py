# Excess charge: largest beta with
#   G(u,th) = cosh(s u/2)/sqrt(2(cosh u - cos th)) - beta*cosh((s-1)u/2)  >=  H(u,th),
#   H = sum_{l,m} c_{lm} P_l(cos th) cos(k_m u) exp(-u^2/(2 sg^2)),  c>=0  (positive definite on R x S^2).
# Then sum_{i!=j} (|xi|^s+|xj|^s)/(2|xi-xj|) >= beta (N-1) sum |xi|^{s-1} - H(0) sum|xi|^{s-1}  =>  N_c <= Z/beta + lower order.
import numpy as np, sys, time
from numpy.polynomial.legendre import legvander
import highspy
from scipy.optimize import linprog
def b_paper(s):
    t=np.linspace(0,1,200001); return ((1+t**(s-1))/(1+t**s)).max()
def solve(s,L=10,sg=1.6,kmax=14,nk=36,nu=70,nt=44,U=None,H0=None):
    U=U or 7.0/ (0.35*s) if False else (U or 5.5)
    k=np.linspace(0,kmax,nk); x=np.linspace(0,1,nu)**1.5*U; th=np.linspace(0,np.pi,nt); ct=np.cos(th)
    uu,cc=[z.ravel() for z in np.meshgrid(x,ct,indexing='ij')]
    d=2*(np.cosh(uu)-cc); ok=d>1e-10; uu,cc,d=uu[ok],cc[ok],d[ok]
    sc=1/np.cosh((s-1)*uu/2)                              # row scaling
    G1=np.cosh(s*uu/2)/np.sqrt(d)*sc; G2=np.ones_like(uu)
    R=np.cos(np.outer(uu,k))*np.exp(-uu**2/(2*sg**2))[:,None]; PL=legvander(cc,L)
    A=(PL[:,:,None]*R[:,None,:]).reshape(len(uu),-1)*sc[:,None]
    A=np.hstack([A,G2[:,None]]); n=A.shape[1]; cst=np.zeros(n); cst[-1]=-1
    b=G1.copy(); keep=b<60; A,b=A[keep],b[keep]
    if H0 is not None: A=np.vstack([A,np.r_[np.ones(n-1),0][None]]); b=np.r_[b,H0]
    r=linprog(cst,A_ub=A,b_ub=b,bounds=[(0,None)]*(n-1)+[(None,None)],method='highs-ipm')
    return -r.fun if r.status==0 else np.nan, r, k
if __name__=="__main__":
    L=int(sys.argv[1]); 
    for s in map(float,sys.argv[2].split(',')):
        t=time.time(); be,r,k=solve(s,L=L); c=r.x[:-1].reshape(L+1,-1) if r.x is not None else None
        print(f"s={s} L={L} beta={be:.5f} const=1/beta={1/be:.5f}  paper b(s)={b_paper(s):.5f}  H(0)={c.sum():.2f} mass by l={np.round(c.sum(1),2)[:8]} t={time.time()-t:.0f}",flush=True)
