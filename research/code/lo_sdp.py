# Lieb-Oxford SDP. Units: density scale s=rho^{1/3}, a = r s(x), b = r s(y).
# K1 PD kernel, K1<=1/r ; P PD neutral kernel ; control f(a)=a^3 F(a)
# C = 1/2 K1(0;s=1) + 4 pi int F(a) a^-2 da
# (i) Sg(a,b) = 1 - rK1 >= 0 ; (ii) a^3 b^3 (1 - rK1 + rP) <= a^3F(a)+b^3F(b)
import numpy as np, sys, time, clarabel
from scipy import sparse as sp
from scipy.special import eval_genlaguerre
def basis(D, al):
    n=np.arange(D)
    from scipy.special import gammaln
    nrm=np.exp(0.5*(gammaln(n+1)-gammaln(n+1.5)))
    def phi(q):
        x=(q/al)**2/2
        return np.stack([nrm[k]*eval_genlaguerre(k,0.5,x)*np.exp(-x/2) for k in n],-1)
    return phi
def pair_mats(phi, a, b, D, al, h=0.05):
    # Q_mn = (2/pi) int_0^inf sin q/q phi_m(q/a) phi_n(q/b) dq, trapezoid, symmetrised ; returns (npairs, D, D)
    out=np.empty((len(a),D,D))
    for i,(x,y) in enumerate(zip(a,b)):
        m=min(x,y); qmax=m*al*(np.sqrt(4*D+2)+7)*1.0
        nq=max(60,int(qmax/ min(0.35,qmax/60))); q=np.linspace(0,qmax,nq+1); w=np.full(nq+1,q[1]); w[0]*=.5
        s=np.sinc(q/np.pi)*w*2/np.pi
        U=phi(q/x); V=phi(q/y); M=(U*s[:,None]).T@V
        out[i]=.5*(M+M.T)
    return out
def selfmat(phi, D, al):
    # K1(0; s=1) = (2/pi) int phi phi dk
    q=np.linspace(0,al*(np.sqrt(4*D+2)+7),2001); w=np.full(2001,q[1]); w[0]*=.5
    U=phi(q); return (U*(w*2/np.pi)[:,None]).T@U
def svec_rows(T):
    D=T.shape[1]; iu=np.triu_indices(D); order=np.lexsort((iu[0],iu[1])); r,c=iu[0][order],iu[1][order]
    f=np.where(r==c,1.0,np.sqrt(2)); return T[:,r,c]*f
def smat(v,D):
    iu=np.triu_indices(D); order=np.lexsort((iu[0],iu[1])); r,c=iu[0][order],iu[1][order]
    M=np.zeros((D,D)); x=v/np.where(r==c,1.0,np.sqrt(2)); M[r,c]=x; M[c,r]=x; return M
def grid(n, lo=0.12, hi=6.0):
    # dense in the bulk 0.4..2
    t=np.linspace(0,1,4001); a=lo*(hi/lo)**t
    dens=0.35+np.exp(-((a-1.1)/0.55)**2); c=np.cumsum(dens); c=(c-c[0])/(c[-1]-c[0])
    return np.interp(np.linspace(0,1,n),c,a)
def weights(a):
    # int F(a) a^-2 da, F piecewise linear, tail constant beyond a[-1]
    w=np.zeros(len(a))
    for i in range(len(a)-1):
        x,y=a[i],a[i+1]; L=np.log(y/x); d=y-x
        i0=1/x-1/y
        w[i]+=(y*i0-L)/d; w[i+1]+=(L-x*i0)/d
    w[-1]+=1/a[-1]
    return 4*np.pi*w
def solve(D, al, n, useP=True, verbose=False, hi=6.0):
    phi=basis(D,al); a=grid(n,hi=hi); I,J=np.triu_indices(n)
    T=pair_mats(phi,a[I],a[J],D,al); V=svec_rows(T); nv=V.shape[1]
    p0=phi(np.zeros(1))[0]
    # P basis: complement of p0
    Qb=np.linalg.svd(p0[None])[2][1:].T
    TP=np.einsum('mi,kmn,nj->kij',Qb,T,Qb); VP=svec_rows(TP); npv=VP.shape[1] if useP else 0
    W=weights(a); S=svec_rows(selfmat(phi,D,al)[None])[0]
    N=nv+npv+n; c=np.concatenate([.5*S,np.zeros(npv),W])
    m=len(I)
    rowsA=[];b=[]
    # equality : p0^T M p0 =1
    A0=np.zeros((1,N)); A0[0,:nv]=svec_rows(np.outer(p0,p0)[None])[0]
    # (i) V.M <= 1
    A1=np.zeros((m,N)); A1[:,:nv]=V
    # (ii) scaled : divide by a^3 b^3 -> 1 - V.M + VP.P - F(a)/b^3 - F(b)/a^3 <= 0 ; scale by min(1,..)
    sc=np.minimum(1.0,np.maximum(a[I],a[J])**3*np.minimum(a[I],a[J])**3)**.5
    A2=np.zeros((m,N)); A2[:,:nv]=-V
    if useP: A2[:,nv:nv+npv]=VP
    r=np.arange(m); np.add.at(A2,(r,nv+npv+I),-1/a[J]**3); np.add.at(A2,(r,nv+npv+J),-1/a[I]**3)
    A2*=sc[:,None]; b2=-1.0*sc
    A3=np.zeros((n,N)); A3[:,nv+npv:]=-np.eye(n)
    # PSD
    A4=np.zeros((nv,N)); A4[:,:nv]=-np.eye(nv)
    blocks=[A0,A1,A2,A3,A4]; bb=[np.ones(1),np.ones(m),b2,np.zeros(n),np.zeros(nv)]
    cones=[clarabel.ZeroConeT(1),clarabel.NonnegativeConeT(2*m+n),clarabel.PSDTriangleConeT(D)]
    if useP:
        A5=np.zeros((npv,N)); A5[:,nv:nv+npv]=-np.eye(npv); blocks.append(A5); bb.append(np.zeros(npv)); cones.append(clarabel.PSDTriangleConeT(D-1))
    st=clarabel.DefaultSettings(); st.verbose=verbose; st.max_iter=120
    st.tol_gap_abs=st.tol_gap_rel=st.tol_feas=1e-8
    sol=clarabel.DefaultSolver(sp.csc_matrix((N,N)),c,sp.csc_matrix(np.vstack(blocks)),np.concatenate(bb),cones,st).solve()
    x=np.array(sol.x); M=smat(x[:nv],D); P=Qb@smat(x[nv:nv+npv],D-1)@Qb.T if useP else np.zeros((D,D))
    return dict(C=float(c@x),status=str(sol.status),a=a,F=x[nv+npv:],M=M,P=P,al=al,D=D,self=.5*float(S@x[:nv]))
if __name__=="__main__":
    D=int(sys.argv[1]); n=int(sys.argv[2])
    for al in map(float,sys.argv[3].split(',')):
        for useP in ([False,True] if len(sys.argv)<5 else [True]):
            t=time.time(); r=solve(D,al,n,useP)
            ev=np.linalg.eigvalsh(r['M'])[::-1]; ep=np.linalg.eigvalsh(r['P'])[::-1]
            print(f"D={D} n={n} al={al} P={useP} C={r['C']:.6f} self={r['self']:.4f} {r['status']} t={time.time()-t:.1f} F(inf)={r['F'][-1]:.4f} eigM={np.round(ev[:4],3)} eigP={np.round(ep[:4],3)}",flush=True)
