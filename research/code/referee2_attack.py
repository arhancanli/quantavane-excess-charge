# referee: attack on the Lemma with direct 3D radial Gaussian integrals (no log substitution, no a_l used).
import numpy as np
from scipy.special import gammaln, lpmv
from scipy.linalg import eigh
rng=np.random.default_rng(1)
St={3.0:0.1948808,4.0:0.4464006,4.9:2.3555885,2.5:0.2767659}; Sc={3.0:0.1991254,4.0:0.4731805,4.9:2.5436019,2.5:0.2821567}
def I(q,c): return 0.5*np.exp(gammaln((q+1)/2)-(q+1)/2*np.log(c))        # int_0^inf r^q e^{-c r^2} dr
def mats(s,l,al):
    A,B=al[:,None],al[None,:]; c=A+B; p=s-1; q=2*l+2
    nrm=1/np.sqrt(I(q,2*al)); N=nrm[:,None]*nrm[None,:]
    half=lambda b:(2*b*(2*l+3)*I(q+s,c)-4*b*b*I(q+s+2,c))
    return N*(half(A)+half(B))/4, N*I(q+p,c), N*I(q,c)                        # A_s, |x|^p, overlap
def bound(S,p,M): return -(p/(p-1))*((p-1)*S)**(1/p)*M**((p-1)/p)
for s in (2.5,3.0,4.0,4.9):
    p=s-1; tot=0; TA=TM=0; parts=[]; al=np.geomspace(1e-3,3e9 if s<3 else 1e6,70)
    for l in range(4):
        A,X,O=mats(s,l,al); w,V=np.linalg.eigh(O); k=w>1e-11; Q=V[:,k]/np.sqrt(w[k]); H=Q.T@(A+X)@Q; e,U=np.linalg.eigh((H+H.T)/2); neg=e<-1e-9
        C=Q@U[:,neg]; m=2*(2*l+1); tot+=-m*e[neg].sum(); TA+=m*np.trace(C.T@A@C); TM+=m*np.trace(C.T@X@C); parts.append((l,int(neg.sum()),np.round(e[:2],6).tolist()))
    print(f's={s} variational S={tot:.6f} (true {St[s]}) sharpness at the eigenprojection: TrA={TA:.6f} bound(true S)={bound(St[s],p,TM):.6f} bound(claimed S)={bound(Sc[s],p,TM):.6f}  M={TM:.5f} (p-1)S={(p-1)*tot:.5f}',parts)
    worst=0; 
    for tr in range(6000):   # random gamma: random subspaces per l, orthonormalised random Gaussian packets on random scales
        ta=tm=0
        for l in range(3):
            n=rng.integers(0,7) if l==0 else rng.integers(0,4)
            if n==0: continue
            a=np.exp(rng.uniform(-6,12)+rng.uniform(1.0,3.5)*np.arange(n)+rng.normal(0,.2,n)); 
            nn=2*n; a=np.concatenate([a,a*rng.uniform(1.3,4,n)]); A,X,O=mats(s,l,a); T=np.vstack([np.eye(n),np.diag(rng.uniform(-1.2,.3,n))]); T+=rng.normal(0,.05,T.shape)*rng.integers(0,2)
            o=T.T@O@T; w,V=np.linalg.eigh(o)
            if w[0]<1e-9*w[-1]: continue
            Q=T@V/np.sqrt(w); oc=2*(2*l+1)*rng.choice([1,1,rng.uniform()]); ta+=oc*np.trace(Q.T@A@Q); tm+=oc*np.trace(Q.T@X@Q)
        if tm>0: worst=max(worst,ta/bound(St[s],p,tm))
    # near-optimal family: eigenprojections of A+mu|x|^p restricted, union on two scales orthonormalised in the big basis, level cut-offs
    w2=0
    A,X,O=mats(s,0,al); A1,X1,O1=mats(s,1,al)
    def red(A,X,O): w,V=np.linalg.eigh(O); k=w>1e-11; Q=V[:,k]/np.sqrt(w[k]); return Q.T@A@Q,Q.T@X@Q
    a0,x0=red(A,X,O); a1,x1=red(A1,X1,O1)
    for tr in range(400):
        ta=tm=0
        for (a,x,m) in ((a0,x0,2),(a1,x1,6)):
            W=rng.normal(0,rng.choice([0,.02,.1]),a.shape); H=a+x*np.exp(rng.normal(0,.3))+(W+W.T)/2*0.05; e,U=np.linalg.eigh(H); n=rng.integers(0,1+max(1,(e<0).sum()+1)); C=U[:,:n]; ta+=m*np.trace(C.T@a@C); tm+=m*np.trace(C.T@x@C)
        if tm>0: w2=max(w2,ta/bound(St[s],p,tm))
    # hydrogenic closed shells through n (scale free): use r^l e^{-r/n} Laguerre by quadrature
    from numpy.polynomial.laguerre import laggauss
    from scipy.special import genlaguerre
    r,wq=laggauss(80); hy=[]
    for nmax in range(1,9):
        ta=tm=0
        for n in range(1,nmax+1):
            for l in range(n):
                rr=r*n/2; f=(rr/n)**l*np.exp(-rr/n)*genlaguerre(n-l-1,2*l+1)(2*rr/n); wt=wq*np.exp(r)*n/2; nn=(wt*rr**2*f*f).sum()
                lap=(1/n**2-2/rr)*f                                          # Delta f for hydrogen Z=1: Delta f=(1/n^2-2/r) f
                m=2*(2*l+1); ta+=m*(wt*rr**(2+s)*f*(-lap)).sum()/2/nn; tm+=m*(wt*rr**(2+p)*f*f).sum()/nn
        hy.append(round(ta/bound(St[s],p,tm),3))
    print('   max ratio TrA/bound(true S), must be <=1: random packets %.4f, perturbed eigenprojections %.6f; hydrogenic shells n<=1..8'%(worst,w2),hy,flush=True)
