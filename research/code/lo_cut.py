# Cutting-plane Lieb-Oxford SDP (see lo_sdp.py for the units). F piecewise linear on nodes, F ~ (a/lo)^3 below lo, const above hi.
import numpy as np, sys, time, clarabel, pickle
from scipy import sparse as sp
from scipy.special import gammaln
class Basis:
    def __init__(s,D,al,nq=None):
        s.D,s.al=D,al; n=np.arange(D); s.nrm=np.exp(0.5*(gammaln(n+1)-gammaln(n+1.5)))
        s.ymax=al*(np.sqrt(4*D+2)+6.0); nq=nq or int(max(260,s.ymax/0.22)); s.y=np.linspace(0,s.ymax,nq+1)
        s.w=np.full(nq+1,s.y[1]); s.w[0]*=.5; s.w*=2/np.pi; s.U=s.phi(s.y); s.p0=s.phi(np.zeros(1))[0]
    def phi(s,q):
        x=(q/s.al)**2/2; e=np.exp(-x/2); out=np.empty(q.shape+(s.D,))
        p0=e; out[...,0]=p0*s.nrm[0]
        if s.D>1:
            p1=(1.5-x)*e; out[...,1]=p1*s.nrm[1]
            for k in range(1,s.D-1):
                p0,p1=p1,((2*k+1.5-x)*p1-(k+.5)*p0)/(k+1); out[...,k+1]=p1*s.nrm[k+1]
        return out
    def mats(s,a,b):                       # rK matrices, symmetrised
        m=np.minimum(a,b); rho=m/np.maximum(a,b); out=np.empty((len(a),s.D,s.D))
        for i in range(0,len(a),400):
            sl=slice(i,i+400); V=s.phi(s.y[None]*rho[sl,None]); S=np.sinc(m[sl,None]*s.y/np.pi)*s.w*m[sl,None]
            T=np.einsum('qi,pqj->pij',s.U,V*S[:,:,None],optimize=True); out[sl]=.5*(T+T.transpose(0,2,1))
        return out
    def vals(s,Ms,a,b):                    # list of sum M_ij F_ij(a,b)
        m=np.minimum(a,b); rho=m/np.maximum(a,b); G=[s.U@M for M in Ms]; out=[np.empty(len(a)) for _ in Ms]
        for i in range(0,len(a),1000):
            sl=slice(i,i+1000); V=s.phi(s.y[None]*rho[sl,None]); S=np.sinc(m[sl,None]*s.y/np.pi)*s.w*m[sl,None]
            for g,o in zip(G,out): o[sl]=np.einsum('pq,pq->p',np.einsum('pqd,qd->pq',V,g),S)
        return out
    def selfm(s): return (s.U*s.w[:,None]).T@s.U
def tri(D):
    iu=np.triu_indices(D); o=np.lexsort((iu[0],iu[1])); r,c=iu[0][o],iu[1][o]; return r,c,np.where(r==c,1.,np.sqrt(2))
def svec(T):
    r,c,f=tri(T.shape[1]); return T[:,r,c]*f
def smat(v,D):
    r,c,f=tri(D); M=np.zeros((D,D)); M[r,c]=v/f; M[c,r]=v/f; return M
def nodes(n,lo,hi):
    t=np.linspace(0,1,4001); a=lo*(hi/lo)**t; d=0.35+np.exp(-((a-1.1)/0.55)**2); c=np.cumsum(d); c=(c-c[0])/(c[-1]-c[0])
    return np.interp(np.linspace(0,1,n),c,a)
def objw(a):
    x,y=a[:-1],a[1:]; Lg=np.log(y/x); d=y-x; i0=1/x-1/y; w=np.zeros(len(a)); w[:-1]+=(y*i0-Lg)/d; w[1:]+=(Lg-x*i0)/d
    w[-1]+=1/a[-1]; w[0]+=1/(2*a[0]); return 4*np.pi*w
def hat(a,x):                              # rows of F-evaluation
    H=np.zeros((len(x),len(a))); i=np.clip(np.searchsorted(a,x,side='right')-1,0,len(a)-2); t=np.clip((x-a[i])/(a[i+1]-a[i]),0,1)
    r=np.arange(len(x)); H[r,i]+=1-t; H[r,i+1]+=t; k=x<a[0]; H[k]=0; H[k,0]=(x[k]/a[0])**3; return H
def run(D,al,nF=60,lo=0.15,hi=5.0,rounds=12,n0=26,nfine=220,Pmax=1e5,verbose=True,tlim=55,eps=1e-7):
    t0=time.time(); B=Basis(D,al); a=nodes(nF,lo,hi); W=objw(a); Sv=svec(B.selfm()[None])[0]
    Qb=np.linalg.svd(B.p0[None])[2][1:].T; D2=D-1; nv=D*(D+1)//2; npv=D2*(D2+1)//2; N=nv+npv+nF
    c=np.concatenate([.5*Sv,1e-9*svec(np.eye(D2)[None])[0],W])
    g=nodes(n0,lo,hi); I,J=np.triu_indices(n0); XA,XB=g[I],g[J]
    fg=nodes(nfine,0.06,hi*1.6); fI,fJ=np.triu_indices(nfine); fa,fb=fg[fI],fg[fJ]
    def rows(xa,xb):
        T=B.mats(xa,xb); V=svec(T); VP=svec(np.einsum('mi,kmn,nj->kij',Qb,T,Qb,optimize=True)); m=len(xa)
        A1=np.hstack([V,np.zeros((m,npv+nF))]); s=np.minimum(1,(xa*xb)**1.5)[:,None]
        A2=np.hstack([-V,VP,-hat(a,xa)/xb[:,None]**3-hat(a,xb)/xa[:,None]**3])*s
        return A1,np.ones(m),A2,-s[:,0]
    A1,b1,A2,b2=rows(XA,XB); best=None
    for it in range(rounds):
        A0=np.zeros((1,N)); A0[0,:nv]=svec(np.outer(B.p0,B.p0)[None])[0]
        A3=np.zeros((nF,N)); A3[:,nv+npv:]=-np.eye(nF)
        At=np.zeros((1,N)); At[0,nv:nv+npv]=svec(np.eye(D2)[None])[0]/Pmax
        A=sp.csc_matrix(np.vstack([A0,A1,A2,A3,At])); E=sp.csc_matrix((-np.ones(nv+npv),(np.arange(nv+npv),np.arange(nv+npv))),shape=(nv+npv,N))
        bb=np.concatenate([[1.],b1,b2,np.zeros(nF),[1.],np.zeros(nv+npv)])
        cones=[clarabel.ZeroConeT(1),clarabel.NonnegativeConeT(len(b1)+len(b2)+nF+1),clarabel.PSDTriangleConeT(D),clarabel.PSDTriangleConeT(D2)]
        st=clarabel.DefaultSettings(); st.verbose=False; st.max_iter=100
        sol=clarabel.DefaultSolver(sp.csc_matrix((N,N)),c,sp.vstack([A,E],format='csc'),bb,cones,st).solve(); x=np.array(sol.x)
        M=smat(x[:nv],D); P=Qb@smat(x[nv:nv+npv],D2)@Qb.T; F=x[nv+npv:]; C=float(c@x)
        k,p=B.vals([M,P],fa,fb); H=lambda z: hat(a,z)@F
        Fg=H(fg); v1=k-1; s=np.minimum(1,(fa*fb)**1.5); v2=(1-k+p-Fg[fI]/fb**3-Fg[fJ]/fa**3)*s
        if verbose: print(f"  it{it} C={C:.6f} {sol.status} viol(i)={v1.max():.2e} viol(ii)={v2.max():.2e} ncons={len(b1)},{len(b2)} trP={np.trace(P):.3g} t={time.time()-t0:.0f}",flush=True)
        best=dict(C=C,M=M,P=P,F=F,a=a,D=D,al=al,v=(v1.max(),v2.max()))
        if max(v1.max(),v2.max())<eps*10 or time.time()-t0>tlim: break
        def pick(v,cap):                   # local maxima on the triangular grid
            Z=np.full((nfine+2,nfine+2),-9.); Z[fI+1,fJ+1]=v; Z[fJ+1,fI+1]=v; c0=Z[1:-1,1:-1]; lm=np.ones_like(c0,bool)
            for dx in(-1,0,1):
                for dy in(-1,0,1): lm&=c0>=Z[1+dx:nfine+1+dx,1+dy:nfine+1+dy]
            idx=np.where(lm[fI,fJ]&(v>eps))[0]; return idx[np.argsort(-v[idx])[:cap]]
        i1,i2=pick(v1,150),pick(v2,220); sl1=b1-A1@x; sl2=b2-A2@x; k1=sl1<0.05; k2=sl2<0.05; A1,b1,A2,b2=A1[k1],b1[k1],A2[k2],b2[k2]
        if len(i1): r=rows(fa[i1],fb[i1]); A1=np.vstack([A1,r[0]]); b1=np.r_[b1,r[1]]
        if len(i2): r=rows(fa[i2],fb[i2]); A2=np.vstack([A2,r[2]]); b2=np.r_[b2,r[3]]
    return best
if __name__=="__main__":
    D=int(sys.argv[1]); al=float(sys.argv[2]); nF=int(sys.argv[3]); tl=float(sys.argv[4]) if len(sys.argv)>4 else 55
    print("D",D,"al",al,"nF",nF); r=run(D,al,nF,tlim=tl); pickle.dump(r,open(f"../results/cut_D{D}_al{al}_nF{nF}.pkl","wb"))
