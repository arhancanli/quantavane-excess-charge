# Cutting-plane LO SDP with closed-form charges on many scales. kinds: 'g' Gaussians (width param al_i), 's' shells (radius R_i); extra delta for P.
import numpy as np, sys, time, clarabel, pickle
from scipy import sparse as sp
from scipy.special import erf
from lo_cut import tri,svec,smat,nodes,objw,hat
def Fmat(kind,pr,a,b):                      # (p,n,n): F_ij(a,b), charge i at scale a, j at scale b ; pr=radius-like length (0 = point)
    A=pr[None,:,None]/a[:,None,None]; Bm=pr[None,None,:]/b[:,None,None]
    if kind=='g': return erf(1/np.sqrt(A*A+Bm*Bm+1e-300))
    s=np.maximum(A+Bm-1,0); d=np.maximum(np.abs(A-Bm)-1,0); mx=np.maximum(np.maximum(A,Bm),1); mn=np.minimum(A,Bm)
    ok=mn>1e-9; q=np.where(ok,(s*s-d*d)/(4*np.where(ok,A*Bm,1)),0.0); return np.where(ok,1-q,1/mx)
def selfF(kind,pr):
    A=pr[:,None];B=pr[None,:]
    return 2/np.sqrt(np.pi)/np.sqrt(A*A+B*B) if kind=='g' else 1/np.maximum(A,B)
class MB:
    def __init__(s,kind,pr,delta=True,cut=1e-9):
        s.kind=kind; s.pr=np.asarray(pr,float); S=selfF(kind,s.pr); s.S=S
        ev,U=np.linalg.eigh(S); k=ev>cut*ev[-1]; s.Z=U[:,k]/np.sqrt(ev[k])      # K1 basis, self-energy orthonormal
        pp=np.r_[s.pr,0.0] if delta else s.pr; s.pp=pp; n=len(pp)
        # neutral combos : e_i - e_ref, orthonormalised with a softened metric
        soft=np.maximum(pp,0.25*s.pr.min()); Sp=selfF(kind,soft)+1e-12*np.eye(n)
        N=np.linalg.svd(np.ones((1,n)))[2][1:].T; G=N.T@Sp@N; ev,U=np.linalg.eigh(G); k=ev>cut*ev[-1]; s.Zp=N@(U[:,k]/np.sqrt(ev[k]))
        s.D=s.Z.shape[1]; s.Dp=s.Zp.shape[1]; s.q=s.Z.T@np.ones(len(s.pr))
    def rows(s,a,b):
        T=Fmat(s.kind,s.pp,a,b); T=.5*(T+T.transpose(0,2,1)); n=len(s.pr)
        return svec(np.einsum('im,pij,jn->pmn',s.Z,T[:,:n,:n],s.Z,optimize=True)),svec(np.einsum('im,pij,jn->pmn',s.Zp,T,s.Zp,optimize=True))
    def vals(s,M,P,a,b):
        n=len(s.pr); R=np.zeros((len(s.pp),)*2); R[:n,:n]=s.Z@M@s.Z.T; Q=s.Zp@P@s.Zp.T; k=np.empty(len(a)); p=np.empty(len(a))
        for i in range(0,len(a),4000):
            sl=slice(i,i+4000); T=Fmat(s.kind,s.pp,a[sl],b[sl]); k[sl]=np.einsum('pij,ij->p',T,R); p[sl]=np.einsum('pij,ij->p',T,Q)
        return k,p
def run(B,nF=60,lo=0.12,hi=6.0,rounds=25,n0=24,nfine=240,verbose=True,tlim=50,eps=1e-7,reg=1e-8,flo=0.04,fhi=2.5):
    t0=time.time(); a=nodes(nF,lo,hi); W=objw(a); D,D2=B.D,B.Dp; nv=D*(D+1)//2; npv=D2*(D2+1)//2; N=nv+npv+nF
    c=np.concatenate([.5*svec(np.eye(D)[None])[0],reg*svec(np.eye(D2)[None])[0],W])
    g=nodes(n0,lo,hi); I,J=np.triu_indices(n0); xa,xb=g[I],g[J]
    fg=nodes(nfine,flo,hi*fhi); fI,fJ=np.triu_indices(nfine); fa,fb=fg[fI],fg[fJ]
    def rows(xa,xb):
        V,VP=B.rows(xa,xb); m=len(xa); s=np.minimum(1,(xa*xb)**1.5)[:,None]
        return np.hstack([V,np.zeros((m,npv+nF))]),np.ones(m),np.hstack([-V,VP,-hat(a,xa)/xb[:,None]**3-hat(a,xb)/xa[:,None]**3])*s,-s[:,0]
    A1,b1,A2,b2=rows(xa,xb); best=None
    for it in range(rounds):
        A0=np.zeros((1,N)); A0[0,:nv]=svec(np.outer(B.q,B.q)[None])[0]; A3=np.zeros((nF,N)); A3[:,nv+npv:]=-np.eye(nF)
        A=sp.csc_matrix(np.vstack([A0,A1,A2,A3])); r=np.arange(nv+npv); E=sp.csc_matrix((-np.ones(nv+npv),(r,r)),shape=(nv+npv,N))
        bb=np.concatenate([[1.],b1,b2,np.zeros(nF+nv+npv)])
        cones=[clarabel.ZeroConeT(1),clarabel.NonnegativeConeT(len(b1)+len(b2)+nF),clarabel.PSDTriangleConeT(D),clarabel.PSDTriangleConeT(D2)]
        st=clarabel.DefaultSettings(); st.verbose=False; st.max_iter=100
        sol=clarabel.DefaultSolver(sp.csc_matrix((N,N)),c,sp.vstack([A,E],format='csc'),bb,cones,st).solve(); x=np.array(sol.x)
        M=smat(x[:nv],D); P=smat(x[nv:nv+npv],D2); F=x[nv+npv:]; C=.5*np.trace(M)+W@F
        k,p=B.vals(M,P,fa,fb); Fg=hat(a,fg)@F; v1=k-1; s=np.minimum(1,(fa*fb)**1.5); v2=(1-k+p-Fg[fI]/fb**3-Fg[fJ]/fa**3)*s
        best=dict(C=C,M=M,P=P,F=F,a=a,v=(v1.max(),v2.max()),kind=B.kind,pr=B.pr,status=str(sol.status),t=time.time()-t0,it=it,trP=np.trace(P))
        if verbose: print(f"  it{it} C={C:.6f} {sol.status} v1={v1.max():.1e} v2={v2.max():.1e} n={len(b1)},{len(b2)} trP={np.trace(P):.3g} t={time.time()-t0:.0f}",flush=True)
        if max(v1.max(),v2.max())<2e-6 or time.time()-t0>tlim: break
        def pick(v,cap):
            Z=np.full((nfine+2,nfine+2),-9.); Z[fI+1,fJ+1]=v; Z[fJ+1,fI+1]=v; c0=Z[1:-1,1:-1]; lm=np.ones_like(c0,bool)
            for dx in(-1,0,1):
                for dy in(-1,0,1): lm&=c0>=Z[1+dx:nfine+1+dx,1+dy:nfine+1+dy]
            idx=np.where(lm[fI,fJ]&(v>eps))[0]; return idx[np.argsort(-v[idx])[:cap]]
        i1,i2=pick(v1,150),pick(v2,250); k1=(b1-A1@x)<0.03; k2=(b2-A2@x)<0.03; A1,b1,A2,b2=A1[k1],b1[k1],A2[k2],b2[k2]
        if len(i1): r1=rows(fa[i1],fb[i1]); A1=np.vstack([A1,r1[0]]); b1=np.r_[b1,r1[1]]
        if len(i2): r2=rows(fa[i2],fb[i2]); A2=np.vstack([A2,r2[2]]); b2=np.r_[b2,r2[3]]
    return best
if __name__=="__main__":
    kind,lo,hi,n=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]); nF=int(sys.argv[5]); tl=float(sys.argv[6])
    pr=np.geomspace(lo,hi,n) if kind=='g' or len(sys.argv)<8 else np.linspace(lo,hi,n)
    B=MB(kind,pr); r=run(B,nF,tlim=tl,verbose=False)
    print(kind,lo,hi,n,"D",B.D,B.Dp,f"C={r['C']:.6f} v=({r['v'][0]:.1e},{r['v'][1]:.1e}) it={r['it']} trP={r['trP']:.3g} t={r['t']:.0f} {r['status']} self={.5*np.trace(r['M']):.4f}",flush=True)
    pickle.dump(r,open(f"../results/multi_{kind}_{lo}_{hi}_{n}_{nF}{'_lin' if len(sys.argv)>7 else ''}.pkl","wb"))
