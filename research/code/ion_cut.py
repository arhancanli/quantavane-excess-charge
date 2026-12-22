# Cutting-plane version: rows added at violated (u,theta); final beta_safe from a fine grid. Warm-started dual simplex (highspy).
import numpy as np, sys, time, pickle, highspy
from numpy.polynomial.legendre import legvander
class Ion:
    def __init__(s,sv,L,sg,ks,h0w=1e-6,threads=1):
        s.s,s.L,s.sg,s.k=sv,L,sg,np.asarray(ks,float); s.n=(L+1)*len(s.k)+1
        h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('threads',threads); s.h=h
        inf=highspy.kHighsInf
        c=np.full(s.n,h0w); c[-1]=-1.0; lo=np.zeros(s.n); hi=np.full(s.n,inf); hi[-1]=1.0
        h.addVars(s.n,lo,hi); h.changeColsCost(s.n,np.arange(s.n,dtype=np.int32),c)
    def rows(s,u,ct):
        R=np.cos(np.outer(u,s.k))*np.exp(-u**2/(2*s.sg**2))[:,None]*(1/np.cosh((s.s-1)*u/2))[:,None]
        A=(legvander(ct,s.L)[:,:,None]*R[:,None,:]).reshape(len(u),-1); return np.hstack([A,np.ones((len(u),1))])
    def G(s,u,ct): return np.cosh(s.s*u/2)/np.cosh((s.s-1)*u/2)/np.sqrt(np.maximum(2*(np.cosh(u)-ct),1e-300))
    def add(s,u,ct):
        A=s.rows(u,ct); b=s.G(u,ct); m,n=A.shape; A[np.abs(A)<1e-13]=0
        s.h.addRows(m,np.full(m,-highspy.kHighsInf),b,m*n,np.arange(0,m*n,n,dtype=np.int32),np.tile(np.arange(n,dtype=np.int32),m),A.ravel())
    def solve(s):
        s.h.run(); x=np.array(s.h.getSolution().col_value); return x
def run(sv,L,sg,ks,tlim=50,nu=420,nt=181,U=8.0,verbose=False,h0w=1e-6,tol=2e-6):
    t0=time.time(); P=Ion(sv,L,sg,ks,h0w); x=np.linspace(0,1,26)**1.4*5.5; ct=np.cos(np.linspace(0,np.pi,26)); u,c=[z.ravel() for z in np.meshgrid(x,ct,indexing='ij')]
    ok=2*(np.cosh(u)-c)>4e-3; P.add(u[ok],c[ok])
    fx=np.linspace(0,1,nu)**1.6*U; fc=np.cos(np.linspace(0,np.pi,nt)); PL=legvander(fc,L); R=np.cos(np.outer(fx,P.k))*np.exp(-fx**2/(2*sg**2))[:,None]/np.cosh((sv-1)*fx/2)[:,None]
    UU,CC=np.meshgrid(fx,fc,indexing='ij'); GG=P.G(UU,CC); best=None
    for it in range(60):
        y=P.solve(); be=y[-1]; C=np.maximum(y[:-1],0).reshape(L+1,-1); D=GG-be-(R@C.T)@PL.T; mn=D.min(); bs=be+min(mn,0)
        if best is None or bs>best['beta_safe']: best=dict(s=sv,L=L,sg=sg,k=P.k,c=C,beta=be,beta_safe=bs,H0=C.sum())
        if verbose: print(f"   it{it} beta={be:.6f} slack={mn:.1e} safe={bs:.6f} rows={P.h.getNumRow()} t={time.time()-t0:.0f}",flush=True)
        if mn>-tol or time.time()-t0>tlim: break
        Z=np.pad(D,1,constant_values=9.); Z[0]=Z[2]; Z[:,0]=Z[:,2]; Z[:,-1]=Z[:,-3]; lm=np.ones_like(D,bool)
        for a in(-1,0,1):
            for b in(-1,0,1): lm&=D<=Z[1+a:nu+1+a,1+b:nt+1+b]
        i=np.where(lm&(D<-tol/2)); o=np.argsort(D[i])[:60]; P.add(fx[i[0][o]],fc[i[1][o]])
    best['it']=it; best['t']=time.time()-t0; best['cap']=be; return best
if __name__=="__main__":
    sv=float(sys.argv[1]); L=int(sys.argv[2]); sg=float(sys.argv[3]); kmax=float(sys.argv[4]); nk=int(sys.argv[5]); tl=float(sys.argv[6])
    r=run(sv,L,sg,np.linspace(0,kmax,nk),tl); print(f"s={sv} L={L} sg={sg} kmax={kmax} nk={nk}: LPcap={r['cap']:.6f} safe={r['beta_safe']:.6f} CONST={1/r['beta_safe']:.6f} H0={r['H0']:.2f} it={r['it']} t={r['t']:.0f}",flush=True)
    pickle.dump(r,open(f"../results/ioncut_s{sv}_L{L}_sg{sg}_k{kmax}.pkl","wb"))
