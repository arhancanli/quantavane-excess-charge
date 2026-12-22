# Row + column generation for the excess-charge LP. Column (l,k,sg): P_l(cos th) cos(k u) exp(-u^2/(2 sg^2)), coefficient >= 0.
import numpy as np, sys, time, pickle, highspy
from numpy.polynomial.legendre import legvander
INF=highspy.kHighsInf
def run(sv,L,sgs,kmax,tlim=50,h0w=1e-5,nu=520,nt=330,U=8.0,tol=3e-6,threads=1,verbose=False,betafix=None):
    t0=time.time(); pool=[]
    for sg in sgs:
        ks=np.arange(0,kmax+1e-9,0.7/sg)
        for l in range(L+1): pool+= [(l,k,sg) for k in ks]
    pool=np.array(pool); PLI=pool[:,0].astype(int); K=pool[:,1]; S2=2*pool[:,2]**2
    ku,ki=np.unique(np.c_[K,S2],axis=0,return_inverse=True); ki=ki.ravel()
    sech=lambda u:1/np.cosh((sv-1)*u/2)
    G=lambda u,ct:np.cosh(sv*u/2)*sech(u)/np.sqrt(np.maximum(2*(np.cosh(u)-ct),1e-300))
    def rad(u): return np.cos(np.outer(u,ku[:,0]))*np.exp(-u[:,None]**2/ku[:,1][None])*sech(u)[:,None]
    fx=np.concatenate([np.linspace(0,1.2,nu*3//5,endpoint=False),np.linspace(1.2,U,nu-nu*3//5)]); fth=np.concatenate([np.linspace(0,1.2,nt*3//5,endpoint=False),np.linspace(1.2,np.pi,nt-nt*3//5)]); fc=np.cos(fth); fR=rad(fx); fP=legvander(fc,L); UU,CC=np.meshgrid(fx,fc,indexing='ij'); GG=G(UU,CC)
    x=np.linspace(0,1,22)**1.4*6; c=np.cos(np.linspace(0,np.pi,22)); u,ct=[z.ravel() for z in np.meshgrid(x,c,indexing='ij')]; ok=2*(np.cosh(u)-ct)>1e-2; ru,rc=u[ok],ct[ok]
    act=list(np.where((K<3)&(PLI<=L)&(np.abs(pool[:,2]-sgs[0])<1e-9))[0][::2]); best=None; it=0
    h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('threads',threads); h.addVars(1,np.array([-INF]),np.array([INF])); h.changeColCost(0,-1.0)
    rowR=np.zeros((0,len(ku))); rowP=np.zeros((0,L+1)); cols=[]
    def addrows(u,ct):
        nonlocal rowR,rowP
        R=rad(u); P=legvander(ct,L); A=np.hstack([np.ones((len(u),1)),P[:,PLI[cols]]*R[:,ki[cols]]]) if cols else np.ones((len(u),1)); m,n=A.shape
        h.addRows(m,np.full(m,-INF),G(u,ct),m*n,np.arange(0,m*n,n,dtype=np.int32),np.tile(np.arange(n,dtype=np.int32),m),A.ravel()); rowR=np.vstack([rowR,R]); rowP=np.vstack([rowP,P])
    def addcols(j):
        j=[q for q in j if q not in set(cols)]; m=len(rowR)
        if not j: return 0
        A=(rowP[:,PLI[j]]*rowR[:,ki[j]]); n=len(j); h.addCols(n,np.full(n,h0w),np.zeros(n),np.full(n,INF),m*n,np.arange(0,m*n,m,dtype=np.int32),np.tile(np.arange(m,dtype=np.int32),n),A.T.ravel()); cols.extend(j); return n
    addrows(ru,rc); addcols(act)
    while True:
        it+=1; 
        for inner in range(12):
            h.run(); sol=h.getSolution(); y=np.array(sol.row_dual); W=(rowP*y[:,None]).T@rowR; red=h0w-W[PLI,ki]
            j=np.argsort(red)[:60]; j=j[red[j]<-1e-7]
            if len(j)==0 or addcols(list(j))==0: break
        h.run(); sol=h.getSolution()
        x=np.array(sol.col_value); be=x[0]; cf=np.maximum(x[1:],0); C=np.zeros((L+1,len(ku))); np.add.at(C,(PLI[cols],ki[cols]),cf)
        D=GG-be-(fR@C.T)@fP.T; mn=D.min(); bs=be+min(mn,0)
        if best is None or bs>best['beta_safe']: nz=cf>1e-10; best=dict(s=sv,beta=be,beta_safe=bs,terms=[(int(PLI[q]),float(K[q]),float(pool[q,2]),float(v)) for q,v in zip(np.array(cols)[nz],cf[nz])],H0=cf.sum())
        if verbose: print(f"  it{it} beta={be:.6f} slack={mn:.1e} rows={len(rowR)} cols={len(cols)} t={time.time()-t0:.0f}",flush=True)
        if mn>-tol or time.time()-t0>tlim: break
        Z=np.pad(D,1,constant_values=9.); Z[0]=Z[2]; Z[:,0]=Z[:,2]; Z[:,-1]=Z[:,-3]; lm=np.ones_like(D,bool)
        for a in(-1,0,1):
            for b in(-1,0,1): lm&=D<=Z[1+a:nu+1+a,1+b:nt+1+b]
        i=np.where(lm&(D<-tol/2)); o=np.argsort(D[i])[:80]; addrows(fx[i[0][o]],fc[i[1][o]])
    best.update(cap=be,it=it,t=time.time()-t0,rows=len(rowR),cols=len(cols)); return best
if __name__=="__main__":
    sv=float(sys.argv[1]); L=int(sys.argv[2]); sgs=[float(z) for z in sys.argv[3].split(',')]; km=float(sys.argv[4]); tl=float(sys.argv[5]); hw=float(sys.argv[6]) if len(sys.argv)>6 else 1e-5
    r=run(sv,L,sgs,km,tl,hw); print(f"s={sv} L={L} sg={sgs} kmax={km}: cap={r['cap']:.6f} safe={r['beta_safe']:.6f} CONST={1/r['beta_safe']:.6f} H0={r['H0']:.2f} terms={len(r['terms'])} it={r['it']} rows={r['rows']} cols={r['cols']} t={r['t']:.0f}",flush=True)
    pickle.dump(r,open(f"../results/cg_s{sv}_L{L}_{'-'.join(map(str,sgs))}_h{hw}.pkl","wb"))
