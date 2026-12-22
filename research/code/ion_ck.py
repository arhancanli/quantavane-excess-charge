# Lean, restartable row/column generation (checkpoint every round). Same LP as ion_cg.py; memory < 200 MB.
import numpy as np, sys, time, pickle, os, highspy
from numpy.polynomial.legendre import legvander
INF=highspy.kHighsInf
def main(sv,L,sgs,kmax,tlim,ck,h0w=1e-5,U=8.0,tol=2e-6):
    t0=time.time(); pool=np.array([(l,k,sg) for sg in sgs for l in range(L+1) for k in np.arange(0,kmax+1e-9,0.7/sg)])
    LI=pool[:,0].astype(int); key=np.c_[pool[:,1],2*pool[:,2]**2]; ku,ki=np.unique(key,axis=0,return_inverse=True); ki=ki.ravel()
    sech=lambda u:1/np.cosh((sv-1)*u/2); G=lambda u,c:np.cosh(sv*u/2)*sech(u)/np.sqrt(np.maximum(2*(np.cosh(u)-c),1e-300))
    rad=lambda u:np.cos(np.outer(u,ku[:,0]))*np.exp(-u[:,None]**2/ku[:,1][None])*sech(u)[:,None]
    fx=np.r_[np.linspace(0,1.2,300,endpoint=False),np.linspace(1.2,U,170)]; th=np.r_[np.linspace(0,1.2,190,endpoint=False),np.linspace(1.2,np.pi,110)]; nu,nt=len(fx),len(th)
    fR=rad(fx); fP=legvander(np.cos(th),L); GG=G(fx[:,None],np.cos(th)[None])
    if os.path.exists(ck): d=pickle.load(open(ck,'rb')); ru,rt=d['ru'],d['rt']; cols=[int(j) for t in d['cols'] for j in np.where((LI==t[0])&(np.abs(pool[:,1]-t[1])<1e-9)&(pool[:,2]==t[2]))[0]]
    else:
        a,b=[z.ravel() for z in np.meshgrid(np.linspace(0,1,20)**1.4*6,np.linspace(0,np.pi,20),indexing='ij')]; ok=2*(np.cosh(a)-np.cos(b))>1e-2; ru,rt=a[ok],b[ok]; cols=list(np.where((pool[:,1]<3)&(pool[:,2]==sgs[0]))[0][::2])
    best=None; it=0
    while True:
        it+=1; R=rad(ru); P=legvander(np.cos(rt),L); m=len(ru); h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('threads',1)
        A=np.hstack([np.ones((m,1)),P[:,LI[cols]]*R[:,ki[cols]]]); n=A.shape[1]; lo=np.zeros(n); lo[0]=-INF; c=np.full(n,h0w); c[0]=-1; h.addVars(n,lo,np.full(n,INF)); h.changeColsCost(n,np.arange(n,dtype=np.int32),c)
        h.addRows(m,np.full(m,-INF),G(ru,np.cos(rt)),m*n,np.arange(0,m*n,n,dtype=np.int32),np.tile(np.arange(n,dtype=np.int32),m),A.ravel()); del A
        for inner in range(25):
            h.run(); s=h.getSolution(); y=np.array(s.row_dual); red=h0w-((P*y[:,None]).T@R)[LI,ki]; red[cols]=0; j=np.argsort(red)[:50]; j=j[red[j]<-3e-7]
            if len(j)==0: break
            B=P[:,LI[j]]*R[:,ki[j]]; k=len(j); h.addCols(k,np.full(k,h0w),np.zeros(k),np.full(k,INF),m*k,np.arange(0,m*k,m,dtype=np.int32),np.tile(np.arange(m,dtype=np.int32),k),B.T.ravel()); cols+=[int(q) for q in j]
        h.run(); s=h.getSolution(); x=np.array(s.col_value); rc=np.array(s.col_dual); be=x[0]; cf=np.maximum(x[1:],0); C=np.zeros((L+1,len(ku))); np.add.at(C,(LI[cols],ki[cols]),cf)
        D=GG-be-(fR@C.T)@fP.T; mn=D.min(); bs=be+min(mn,0); nz=cf>1e-10; T=[(int(LI[q]),float(pool[q,1]),float(pool[q,2]),float(v)) for q,v in zip(np.array(cols)[nz],cf[nz])]
        if best is None or bs>best['beta_safe']: best=dict(s=sv,beta=be,beta_safe=bs,terms=T,H0=cf.sum()); pickle.dump(best,open(ck+'.best','wb'))
        sl=G(ru,np.cos(rt))-np.array(s.row_value); kr=sl<0.02; keepc=(cf>1e-10)|(rc[1:]<2e-4); cols=[q for q,z in zip(cols,keepc) if z]
        Z=np.pad(D,1,constant_values=9.); Z[0]=Z[2]; Z[:,0]=Z[:,2]; Z[:,-1]=Z[:,-3]; lm=np.ones_like(D,bool)
        for a in(-1,0,1):
            for b in(-1,0,1): lm&=D<=Z[1+a:nu+1+a,1+b:nt+1+b]
        i=np.where(lm&(D<-tol/2)); o=np.argsort(D[i])[:90]; ru=np.r_[ru[kr],fx[i[0][o]]]; rt=np.r_[rt[kr],th[i[1][o]]]
        pickle.dump(dict(ru=ru,rt=rt,cols=[tuple(pool[q]) for q in cols]),open(ck,'wb'))
        if mn>-tol or time.time()-t0>tlim: break
    print(f"s={sv} L={L} cap={be:.6f} safe={best['beta_safe']:.6f} CONST={1/best['beta_safe']:.6f} H0={best['H0']:.2f} terms={len(best['terms'])} rounds={it} rows={len(ru)} cols={len(cols)} t={time.time()-t0:.0f} {'CONVERGED' if mn>-tol else 'more'}",flush=True)
sv,L,sg,km,tl=float(sys.argv[1]),int(sys.argv[2]),[float(z) for z in sys.argv[3].split(',')],float(sys.argv[4]),float(sys.argv[5])
hw=float(sys.argv[6]) if len(sys.argv)>6 else 1e-5
main(sv,L,sg,km,tl,f"../results/ck_s{sv}_L{L}"+(f"_h{hw:g}" if len(sys.argv)>6 else "")+".pkl",h0w=hw)
