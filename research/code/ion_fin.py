# LP with extra positive definite columns: the smoothed full angular part of the Coulomb kernel,
#   S_{a,e}(u,th) = sum_{l>=1} exp(-(l+a)(sqrt(u^2+e^2))) P_l  is NOT used; we use sum_{l>=1} e^{-(l+a)(|u|+e)} P_l = e^{-(a-1/2)w}/sqrt(2(cosh w - cos th)) - e^{-a w}, w=|u|+e  (each l: e^{-(l+a)|u|} is PD).
# Question: how high can beta go when H(0) is allowed to grow (cost ~ Z^{1/3} after optimising e)?
import numpy as np, sys, time, highspy
from numpy.polynomial.legendre import legvander
INF=highspy.kHighsInf; sv=float(sys.argv[1]); L=int(sys.argv[2]); es=[float(z) for z in sys.argv[3].split(',')]; tl=float(sys.argv[4]); t0=time.time()
sgs=[1.0,2.5,6.0]; KM=float(sys.argv[5]) if len(sys.argv)>5 else 14; As=[0.5,0.75,1,1.5,2,3,4.5,7]
pool=[(l,k,sg) for sg in sgs for l in range(L+1) for k in np.arange(0,KM+1e-9,0.8/sg)]; sm=[(a,e) for a in As for e in es]
P0=np.array(pool); LI=P0[:,0].astype(int); ku,ki=np.unique(np.c_[P0[:,1],2*P0[:,2]**2],axis=0,return_inverse=True); ki=ki.ravel()
sech=lambda u:1/np.cosh((sv-1)*u/2); G=lambda u,th:np.cosh(sv*u/2)*sech(u)/np.sqrt(np.maximum(2*(np.cosh(u)-np.cos(th)),1e-300))
def cols(u,th):
    R=np.cos(np.outer(u,ku[:,0]))*np.exp(-u[:,None]**2/ku[:,1][None]); A=legvander(np.cos(th),L)[:,LI]*R[:,ki]; S=[]
    for a,e in sm: w=u+e; S.append(np.exp(-(a-.5)*w)/np.sqrt(2*(np.cosh(w)-np.cos(th)))-np.exp(-a*w))
    return np.hstack([A,np.array(S).T])*sech(u)[:,None]
h0=np.r_[np.ones(len(pool)),[np.exp(-(a-.5)*e)/np.sqrt(2*(np.cosh(e)-1))-np.exp(-a*e) for a,e in sm]]
x,y=[z.ravel() for z in np.meshgrid(np.r_[0,np.geomspace(.01,7,34)],np.r_[0,np.geomspace(.02,np.pi,34)],indexing='ij')]; ok=2*(np.cosh(x)-np.cos(y))>1e-6; ru,rt=x[ok],y[ok]
fu=np.r_[0,np.geomspace(.002,8,230)]; ft=np.r_[0,np.geomspace(.004,np.pi,150)]; FU,FT=[z.ravel() for z in np.meshgrid(fu,ft,indexing='ij')]; ok=2*(np.cosh(FU)-np.cos(FT))>1e-9; FU,FT=FU[ok],FT[ok]
n=len(h0); act=np.r_[np.arange(0,len(pool),9),np.arange(len(pool),n)]; hw=float(sys.argv[6]) if len(sys.argv)>6 else 1e-6
for it in range(40):
    A=cols(ru,rt); m=len(ru); inn=set(act.tolist()); h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('threads',1)
    B=np.hstack([np.ones((m,1)),A[:,act]]); q=B.shape[1]; h.addVars(q,np.r_[-INF,np.zeros(q-1)],np.full(q,INF)); h.changeColsCost(q,np.arange(q,dtype=np.int32),np.r_[-1,hw*h0[act]]); h.addRows(m,np.full(m,-INF),G(ru,rt),m*q,np.arange(0,m*q,q,dtype=np.int32),np.tile(np.arange(q,dtype=np.int32),m),B.ravel())
    for inner in range(30):
        h.run(); s=h.getSolution(); d=np.array(s.row_dual); red=hw*h0-d@A; red[act]=0; j=np.argsort(red)[:60]; j=j[red[j]<-1e-7]
        if len(j)==0: break
        k=len(j); h.addCols(k,hw*h0[j],np.zeros(k),np.full(k,INF),m*k,np.arange(0,m*k,m,dtype=np.int32),np.tile(np.arange(m,dtype=np.int32),k),A[:,j].T.ravel()); act=np.r_[act,j]
    h.run(); s=h.getSolution(); X=np.array(s.col_value); be=X[0]; c=np.maximum(X[1:],0); nz=c>1e-11; an=act[nz]; cn=c[nz]
    D=np.concatenate([G(FU[i:i+6000],FT[i:i+6000])-be-cols(FU[i:i+6000],FT[i:i+6000])[:,an]@cn for i in range(0,len(FU),6000)]); mn=D.min(); H0=float(cn@h0[an])
    if mn>-3e-5 or time.time()-t0>tl: break
    o=np.argsort(D)[:2500]; o=o[D[o]<-1e-5]; pick=[]; 
    for i in o:
        if all(abs(FU[i]-FU[p])+abs(FT[i]-FT[p])>.12*(FU[i]+FT[i]) for p in pick): pick.append(i)
        if len(pick)>=70: break
    sl=G(ru,rt)-np.array(s.row_value); kp=sl<.05; ru=np.r_[ru[kp],FU[pick]]; rt=np.r_[rt[kp],FT[pick]]; rc=np.array(s.col_dual)[1:]; act=act[(c>1e-11)|(rc<1e-4)]
bs=be+min(mn,0); N=1/hw+1
import pickle
pickle.dump(dict(s=sv,L=L,beta=be,beta_safe=bs,H0=H0,N=N,terms=[(int(LI[j]),float(P0[j,1]),float(P0[j,2]),float(v)) for j,v in zip(an,cn) if j<len(pool)],smooth=[(sm[j-len(pool)][0],sm[j-len(pool)][1],float(v)) for j,v in zip(an,cn) if j>=len(pool)]),open(f"../results/fin_s{sv}_L{L}_N{N:.0f}.pkl","wb"))
print(f"  VALUE at N={N:.0f}: beta(N-1)-H0 = {bs*(N-1)-H0:.3f}  | ",end="")
print(f"s={sv} L={L} e={es}: beta={be:.5f} grid-safe={bs:.5f} slope={1/bs:.5f} H0={H0:.1f} smooth-weight={sum(v for a,v in zip(an,cn) if a>=len(pool)):.3f} rounds={it+1} t={time.time()-t0:.0f}",flush=True)
