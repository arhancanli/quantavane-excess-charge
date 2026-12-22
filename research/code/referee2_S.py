# referee: S_s by (1) sinc collocation in u=log r, symmetric standard form ; (2) shooting on the eigenvalue E by Riccati/Prufer with DOP853
import numpy as np, sys
from scipy.linalg import eigh
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def sinc_eigs(a,s,h,uL,uR):
    n=int(round((uR-uL)/h))+1; u=uL+h*np.arange(n); i=np.arange(n)
    d=i[:,None]-i[None,:]
    with np.errstate(divide='ignore',invalid='ignore'):
        D=np.where(d==0,np.pi**2/3,2.0*(-1.0)**(np.abs(d)%2)/np.where(d==0,1,d)**2)/h**2   # -d2/du2
    A=0.5*D+np.diag(a/2+np.exp(u)); w=np.exp((s-2)*u/2)   # E e^{-(s-2)u}
    M=w[:,None]*A*w[None,:]
    e=eigh((M+M.T)/2,eigvals_only=True); return e[e<0]
def S_sinc(s,h):
    tot=0; det=[]
    for l in range(0,10):
        a=(l+.5)**2-s*s/4
        if a>=0: break
        gam=np.sqrt(-a); K=9  # keep modes till exp(-(s-2) pi K/gam)
        uL=-K*np.pi/gam-3; uR=4.5
        e=sinc_eigs(a,s,h,uL,uR); e=np.sort(e)
        rat=np.exp(-(s-2)*np.pi/gam); 
        good=e[:6]; tail=-good[-1]*rat/(1-rat)
        x=-good.sum()+tail; tot+=2*(2*l+1)*x; det.append((l,[float('%.8g'%v) for v in good[:3]],e[1]/e[0],rat))
    return tot,det
def nodes_theta(a,s,E,uL,uR):
    # Prufer: h=r sin th, h'=r cos th ; h''=(a+2e^u-2E e^{-(s-2)u})h =: Q h ; th'=cos^2-Q sin^2
    f=lambda u,y:[np.cos(y[0])**2-(a+2*np.exp(u)-2*E*np.exp(-(s-2)*u))*np.sin(y[0])**2]
    Q0=a+2*np.exp(uL)-2*E*np.exp(-(s-2)*uL); th0=np.arctan2(1,np.sqrt(Q0))
    r=solve_ivp(f,(uL,uR),[th0],method='LSODA',rtol=1e-11,atol=1e-12); return r.y[0,-1]
def shoot(s,l,k,guess):
    a=(l+.5)**2-s*s/4
    def F(le):
        E=-np.exp(le); uL=(np.log(400/(2*-E)))/(-(s-2)); uR=np.log(200.)
        # at uR the decaying solution has th -> pi - arctan(1/sqrt Q) + k pi ; growing th-> arctan(1/sqrtQ)+m pi
        Q=a+2*np.exp(uR)-2*E*np.exp(-(s-2)*uR)
        return nodes_theta(a,s,E,uL,uR)-(k+1)*np.pi+np.pi/2-0.0*Q   # crossing between m=k and m=k+1
    g=np.log(-guess); return -np.exp(brentq(F,g-0.05,g+0.05,xtol=1e-9))
for s in ([float(x) for x in sys.argv[1:]] if __name__=="__main__" else []):
    r1,d1=S_sinc(s,0.10); r2,d2=S_sinc(s,0.075)
    out=[]
    for (l,ev,rr,rat) in d2:
        out.append((l,ev,round(rr,5),round(rat,5)))
    sh=[]
    for (l,ev,_,_) in d2:
        for k in (0,1):
            try: sh.append((l,k,float('%.8g'%shoot(s,l,k,ev[k]))))
            except Exception as ex: sh.append((l,k,'fail '+str(ex)[:30]))
    print('s=%.3f S(h=.10)=%.7f S(h=.075)=%.7f'%(s,r1,r2),out,'SHOOT',sh,flush=True)
