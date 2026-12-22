# S_s = sum of |negative eigenvalues| (2 spins, multiplicity 2l+1) of  A_s + |x|^{s-1},  A_s = (1/2) Re |x|^s (-Delta)  on L^2(R^3).
# With f = |x|^{-s/2} g, g = r^{-1/2} h(log r) Y_lm :  <f,A_s f> = 1/2 int (|h'|^2 + a_l |h|^2) du, a_l=(l+1/2)^2 - s^2/4,
# int |x|^{s-1}|f|^2 = int e^u |h|^2 du,  int |f|^2 = int e^{(2-s)u}|h|^2 du.   Then for 0<=gamma<=1 (spin 1/2):  Tr A_s gamma >= -S mu^{-(s-2)} - mu Tr|x|^{s-1}gamma for all mu>0.
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import quad
from math import pi,sqrt
def S(s,n=6000,lo=-60,hi=2.5):
    lo=max(lo,-34/(s-2)); u=np.linspace(lo,hi,n); d=u[1]-u[0]; tot=0; info=[]
    for l in range(6):
        a=(l+.5)**2-s*s/4
        if a>=0: break
        w=np.exp(-(2-s)*u/2)                       # phi = h/w ; symmetric generalised problem
        D=(1/d**2+a/2+np.exp(u))*w*w; E=-0.5/d**2*w[:-1]*w[1:]
        ev=eigh_tridiagonal(D,E,select='v',select_range=(-1e3,0),eigvals_only=True); t=-ev.sum(); tot+=2*(2*l+1)*t; info.append((l,len(ev),round(t,5)))
    return tot,info
def Cp(p):
    f=lambda r:(1-r**p)**1.5
    a,b,c=[4*pi*quad(g,0,1)[0] for g in (lambda r:r*r*f(r),lambda r:r**(2+p)*f(r),lambda r:r*r*f(r)**(5/3))]; return c**(p/2)*b/a**(1+5*p/6)
def loss(s,N,R=1.456,S0=None):
    S0=S0 or S(s)[0]; p=s-1; return (s-1)/(s-2)*((s-2)*S0/N)**(1/p)*Cp(p)**(-1/p)*sqrt(5)*(2*R/(9*pi**2))**(1/3)*N**(-2/3)
if __name__=="__main__":
    for s in (2.3,2.5,2.75,3.0,3.5,4.0,4.5,4.9):
        a,i=S(s); b,_=S(s,n=12000); old=(s*s-1)/8*Cp(s-1)**(-1/(s-1))*sqrt(5)*(2*1.456/(9*pi**2))**(1/3)
        print(f"s={s}: S={a:.5f} (fine {b:.5f}) {i}  loss/Z at N=100: new {loss(s,100,S0=b):.5f}  old {old*100**(-2/3):.5f}")
