# Independent test of the Pauli lemma: Tr A_s gamma >= -S mu^{-(s-2)} - mu Tr r^{s-1} gamma, optimised over mu, on explicit states (hydrogenic closed shells, Slater orbitals).
import numpy as np
from math import factorial
from scipy.special import genlaguerre
r=np.linspace(1e-6,400,800001); dr=r[1]-r[0]; Sn={2.5:.27677,3.0:.19488,3.5:.24400,4.9:2.35468}
def R(n,l,Z=1.0):
    x=2*Z*r/n; f=x**l*np.exp(-x/2)*genlaguerre(n-l-1,2*l+1)(x); return f/np.sqrt((f*f*r*r).sum()*dr)
def terms(f,l,s):                               # <A_s> = 1/2[ int r^s |grad f|^2 - s(s+1)/2 int r^{s-2} f^2 ],  <r^{s-1}>
    d=np.gradient(f,dr); return .5*((r**s*(d*d+l*(l+1)*f*f/r**2)*r*r).sum()-s*(s+1)/2*(r**(s-2)*f*f*r*r).sum())*dr,(r**(s-1)*f*f*r*r).sum()*dr
for s in Sn:
    p=s-1
    for nm,occ in {'1s2':[(1,0)],'n<=2':[(1,0),(2,0),(2,1)],'n<=3':[(n,l) for n in(1,2,3) for l in range(n)],'s only 1s-6s':[(n,0) for n in range(1,7)]}.items():
        K=M=N=0
        for n,l in occ: k,m=terms(R(n,l),l,s); g=2*(2*l+1); K+=g*k; M+=g*m; N+=g
        b=-(p/(p-1))*((p-1)*Sn[s])**(1/p)*M**((p-1)/p); old=-(s*s-1)/8*N**(1/p)*M**((p-1)/p); print(f"s={s} {nm:12s} N={N:3d} Tr A gamma={K:12.4f}  Pauli bound={b:10.4f}  old bound={old:10.4f}  {'OK' if K>=b-1e-6*abs(b) else 'VIOLATION'}")
