import sys; sys.path.insert(0,'code'); pass
import numpy as np, pauli_rig as R, referee2_S as M
from flint import arb
bad=0;tot=0;eq=0
for ss in ('2.25','3.0','3.2','4','4.9'):
    s=float(ss)
    for l in (0,1):
        a=(l+.5)**2-s*s/4
        if a>=0: continue
        g=np.sqrt(-a); e=np.sort(M.sinc_eigs(a,s,0.08,-9*np.pi/g-3,4.5)); q=R.q(ss); A=(arb(2*l+1)/2)**2-q*q/4
        for t in np.geomspace(3e-6 if ss!='2.25' else 1e-3,3,60):
            n=R.count(A,q,arb(float(t))); 
            if n is None: continue
            true=int((e<-t).sum()); tot+=1; bad+=n<true; eq+=n==true
print('pauli_rig.count against my eigenvalues: tests',tot,'below true count (must be 0)',bad,'equal',eq)
