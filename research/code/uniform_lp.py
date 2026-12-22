# LP (two-point, positive-definite) floor for the uniform electron gas, density 1.
# h positive definite, h(r) <= 1/r ; bound C = 1/2 * ghat(0) + 1/2 * h(0), g = 1/r - h >= 0
import numpy as np
from scipy.special import eval_genlaguerre as L, erfc
from scipy.optimize import linprog
def solve(D, ell, nr=1200):
    # work in scaled length r' = r/ell ; C = A/ell + B ell^2 with A = h'(0)/2, B = ghat'(0)/2
    t = np.concatenate([np.linspace(1e-6,1,200), np.linspace(1,np.sqrt(6*D+40),nr)])
    n = np.arange(D)
    x = 2*np.pi*(t/np.sqrt(2*np.pi))**2          # x = 2 pi r^2
    r = np.sqrt(x/(2*np.pi))
    P = np.array([L(k,0.5,x) for k in n]).T
    from scipy.special import erfcx
    g0 = erfcx(np.sqrt(np.pi)*r)/r               # times e^{-pi r^2}
    h0 = 1/(np.pi*r**2)
    sg = (-1.0)**n
    s = 1/np.maximum(1,np.abs(P).max(1))
    A_ub = np.vstack([P*s[:,None], -(P*sg)*s[:,None]])
    b_ub = np.concatenate([g0*s, h0*s])
    L0 = np.array([L(k,0.5,0.0) for k in n])
    c = 0.5*L0/ell - 0.5*sg*L0*ell**2
    col = np.abs(L0)
    res = linprog(c/col, A_ub=A_ub/col, b_ub=b_ub, bounds=[(None,None)]*D, method='highs')
    return (0.5*2/ell + 0.5*1*ell**2 + res.fun) if res.status==0 else np.nan, res
if __name__=="__main__":
    from scipy.optimize import minimize_scalar
    print("ion sphere C0", 0.9*(4*np.pi/3)**(1/3))
    for D in (4,8,12,16,24,32):
        best=min((solve(D,l,500)[0],l) for l in np.linspace(0.5,1.8,27))
        m=minimize_scalar(lambda l: solve(D,l)[0] if np.isfinite(solve(D,l)[0]) else 9, bracket=(best[1]-.05,best[1],best[1]+.05), options=dict(maxiter=12))
        print(D, round(m.fun,7), round(m.x,4), flush=True)
