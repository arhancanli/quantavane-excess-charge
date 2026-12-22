# PROVES an upper bound for S_s = sum of |negative eigenvalues| (spin 2, multiplicity 2l+1) of A_s + |x|^{s-1}.
# S = sum_{l: l+1/2 < s/2} 2(2l+1) int_0^inf N_l(t) dt ; N_l(t) = number of negative eigenvalues of -1/2 d^2/du^2 + V, V = a_l/2 + e^u + t e^{-(s-2)u}.
# N_l(t) <= number for Neumann conditions on [lo,hi] (V >= 0 outside) with V replaced by a piecewise constant lower bound (V convex: tangent line).
# Neumann count at energy 0 = zeros of the solution with h(lo)=1, h'(lo)=0, plus 1 if h h' < 0 at hi (Pruefer angle). N_l is nonincreasing in t.
import sys, json
from fractions import Fraction as Fr
from flint import arb, ctx, fmpq
ctx.prec=220
def q(x): f=Fr(str(x)); return arb(fmpq(f.numerator,f.denominator))
def U(x): return float(x.upper())+abs(float(x.upper()))*1e-15
def s_f(s): return float(s.mid())
def count(a,s,t,cell=0.03):
    m=-a/2; hi=U(m.log())+1e-9; lo=-U((m/t).log()/(s-2))-1e-9
    if lo>=hi: return 0
    hi+=1.8; lo-=min(3.0/(s_f(s)-2),6.0)          # any [lo,hi] containing {V<0} is allowed; wider = sharper
    K=max(40,int((hi-lo)/cell)+1); pts=[lo+(hi-lo)*i/K for i in range(K+1)]; h,d=arb(1),arb(0); z=0
    for i in range(K):
        x0,x1=arb(pts[i]),arb(pts[i+1]); um=(x0+x1)/2; r=(x1-x0)/2; L=x1-x0; g=um.exp(); f=t*(-(s-2)*um).exp()
        V=a/2+g+f-abs(g-(s-2)*f)*r; V=arb(V.lower()); k2=-2*V                      # exact constant <= V on the cell
        if k2>0: k=k2.sqrt(); c,sn=(k*L).cos(),(k*L).sin(); h1,d1=h*c+d*sn/k,-h*k*sn+d*c; assert k*L<1.5
        elif k2<0: k=(-k2).sqrt(); c,sn=(k*L).cosh(),(k*L).sinh(); h1,d1=h*c+d*sn/k,h*k*sn+d*c
        else: h1,d1=h+d*L,d
        if not (h1>0 or h1<0): return None
        z+=bool(h1>0)!=bool(h>0); w=arb((abs(h1)+abs(d1)).mid()); h,d=h1/w,d1/w
    if not (h*d>=0 or h*d<0): return None
    return z+(1 if h*d<0 else 0)
def bound(ss,ratio=1.06,tmin=1e-7):
    s=q(ss); tot=arb(0); out=[]
    for l in range(12):
        a=(arb(2*l+1)/2)**2-s*s/4
        if a>=0: break
        m=-a/2; t=arb(tmin); I=arb(0)
        # tail 0<t<tmin : N <= 1 + sqrt(2m)/pi*(hi-lo), hi-lo <= max(log m,0) + log(m/t)/(s-2)
        lg=m.log(); lg=lg if lg>0 else arb(0); I+=t*(1+(2*m).sqrt()/arb.pi()*(lg+((m/t).log()+1)/(s-2)))
        n=None
        while True:
            n=count(a,s,t)
            j=0
            while n is None:                                       # smaller t only raises N, so this stays an upper bound
                j+=1; n=count(a,s,t*(1-arb(j)*arb(2)**-12),cell=0.03/(1+0.07*j))
                if j>12: raise SystemExit("undecided")
            if n==0: break
            t2=t*arb(ratio); I+=(t2-t)*n; t=t2
        tot+=2*(2*l+1)*I; out.append((l,U(I)))
    return U(tot),out
if __name__=="__main__":
    ratio=float(sys.argv[2]) if len(sys.argv)>2 else 1.06
    b,o=bound(sys.argv[1],ratio); print(json.dumps(dict(s=sys.argv[1],S_upper=b,by_l=o)),flush=True)
