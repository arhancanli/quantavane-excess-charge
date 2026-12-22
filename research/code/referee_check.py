# Referee's own checker of (P), written from the statement alone (22 Dec 2026), before reading ion_verify_arb.py / ion_verify_iv.py.
#   F(u,t) = cosh(s u/2)/sqrt(D) - beta cosh((s-1)u/2) - H(u,t) >= 0,  D = 2(cosh u - cos t) = 4(sinh^2(u/2)+sin^2(t/2)),
#   H = sum c P_l(cos t) cos(k u) exp(-u^2/(2 g^2)),  u >= 0 (F is even in u), t in [0,pi], (u,t) != (0,0).
# Method (quadtree, exact dyadic centres, Arb balls):
#  (R) Remainder of H.  P_l(cos t)=sum_m a_m cos(m t), a_m>=0, sum a_m=1; cos(ku)exp(-u^2/2g^2) = E cos(X u), X = +-k + N(0,1/g^2).
#      So H = int cos(X u) cos(m t) dnu, nu >= 0 and (X,m)-symmetric, hence for every direction (a,b) the second derivative of H is at most
#      a^2 Muu + b^2 Mtt in absolute value, Muu = sum c (k^2+1/g^2), Mtt = sum c l(l+1)/2  (value of -d^2/dt^2 P_l(cos t) at 0).
#  (K) K - beta cosh: first-order Taylor at the centre with the Hessian enclosed over the whole cell in balls.
#  (0) Crude test, also used next to the singular point: K >= cosh(s u_min/2)/sqrt(D_max) and H <= H0.
#  (T) Tail u >= U: K >= e^{(s-1)u/2}/(2(1+e^{-u})), so K - beta cosh >= (1/2) e^{(s-1)U/2} [1/(1+e^{-U}) - beta(1+e^{-(s-1)U})] when [..]>0; need > H0.
# Usage: referee_check.py CERT u0 u1 [dbeta]   (u0,u1 multiples of 1/16; the tail is checked in every run, with U = 7)
import json,sys,time
from fractions import Fraction as Fr
from flint import arb,fmpq,ctx
ctx.prec=80
def q(x): f=Fr(str(x)); return arb(fmpq(f.numerator,f.denominator))
def ball(c,h): return arb(c,h)
def lo(x): return x.lower()
class Cert:
    def __init__(S,path,db='0'):
        d=json.load(open(path)); S.s=q(d['s']); S.beta=q(Fr(d['beta'])+Fr(db)); S.T=[(int(l),Fr(k),Fr(g),Fr(c)) for l,k,g,c in d['terms']]
        assert all(c>=0 and g>0 and l>=0 for l,k,g,c in S.T)
        S.H0=q(sum(c for *_,c in S.T)); S.L=max(l for l,*_ in S.T)
        S.Muu=q(sum(c*(k*k+1/(g*g)) for l,k,g,c in S.T)); S.Mtt=q(sum(c*Fr(l*(l+1),2) for l,k,g,c in S.T))
        S.by={}                                                      # group by (l,g) for speed
        for l,k,g,c in S.T: S.by.setdefault(g,[]).append((l,q(k),q(c)))
        S.cu={}; S.ct={}
    def u(S,u0):                                                      # a_l(u0), a_l'(u0) where H = sum_l a_l(u) P_l(cos t)
        if u0 in S.cu: return S.cu[u0]
        u=arb(u0); a=[arb(0)]*(S.L+1); b=[arb(0)]*(S.L+1)
        for g,ts in S.by.items():
            ig=1/q(g)**2; e=(-u*u*ig/2).exp()
            for l,k,c in ts:
                si,co=(k*u).sin_cos(); a[l]=a[l]+c*e*co; b[l]=b[l]-c*e*(k*si+u*ig*co)
        r=(a,b,(S.s*u/2).cosh(),(S.s*u/2).sinh(),((S.s-1)*u/2).cosh(),((S.s-1)*u/2).sinh(),u.sinh(),4*(u/2).sinh()**2)
        S.cu[u0]=r; return r
    def t(S,t0):                                                      # P_l(cos t0), d/dt P_l(cos t0)
        if t0 in S.ct: return S.ct[t0]
        si,x=arb(t0).sin_cos(); P=[arb(1),x]; Q=[arb(0),arb(1)]
        for l in range(1,S.L): P.append(((2*l+1)*x*P[l]-l*P[l-1])/(l+1)); Q.append(Q[l-1]+(2*l+1)*P[l])
        r=(P,[-si*y for y in Q],si,4*(arb(t0)/2).sin()**2); S.ct[t0]=r; return r
    def centre(S,u0,t0):                                              # F, F_u, F_t at the centre
        a,b,C,Sh,c1,s1,shu,Du=S.u(u0); P,Q,si,Dt=S.t(t0); D=Du+Dt; q1=1/D.sqrt(); q3=q1/D
        H=Hu=Ht=arb(0)
        for l in range(S.L+1): H=H+a[l]*P[l]; Hu=Hu+b[l]*P[l]; Ht=Ht+a[l]*Q[l]
        return C*q1-S.beta*c1-H, S.s/2*Sh*q1-C*shu*q3-S.beta*(S.s-1)/2*s1-Hu, -C*si*q3-Ht
    def cell(S,u0,t0,h):                                              # True: F>0 on the closed cell [u0-h,u0+h]x[t0-h,t0+h] (minus the singular point)
        um=u0-h; uM=arb(u0+h); D1=4*(uM/2).sinh()**2+4*(ball(t0,h)/2).sin()**2
        if lo((S.s*arb(um)/2).cosh()/arb(D1.upper()).sqrt()-S.beta*((S.s-1)*uM/2).cosh()-S.H0)>0: return 1
        U=ball(u0,h); T=ball(t0,h)
        D=4*(arb(max(um,0))/2).sinh()**2                              # rigorous lower end of D on the cell, computed from monotone parts
        # sin^2(t/2) is increasing on [0,pi]; the cover runs a little past pi, there use the ball value
        lowt=4*(arb(max(t0-h,0))/2).sin()**2 if t0+h<3.14 else 4*(T/2).sin()**2
        Dl=lo(D+lowt); Dh=D1.upper()
        if not Dl>0: return 0
        F,Fu,Ft=S.centre(u0,t0)
        if F.upper()<0: S.bad=(u0,t0,F.str(8)); return -1
        if not lo(F)>0: return 0
        D=arb((Dl+Dh)/2,((Dh-Dl)/2).upper()+arb(2)**-60) if Dh>Dl else arb(Dl)
        q1=1/D.sqrt(); q3=q1/D; q5=q3/D; C=(S.s*U/2).cosh(); Sh=(S.s*U/2).sinh(); shu=U.sinh(); chu=U.cosh(); si,co=T.sin_cos(); s2=S.s/2; s1=(S.s-1)/2
        Kuu=s2*s2*C*q1-2*s2*Sh*shu*q3+C*(3*shu*shu*q5-chu*q3)-S.beta*s1*s1*(s1*U).cosh()
        Ktt=C*(3*si*si*q5-co*q3); Kut=-s2*Sh*si*q3+3*C*shu*si*q5
        n=lambda x: (-lo(x)) if lo(x)<0 else arb(0)
        H=arb(h); rem=H*H/2*(n(Kuu)+n(Ktt)+2*abs(Kut)+S.Muu+S.Mtt)
        S.last=F
        return 1 if lo(F-H*(abs(Fu)+abs(Ft))-rem)>0 else 0
    def tail(S,U=7):
        b=1/(1+(-arb(U)).exp())-S.beta*(1+(-(S.s-1)*U).exp())
        return lo(b)>0 and lo(((S.s-1)*U/2).exp()*b/2-S.H0)>0
def run(path,a,b,db='0',maxd=22):
    S=Cert(path,db); S.bad=None; t0=time.time(); n=0; depth=0; mn=None; R=1/16.0; I0=round(a*16); I1=round(b*16); assert I0/16==a and I1/16==b
    if not S.tail(): return 'FAIL tail',S,0,0,None
    for i in range(I0,I1):
        S.cu={}                                                       # keep the u cache small
        st=[((i+.5)*R,(j+.5)*R,R/2,0) for j in range(51)]              # 51/16 = 3.1875 > pi
        while st:
            u,t,h,d=st.pop(); n+=1; r=S.cell(u,t,h)
            if r==1:
                depth=max(depth,d)
                continue
            if r==-1: return 'FAIL F<0 at '+str(S.bad),S,n,d,None
            if d>=maxd: return f'UNDECIDED at {(u,t,h)}',S,n,d,None
            h/=2; st+=[(u+x,t+y,h,d+1) for x in (-h,h) for y in (-h,h)]
        if len(S.ct)>60000: S.ct={}
    return 'PROVED',S,n,depth,time.time()-t0
if __name__=='__main__':
    p=sys.argv[1]; a=float(sys.argv[2]); b=float(sys.argv[3]); db=sys.argv[4] if len(sys.argv)>4 else '0'
    r,S,n,d,t=run(p,a,b,db)
    print('RESULT',p.split('/')[-1],'u in',[a,b],'dbeta',db,r,'cells',n,'max depth',d,'Muu %s Mtt %s'%(S.Muu.str(5),S.Mtt.str(5)),'sec',None if t is None else round(t,1),flush=True)
