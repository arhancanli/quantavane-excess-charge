# PROGRAM A (Arb ball arithmetic, python-flint). Proves, for every u>=0 and theta in [0,pi],
#   D(u,th) = cosh(s u/2)/sqrt(2(cosh u - cos th)) - beta cosh((s-1)u/2) - sum c_j P_l(cos th) cos(k u) exp(-u^2/(2 sg^2)) >= 0 .
# Input: exact decimal certificate (json). Method: strips in u; second-order Taylor lower bound at cell centres with ball enclosures.
import json, sys, time
from fractions import Fraction as Fr
from flint import arb, ctx, fmpq
ctx.prec=80
def A(x): f=Fr(str(x)); return arb(fmpq(f.numerator,f.denominator))
def ball(lo,hi): return arb((lo+hi)/2,(hi-lo)/2*(1+1e-12)+1e-15)
def lowf(x): return float(x.lower())*(1-1e-15) if x.lower()>0 else float(x.lower())*(1+1e-15)
def load(p):
    c=json.load(open(p)); s=A(c['s']); b=A(c['beta']); T={}
    for l,k,sg,v in c['terms']: assert Fr(v)>=0; T.setdefault(int(l),[]).append((A(k),1/(2*A(sg)**2),A(v)))
    return c,s,b,T,sum(Fr(t[3]) for t in c['terms'])
def radial(T,u):                                  # l -> (h, h', h'') at ball u
    out={}
    for l,tt in T.items():
        a0=a1=a2=arb(0)
        for k,g,v in tt:
            e=v*(-(u*u*g)).exp(); C,S=(k*u).cos(),(k*u).sin(); d=-2*g*u
            a0+=e*C; a1+=e*(d*C-k*S); a2+=e*((d*d-2*g-k*k)*C-2*k*d*S)
        out[l]=(a0,a1,a2)
    return out
def G1(s,u,th,der=True):                          # value, d_u, d_th, uu, ut, tt of cosh(su/2) q^{-1/2}, q=2(cosh u - cos th)
    ch,sh=u.cosh(),u.sinh(); ct,st=th.cos(),th.sin(); q=2*(ch-ct); f=(s*u/2).cosh(); f1=(s*u/2).sinh()*s/2; f2=f*s*s/4
    r=1/q.sqrt(); r3=r/q; r5=r3/q; g=r; gu=-r3*sh; gt=-r3*st; guu=3*r5*sh*sh-r3*ch; gut=3*r5*sh*st; gtt=3*r5*st*st-r3*ct
    return f*g,f1*g+f*gu,f*gt,f2*g+2*f1*gu+f*guu,f1*gt+f*gut,f*gtt
def leg(L,th):                                    # P_l, d_th P_l, d_thth P_l for l<=L (recurrences in cos/sin, stable for thin balls)
    c,sn=th.cos(),th.sin(); p=[arb(1),c]; dp=[arb(0),arb(1)]
    for l in range(1,L): p.append(((2*l+1)*c*p[l]-l*p[l-1])/(l+1)); dp.append(dp[l-1]+(2*l+1)*p[l])
    # P'' from Legendre ODE: sin^2 P'' = 2 c P' - l(l+1) P  ->  d_thth P = sin^2 P'' - c P' = c P' - l(l+1) P
    return p,[-sn*dp[l] for l in range(L+1)],[c*dp[l]-l*(l+1)*p[l] for l in range(L+1)]
def verify(path,umax=None,h=0.01,uparts=(0,1),verbose=True):
    c,s,b,T,H0=load(path); H0f=arb(fmpq(H0.numerator,H0.denominator)); L=max(T); t0=time.time(); pi=float(arb.pi())
    U=float(c.get('U',7.0)); ncell=0; mn=1e9
    # bounds |d^2 H| over a u-strip: |P_l|<=1, |P_l'|<=l, |P_l''|<=l^2 in theta (Bernstein); radial derivatives enclosed on the strip
    ucut=[U*i/uparts[1] for i in range(uparts[1]+1)]; u=ucut[uparts[0]]; uend=ucut[uparts[0]+1]; stack=[]
    while u<uend:
        stack=[(u,min(u+h,uend))]; u=min(u+h,uend)
        while stack:
            lo,hi=stack.pop(); a=(hi-lo)/2*(1+1e-12)+1e-15; um=(lo+hi)/2; R0=radial(T,arb(um)); RB=radial(T,ball(lo,hi)); ub=ball(lo,hi)
            Bu=float(sum((abs(RB[l][2]) for l in T),arb(0)).upper()); Bx=float(sum((l*abs(RB[l][1]) for l in T),arb(0)).upper()); Bt=float(sum((l*l*abs(RB[l][0]) for l in T),arb(0)).upper())
            e=(s-1)/2; ch0=b*(e*um).cosh(); ch1=b*e*(e*um).sinh(); ch2=float((b*e*e*(e*ub).cosh()).upper())
            th=0.0; w=0.02; bad=False
            while th<pi+1e-9:
                tb=min(th+w,pi+1e-9); ok=False
                if tb*tb+hi*hi<1e-2:              # near the singularity: G1>=1/sqrt(2(cosh u - cos th)) > beta cosh + H(0)
                    q=2*(arb(hi).cosh()-arb(tb).cos())
                    if 1/q.sqrt()-b*(e*hi).cosh()-H0f>0: ok=True; val=1.0
                if not ok and lo*lo+th*th>1e-4:
                    tm=(th+tb)/2; bt=(tb-th)/2*(1+1e-12)+1e-15; g0=G1(s,arb(um),arb(tm)); gb=G1(s,ub,ball(th,tb)); p,p1,_=leg(L,arb(tm))
                    H=sum((R0[l][0]*p[l] for l in T),arb(0)); Hu=sum((R0[l][1]*p[l] for l in T),arb(0)); Ht=sum((R0[l][0]*p1[l] for l in T),arb(0))
                    D=g0[0]-ch0-H; Du=abs(g0[1]-ch1-Hu); Dt=abs(g0[2]-Ht)
                    low=lambda z:min(0.0,float(z.lower()))
                    quad=a*a*(ch2+Bu-low(gb[3]))+2*a*bt*(Bx+float(abs(gb[4]).upper()))+bt*bt*(Bt-low(gb[5]))
                    val=float((D-Du*a-Dt*bt).lower())-0.5*quad*(1+1e-12); ok=val>=0; ncell+=1
                if ok: mn=min(mn,val); th=tb; w=min(w*1.6,0.12)
                else:
                    w*=0.5
                    if w<(hi-lo)*0.5 or w<2e-5: bad=True; break
            if bad:
                if hi-lo<2e-5: print("FAIL at",lo,hi,th,val); return False
                m=(lo+hi)/2; stack+= [(m,hi),(lo,m)]
    if uparts[0]==uparts[1]-1:                    # tail u>=U : sqrt(2(cosh u - cos th)) <= 2cosh(u/2)
        x=(-arb(U)).exp(); lead=1/(1+x)-b-b*(((s-1)*(-U)).exp()); g=min(float((t[1]).lower()) for l in T for t in T[l])
        # G1-beta cosh >= (1/2)e^{(s-1)u/2} lead(U) (increasing in u), H <= H0 exp(-g u^2)
        ok=lead>0 and (((s-1)*U/2).exp()*lead/2-H0f*(-(arb(U)**2*g)).exp())>0; print("tail u>=U:",bool(ok)); 
        if not ok: return False
    print(f"part {uparts}: PASS cells={ncell} min lower bound={mn:.3e} t={time.time()-t0:.0f}s",flush=True); return True
if __name__=="__main__":
    i,n=int(sys.argv[2]),int(sys.argv[3]); sys.exit(0 if verify(sys.argv[1],uparts=(i,n),h=float(sys.argv[4]) if len(sys.argv)>4 else 0.01) else 1)
