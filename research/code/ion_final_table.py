# Rigorous table: largest N allowed by certificate c for integer Z:  beta (N-1) - H0 <= Z (1 + A_s N^{-2/3}).
# A_s = (s^2-1)/8 * C_{s-1}^{-1/(s-1)} * sqrt5 * (2R/(9 pi^2))^{1/3}, evaluated in Arb and rounded up. R = 1.456 (published, Frank-Hundertmark-Jex-Nam).
import json,glob,sys,csv
from fractions import Fraction as Fr
from flint import arb,fmpq,ctx
ctx.prec=120
def q(x): f=Fr(str(x)); return arb(fmpq(f.numerator,f.denominator))
def Cp(p):                                 # closed form with Gamma functions for f=(1-r^p)^{3/2}: int = 4 pi/p B(a,b)
    B=lambda a,b:a.gamma()*b.gamma()/(a+b).gamma(); fp=4*arb.pi()/p; h=q('2.5')
    a=fp*B(3/p,h); b=fp*B(3/p+1,h); c=fp*B(3/p,q('3.5')); return c**(p/2)*b/a**(1+5*p/6)
def A(s,R): s=q(s); p=s-1; return (s*s-1)/8*Cp(p)**(-1/p)*arb(5).sqrt()*(2*R/(9*arb.pi()**2))**(arb(1)/3)
cert=[json.load(open(f'../cert/C{i}.json')) for i in range(1,10)]
def table(R,Zs):
    D=[(f"C{i+1}",c['s'],q(c['beta']),q(sum(Fr(t[3]) for t in c['terms'])),A(c['s'],R)) for i,c in enumerate(cert)]; out=[]
    for Z in Zs:
        best=None
        for n,s,b,h,a in D:
            N=Z                            # everything up to N=Z is allowed; the left side minus right side increases with N
            while not (b*N-h>Z*(1+a*(arb(N+1)**(-arb(2)/3)))): N+=1
            if best is None or N<best[0]: best=(N,n,s)
        out.append(best)
    return out,D
def old(Z):
    z=arb(Z); f=lambda x:int(float(x.upper())//1); t=z**(arb(1)/3)
    o={'Lieb 1984':2*Z,'Nam 2012':f(q('1.22')*z+3*t),'HPS 2025 (s=2)':f((arb(2).sqrt()+1)/2*z+q('2.96')*t)}
    if Z>=4: o['HPS 2025 (s=3)']=f(q('1.1185')*z+q('3.90')*t+q('.0134')+q('.184')/t+q('.0196')/t**2)
    return o
if __name__=="__main__":
    Zs=list(range(1,119))+[150,200,500,1000,10000,100000]; T,D=table(q('1.456'),Zs); T2,_=table(2/arb(3).sqrt(),Zs)
    for d in D: print(d[0],'s',d[1],'beta',d[2].str(6),'H0',d[3].str(6),'A',d[4].str(8),' => N <= Z/beta + A beta^{-1/3} Z^{1/3} + 1 + H0/beta =',(1/d[2]).str(6),(d[4]*d[2]**(-arb(1)/3)).str(5),(1+d[3]/d[2]).str(5))
    w=csv.writer(open('../results/table_elements.csv','w')); w.writerow(['Z','previous_best_N','source','new_N_LT1.456','certificate','new_N_LT1.1547','gain'])
    g=[]
    for Z,a,b in zip(Zs,T,T2):
        o=old(Z); k=min(o,key=o.get); w.writerow([Z,o[k],k,a[0],a[1],b[0],o[k]-a[0]]); g.append((Z,o[k],a[0],b[0]))
    print('improved for all Z in 4..118:',all(n<p for Z,p,n,_ in g if 4<=Z<=118),' first Z improved:',min(Z for Z,p,n,_ in g if n<p)); print([x for x in g if x[0] in (1,2,3,4,5,6,8,10,18,26,36,54,79,86,92,118,1000,10000,100000)])
