import pickle,glob,numpy as np,re
from scipy.integrate import quad
from math import pi,sqrt,floor
def Cp(p):
    f=lambda r:(1-r**p)**1.5
    a,b,c=[4*pi*quad(g,0,1)[0] for g in (lambda r:r*r*f(r),lambda r:r**(2+p)*f(r),lambda r:r*r*f(r)**(5/3))]; return c**(p/2)*b/a**(1+5*p/6)
def A(s,R): return (s*s-1)/8*(Cp(s-1)**(-1/(s-1)))*sqrt(5)*(2*R/(9*pi**2))**(1/3)
fam=[]
for f in glob.glob('../results/ck_s*.pkl.best'):
    r=pickle.load(open(f,'rb')); fam.append((r['s'],r['beta_safe']-3e-4,r['H0'],f))
AA={(s,R):A(s,R) for s in {x[0] for x in fam} for R in (1.456,2/sqrt(3))}
def nmax(Z,s,b,h,R):                     # largest N with b(N-1)-h <= Z(1+A N^{-2/3})
    N=1
    while b*(N)-h<=Z*(1+AA[s,R]*(N+1)**(-2/3)): N+=1
    return N
def old(Z):
    o={'Lieb':int(np.ceil(2*Z+1)-1),'Nam':floor(1.22*Z+3*Z**(1/3)-1e-12),'HPS2':floor(1.20711*Z+2.96*Z**(1/3))}
    if Z>=4: o['HPS3']=floor(1.1185*Z+3.90*Z**(1/3)+.0134+.184*Z**(-1/3)+.0196*Z**(-2/3))
    return o
if __name__=="__main__":
    used={}
    for Z in list(range(1,13))+[15,18,20,26,30,36,40,47,50,54,60,70,79,80,86,92,100,110,118,150,200,500,1000,10000]:
        o=old(Z); bo=min(o.values()); row=[]
        for R in (1.456,2/sqrt(3)):
            q=min((nmax(Z,s,b,h,R),s,round(1/b,4),round(h,2),f) for s,b,h,f in fam); row.append(q)
        used[row[1][4]]=used.get(row[1][4],0)+1
        print(f"Z={Z:6d} previous best N<={bo:6d} ({min(o,key=o.get)})  ours N<={row[0][0]} [LT 1.456] / {row[1][0]} [LT 1.1547]  s={row[1][1]} {'IMPROVES by '+str(bo-row[0][0]) if row[0][0]<bo else ''}")
    print(used)
