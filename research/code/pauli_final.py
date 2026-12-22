# Rigorous table (Arb, outward rounding). N is excluded if beta (N-1) - H0 > Z (1 + Lambda_s N^{-2/3-1/p}), p = s-1,
# Lambda_s = (p/(p-1)) ((p-1) S_s)^{1/p} * C_p^{-1/p} * sqrt5 (2R/(9pi^2))^{1/3}, R = 1.456, S_s = proven upper bound.
import json,csv
from flint import arb,ctx
from ion_final_table import q,Cp,old
from fractions import Fraction as Fr
ctx.prec=120
SP={}
for l in list(open('../results/S_proven.jsonl'))+list(open('../results/S_225.txt')):
    if l.startswith('{'): d=json.loads(l); SP[float(d['s'])]=d['S_upper']
KAW=[6,7,8,10,11,12,13,15,16,17,18,19,21,22,23,26,27,28,29,30,32,33,34,35,36,37,39,40,41,42,43,44,46,47,48,49,50,52,53,54,55,56,57,58,60,61,62,63,64,65,66,68,69,70,71,72,73,75,76,77,78,79,80,81,83,84,85,86,87,88,89,91,92,93,94,95,96,97,99,100,101,102,103,104,105,107,108,109,110,111,112,113,115,116,117,118,119,120,121,122,124,125,126,127,128,129,130,132,133,134,135,136,137,138,139]
assert len(KAW)==115
def row(name,R=q('1.456')):
    c=json.load(open(f'../cert/{name}.json')); s=q(c['s']); p=s-1; S=arb(SP[float(c['s'])]*(1+1e-12)); Lam=(p/(p-1))*((p-1)*S)**(1/p)*Cp(p)**(-1/p)*arb(5).sqrt()*(2*R/(9*arb.pi()**2))**(arb(1)/3)
    return name,c['s'],q(c['beta']),q(sum(Fr(t[3]) for t in c['terms'])),Lam,-arb(2)/3-1/p
def nmax(Z,r):
    _,_,b,h,L,e=r; N=Z
    while not (b*N-h>Z*(1+L*arb(N+1)**e)): N+=1
    return N
if __name__=="__main__":
    rows=[row(f'P{i}') for i in range(1,15)]+[row('C8'),row('C9')]
    out=[]; use={}
    for Z in range(4,119):
        n,k=min((nmax(Z,r),r[0]) for r in rows); out.append((Z,old(Z),KAW[Z-4],n,k)); use[k]=use.get(k,0)+1
    w=csv.writer(open('../results/table_pauli.csv','w')); w.writerow(['Z','HPS/Nam/Lieb best','Kawane 2026','new','certificate'])
    for Z,o,k,n,c in out: w.writerow([Z,min(o.values()),k,n,c])
    print('better than Kawane:',sum(n<k for _,_,k,n,_ in out),' tie:',[Z for Z,_,k,n,_ in out if n==k],' worse:',[Z for Z,_,k,n,_ in out if n>k]); print('electrons saved vs Kawane for Z>=19:',sum(k-n for Z,_,k,n,_ in out if Z>=19)); print({Z:n for Z,_,k,n,_ in out if Z in (4,6,10,18,19,26,36,47,54,79,86,92,118)}); print(use)
    for r in rows:
        if r[0] in ('P7','C8','C9','P14'):
            # N <= Z/beta + 1 + H0/beta + Lam/beta * Z N^e, N >= Z/beta  => Z N^e <= beta^{-e} Z^{1+e}
            print(r[0],'s',r[1],f"N <= {float((1/r[2]).upper()):.5f} Z + {float((1+r[3]/r[2]).upper()):.4f} + {float((r[4]/r[2]*r[2]**(-r[5])).upper()):.4f} Z^({float((1+r[5]).mid()):.4f})")
