# Best N per element from the tuned certificates (grid-safe beta minus 2.5e-4) with the Pauli loss. S numerical *1.05 here; the proven S replaces it in the final table.
import pickle,glob,math
from pauli_S import S,Cp,loss
from pauli_table import KAW
Q=[]
for f in glob.glob('../results/tun_s*.pkl'):
    r=pickle.load(open(f,'rb')); Q.append((r['s'],r['beta_safe']-2.5e-4,r['H0'],f.split('tun_')[1][:-4]))
import json
from fractions import Fraction as Fr
for n in ('C8','C9'):
    c=json.load(open(f'../cert/{n}.json')); Q.append((float(c['s']),float(c['beta']),float(sum(Fr(t[3]) for t in c['terms'])),n))
SS={s:S(s)[0]*1.05 for s in {q[0] for q in Q}}; pre={(s,R):loss(s,1,R,SS[s]) for s in SS for R in (1.456,1.1547005384)}
def nmax(Z,q,R):
    s,b,h,_=q; N=max(2,Z)
    while b*N-h<=Z*(1+pre[s,R]*(N+1)**(-1/(s-1)-2/3)): N+=1
    return N
if __name__=="__main__":
    use={}; out=[]
    for Z in sorted(KAW):
        a=min((nmax(Z,q,1.456),q[3]) for q in Q); b=min((nmax(Z,q,1.1547005384),q[3]) for q in Q); use[a[1]]=use.get(a[1],0)+1; out.append((Z,KAW[Z],a[0],b[0]))
    print('  '.join(f"{z}:{k}/{n}/{m}" for z,k,n,m in out)); print('Z:Kawane/ours(1.456)/ours(1.1547); better at',sum(n<k for z,k,n,m in out),'worse at',[z for z,k,n,m in out if n>k],'of',len(out)); print(use)
