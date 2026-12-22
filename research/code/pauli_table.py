import json,glob,sys
from fractions import Fraction as Fr
from pauli_S import S,Cp,loss
KAW={4:6,5:7,6:8,7:10,8:11,9:12,10:13,11:15,12:16,13:17,14:18,15:19,16:21,17:22,18:23,19:26,20:27,21:28,22:29,23:30,24:32,25:33,26:34,27:35,28:36,29:37,30:39,31:40,32:41,33:42,34:43,35:44,36:46,40:50,47:58,50:62,54:66,60:73,70:85,74:89,79:95,80:96,86:103,92:110,100:119,103:122,110:130,118:139}
Q=[]
for f in sorted(glob.glob('../cert/[CEP]*.json')):
    c=json.load(open(f)); s=float(c['s'])
    if s>2.05: Q.append((f.split('/')[-1][:-5],s,float(c['beta']),float(sum(Fr(t[3]) for t in c['terms'])),S(s)[0]*1.001))
pre={}
def L(s,N,S0,R):
    k=(s,R)
    if k not in pre: pre[k]=loss(s,1,R,S0)
    return pre[k]*N**(-1/(s-1)-2/3)
def nmax(Z,q,R):
    n,s,b,h,S0=q; N=max(2,Z)
    while b*N-h<=Z*(1+L(s,N+1,S0,R)): N+=1
    return N
if __name__=="__main__":
    w=0;tot=0
    for Z in sorted(KAW):
        r=[min((nmax(Z,q,R),q[0]) for q in Q) for R in (1.456,1.1547005384)]; k=KAW[Z]; tot+=1; w+=r[0][0]<k
        print(f"Z={Z:3d} Kawane {k:3d}  ours {r[0][0]:3d} [{r[0][1]}]  (LT 1.1547: {r[1][0]})  {'BETTER by '+str(k-r[0][0]) if r[0][0]<k else ('tie' if r[0][0]==k else 'worse')}")
    print('better in',w,'of',tot,'listed')
