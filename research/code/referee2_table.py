# referee's own table. C_p by quadrature, S_s from MY sinc values (S_true) and from the claim's proven bounds, Kawane's Table 3 typed from the PDF as (Z,Lieb,Nam,HPS,Cert)
import numpy as np, json, csv, math, sys
from fractions import Fraction as Fr
from mpmath import mp, mpf, quad, sqrt, pi, linspace
mp.dps=30
raw="""4 8 8 8 6|34 68 51 50 43|5 10 10 10 7|35 70 52 51 44|6 12 12 12 8|36 72 53 53 46|7 14 14 14 10|37 74 55 54 47|8 16 15 15 11|38 76 56 55 48|9 18 17 17 12|39 78 57 56 49|10 20 18 18 13|40 80 59 58 50|11 22 20 19 15|41 82 60 59 52|12 24 21 21 16|42 84 61 60 53|13 26 22 22 17|43 86 62 61 54|14 28 24 24 18|44 88 64 63 55|15 30 25 25 19|45 90 65 64 56|16 32 27 26 21|46 92 66 65 57|17 34 28 28 22|47 94 68 66 58|18 36 29 29 23|48 96 69 67 60|19 38 31 30 26|49 98 70 69 61|20 40 32 32 27|50 100 72 70 62|21 42 33 33 28|51 102 73 71 63|22 44 35 34 29|52 104 74 72 64|23 46 36 36 30|53 106 75 73 65|24 48 37 37 32|54 108 77 75 66|25 50 39 38 33|55 110 78 76 68|26 52 40 40 34|56 112 79 77 69|27 54 41 41 35|57 114 81 78 70|28 56 43 42 36|58 116 82 80 71|29 58 44 44 37|59 118 83 81 72|30 60 45 45 39|60 120 84 82 73|31 62 47 46 40|61 122 86 83 75|32 64 48 48 41|62 124 87 84 76|33 66 49 49 42|63 126 88 86 77|64 128 90 87 78|92 184 125 120 110|65 130 91 88 79|93 186 127 121 111|66 132 92 89 80|94 188 128 122 112|67 134 93 90 81|95 190 129 124 113|68 136 95 92 83|96 192 130 125 115|69 138 96 93 84|97 194 132 126 116|70 140 97 94 85|98 196 133 127 117|71 142 99 95 86|99 198 134 128 118|72 144 100 96 87|100 200 135 130 119|73 146 101 98 88|101 202 137 131 120|74 148 102 99 89|102 204 138 132 121|75 150 104 100 91|103 206 139 133 122|76 152 105 101 92|104 208 140 134 124|77 154 106 102 93|105 210 142 135 125|78 156 107 103 94|106 212 143 137 126|79 158 109 105 95|107 214 144 138 127|80 160 110 106 96|108 216 146 139 128|81 162 111 107 97|109 218 147 140 129|82 164 113 108 99|110 220 148 141 130|83 166 114 109 100|111 222 149 142 132|84 168 115 111 101|112 224 151 144 133|85 170 116 112 102|113 226 152 145 134|86 172 118 113 103|114 228 153 146 135|87 174 119 114 104|115 230 154 147 136|88 176 120 115 105|116 232 156 148 137|89 178 121 117 107|117 234 157 149 138|90 180 123 118 108|118 236 158 151 139|91 182 124 119 109"""
K={int(a[0]):tuple(map(int,a[1:])) for a in (x.split() for x in raw.split('|'))}; assert sorted(K)==list(range(4,119)) and all(v[0]==2*z for z,v in K.items())
SP=[json.loads(l) for f in ('S_proven.jsonl','S_225.txt') for l in open('results/'+f) if l.startswith('{')]
Sb={Fr(d['s']):Fr(repr(d['S_upper'])) for d in SP}
def Cp(p):
    f=lambda r:(1-r**p)**mpf(1.5); G=lambda g:4*pi*quad(g,[0,.5,.9,1])
    a=G(lambda r:r*r*f(r)); b=G(lambda r:r**(2+p)*f(r)); c=G(lambda r:r*r*(1-r**p)**mpf(2.5)); return c**(p/2)*b/a**(1+5*p/6)
rows=[]
for n in ['P%d'%i for i in range(1,15)]+['C8','C9']:
    c=json.load(open(f'cert/{n}.json')); s=Fr(c['s']); p=mpf(s.numerator)/s.denominator-1; b=Fr(c['beta']); H=sum(Fr(t[3]) for t in c['terms']); Sx=Sb[s]; S=mpf(Sx.numerator)/Sx.denominator
    kap=sqrt(5)*(2*mpf('1.456')/(9*pi**2))**(mpf(1)/3); L=(p/(p-1))*((p-1)*S)**(1/p)*Cp(p)**(-1/p)*kap
    rows.append((n,s,mpf(b.numerator)/b.denominator,mpf(H.numerator)/H.denominator,L,p))
def excl(Z,N,r): n,s,b,H,L,p=r; return b*(N-1)-H-Z*(1+L*mpf(N)**(-mpf(2)/3-1/p))
new={}; use={}; tight=(9,)
for Z in range(4,119):
    best=None
    for r in rows:
        N=2
        while excl(Z,N,r)<=0: N+=1
        # monotone in N: every larger N is excluded as well
        if best is None or N-1<best[0]: best=(N-1,r[0],float(excl(Z,N,r)/Z))
    new[Z]=best; use[best[1]]=use.get(best[1],0)+1; tight=min(tight,(best[2],Z,best[0],best[1]))
csvr={int(r[0]):r for r in list(csv.reader(open('results/table_pauli.csv')))[1:]}
print('mismatch with table_pauli.csv (new):',[z for z in new if new[z][0]!=int(csvr[z][3])],' Kawane col:',[z for z in K if K[z][3]!=int(csvr[z][2])],' HPS col:',[z for z in K if K[z][2]!=int(csvr[z][1])])
B=[z for z in K if new[z][0]<K[z][3]]; T=[z for z in K if new[z][0]==K[z][3]]; W=[z for z in K if new[z][0]>K[z][3]]
print('better',len(B),B[0],B[-1],'tie',T,'worse',W,'saved',sum(K[z][3]-new[z][0] for z in B),'use',use)
print({z:(K[z][2],K[z][3],new[z][0]) for z in (26,54,79,92,118)}, 'tightest relative margin',tight)
for r in rows:
    if r[0] in('C8','C9'):
        n,s,b,H,L,p=r; e=mpf(1)/3-1/p; print(n,'1/b',mp.nstr(1/b,9),'1+H/b',mp.nstr(1+H/b,8),'Lam',mp.nstr(L,8),'coef Lam*b^(-e)',mp.nstr(L*b**(-e),8),'expo',mp.nstr(e,8), 'C_p^(-1/p)',mp.nstr(Cp(p)**(-1/p),8))
# where do the closed forms cross?
c8=lambda Z:1.0774*Z+7.59; ka=lambda Z:4000/3681*Z+3.3475*Z**(1/3)+0.056; hp=lambda Z:min(1.1185*Z+3.90*Z**(1/3)+.0134+.184*Z**(-1/3)+.0196*Z**(-2/3),(1+2**.5)/2*Z+2.96*Z**(1/3)); c9=lambda Z:1.0654*Z+9.62+3.36*Z**.077; pa=lambda Z:1.0654*Z+4.38*Z**(1/3)+9.62; li=lambda Z:2*Z+1
import itertools
def firstbelow(f,g): 
    z=[x/100 for x in range(1,200000)]; w=[x for x in z if f(x)<g(x)]; return (w[0],w[-1]) if w else None
print('C8<Kawane closed from',firstbelow(c8,ka),'C8<HPS',firstbelow(c8,hp),'C8<Lieb',firstbelow(c8,li),'C9 form<C8 form',firstbelow(c9,c8),'C9 form<parent',firstbelow(c9,pa))
print('Z=118 closed C8',c8(118),'closed Kaw',ka(118),'HPS',hp(118)); 
fl=lambda x: math.ceil(x)-1
print('closed C8 vs Kawane table: better at',[z for z in K if fl(c8(z))<K[z][3]][:1],len([z for z in K if fl(c8(z))<K[z][3]]))
