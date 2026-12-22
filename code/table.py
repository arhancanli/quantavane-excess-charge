"""Largest N not excluded, for Z = 4..118, from the certificates. Arb ball arithmetic, rounded outward.
N is excluded if beta (N-1) - H0 > Z (1 + Lambda N^(-2/3-1/p)), p = s-1 (PROOF.md, Theorem 2)."""
import csv, json, os, sys
from fractions import Fraction as Fr
from flint import arb, ctx, fmpq
ctx.prec = 120
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
def q(x): f = Fr(str(x)); return arb(fmpq(f.numerator, f.denominator))
third = arb(1) / 3
def Cp(p):
    B = lambda a, b: a.gamma() * b.gamma() / (a + b).gamma(); w = 4 * arb.pi() / p; h = q('2.5')
    a, b, c = w * B(3 / p, h), w * B(3 / p + 1, h), w * B(3 / p, q('3.5')); return c ** (p / 2) * b / a ** (1 + 5 * p / 6)
S = {float(k): v for k, v in json.load(open(f'{D}/cert/pauli_constants.json')).items()}; names = [f'P{i}' for i in range(1, 15)] + ['C8', 'C9']; rows = []
for n in names:
    c = json.load(open(f'{D}/cert/{n}.json')); s = q(c['s']); p = s - 1; sp = arb(S[float(c['s'])] * (1 + 1e-12))
    lam = p / (p - 1) * ((p - 1) * sp) ** (1 / p) * Cp(p) ** (-1 / p) * arb(5).sqrt() * (2 * q('1.456') / (9 * arb.pi() ** 2)) ** third
    rows.append((n, c['s'], q(c['beta']), q(sum(Fr(t[3]) for t in c['terms'])), lam, -2 * third - 1 / p))
def nmax(Z, r):
    N = Z
    while not (r[2] * N - r[3] > Z * (1 + r[4] * arb(N + 1) ** r[5])): N += 1
    return N
def hps(Z):
    z = arb(Z); t = z ** third; f = lambda x: int(float(x.upper()) // 1)
    return min(2 * Z, f(q('1.22') * z + 3 * t), f((arb(2).sqrt() + 1) / 2 * z + q('2.96') * t), f(q('1.1185') * z + q('3.90') * t + q('.0134') + q('.184') / t + q('.0196') / t ** 2))
w = csv.writer(sys.stdout); w.writerow(['Z', 'best of Lieb 1984, Nam 2012, HPS 2025', 'this repository', 'certificate'])
for Z in range(4, 119):
    n, k = min((nmax(Z, r), r[0]) for r in rows); w.writerow([Z, hps(Z), n, k])
r = rows[names.index('C8')]
print('# all Z > 0: N_c <=', (1 / r[2]).str(8), 'Z +', (1 + r[3] / r[2] + r[4]).str(8), file=sys.stderr)
