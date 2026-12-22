# Claim: N_c(Z) < 1.0774 Z + 7.59 for every nuclear charge Z > 0, and a new element table (22 Dec 2026)

Status: ACCEPT WITH FIXES (fresh referee, 22 Dec 2026, claims/2026-12-22-pauli-kinetic.REFEREE.md; fixes applied). Builds on Theorem 1 of claims/2026-12-22-excess-charge.md (refereed). Not published, not peer reviewed.

## Setting and best known (read first-hand 22 Dec 2026)
Atomic H_{N,Z}, N spin-1/2 electrons, fixed nucleus; N_c(Z) = max{N : E_N < E_{N-1}}. Lieb 1984; Nam 2012; Hundertmark-Pattakos-Schulz 2025 (HPS);
Kawane, Zenodo 24988799, 9 Dec 2026 (1.08667 Z + 3.3475 Z^{1/3} + 0.056 and a table Z = 4..118; not peer reviewed, not checked by us);
FormalChem PR 35 (hukq16, merged 11 Dec 2026): N_c < (2500/2297) Z + 3.91 Z^{1/3} for Z >= 4, weaker than ours at every element (not checked by us);
OpenAI, 24 Sep 2026: N_c <= Z + C, no value for C (not checked by us). Our claim concerns explicit constants.

## Lemma (Pauli bound for the weighted kinetic energy)
Let s > 2, p = s-1, A_s = (1/2) Re |x|^s(-Delta) on L^2(R^3; C^2), and 0 <= gamma <= 1 with M = Tr |x|^p gamma finite. Then for all mu > 0
    Tr A_s gamma >= - S_s mu^{-(s-2)} - mu M,   hence   Tr A_s gamma >= -(p/(p-1)) ((p-1) S_s)^{1/p} M^{(p-1)/p},
where S_s is the sum of the absolute values of the negative eigenvalues of A_s + |x|^p (spin and angular multiplicity included). It does not depend on Tr gamma.
Proof. Variational principle for 0 <= gamma <= 1 applied to A_s + mu|x|^p; scaling x -> x/mu gives A_s -> mu^{-(s-2)}A_s and mu|x|^p -> mu^{-(s-2)}|x|^p; optimise mu.
Write f = |x|^{-s/2} g, g = r^{-1/2} h(u) Y_lm, u = log r:
    <f,A_s f> = (1/2) int |h'|^2 + a_l |h|^2 du, a_l = (l+1/2)^2 - s^2/4;  int |x|^p|f|^2 = int e^u|h|^2 du;  int |f|^2 = int e^{-(s-2)u}|h|^2 du.
Only l + 1/2 < s/2 contributes (l = 0 for s <= 3; l = 0, 1 for 3 < s <= 5). By Sylvester's law S_s = sum_l 2(2l+1) int_0^inf N_l(t)dt with N_l(t) the number of
negative eigenvalues of -(1/2)d^2/du^2 + a_l/2 + e^u + t e^{-(s-2)u}; finite for s > 2.
For t > 0 this potential grows at both ends, so N_l(t) is finite, the form is bounded below and the essential spectrum of A_s + |x|^p lies in [0, inf).
Nam and HPS use Hardy for every electron: Tr A_s gamma >= -((s^2-1)/8) Tr|x|^{s-2}gamma, which grows with N. Kawane's paper (page 3, Z = 4..18) mentions a
"Riccati Pauli spectrum certification" without details, and Shelley-Yang-Tartakovsky (hexagon 2611.00325) and OpenAI (Lemma 3.2) use 0 <= gamma <= 1 elsewhere in their
proofs. What we claim as new is the Lemma itself, not the use of the Pauli principle in this problem.

Proven upper bounds S_s (code/pauli_rig.py S 1.03, i.e. t-grid ratio 1.03; the default 1.06 gives slightly larger values; Arb: Neumann bracketing, piecewise constant lower potential, exact node count, upper Riemann sum in t; results/S_proven.jsonl, S_225.txt):
s 2.25 .53761 | 2.35 .38709 | 2.5 .28216 | 2.6 .25013 | 2.75 .21749 | 2.85 .20538 | 2.9 .20260 | 3 .19913 | 3.2 .21127 | 3.25 .21126 | 3.4 .23721 | 3.5 .25354 | 4 .47319 | 4.9 2.54361
Independent numerics (the referee's spectral and shooting values): s = 3 .1948808, 3.5 .244005, 4 .4464006, 4.9 2.3555885. Our finite differences (code/pauli_S.py) give .19488, .24400, .44638, 2.35468; the last two are slightly low (discretisation error). All 14 proven bounds lie 1.9 to 8.0% above the referee's values.

## Theorem
Benguria-Lieb-Nam step (parent claim) with the one-body density matrix gamma (0 <= gamma <= 1, Tr gamma = N, M = int|x|^p rho):
    ( beta (N-1) - H0 - Z ) M + Tr A_s gamma <= 0.
Here Tr A_s gamma is the sum of n_j <phi_j, A_s phi_j> over the natural orbitals, finite because psi and its gradient decay exponentially. N = 1 is trivial.
Constants: C_p = (int f^{5/3})^{p/2} int |x|^p f / (int f)^{1+5p/6} at f = (1-|x|^p)_+^{3/2}; kappa = sqrt5 (2R/(9 pi^2))^{1/3}; R = 1.456 is the Lieb-Thirring ratio of
Frank, Hundertmark, Jex and Nam (arXiv 1808.09017).
With (M/N)^{-1/p} <= kappa C_p^{-1/p} Z N^{-2/3} (parent claim) and the Lemma:
    beta (N-1) - H0 <= Z (1 + Lambda_s N^{-2/3-1/p}),   Lambda_s = (p/(p-1)) ((p-1)S_s)^{1/p} C_p^{-1/p} sqrt5 (2R/(9pi^2))^{1/3}.
Since either N < Z/beta or N^{-1} <= beta/Z, certificate C8 (s = 4, beta = .92817, exponent exactly -1) gives for all Z > 0
    N_c(Z) < 1.0774 Z + 7.59        (1.07739 Z + 5.3322 + 2.2488),
C9 (s = 4.9): N_c < 1.0654 Z + 9.62 + 3.36 Z^{1/13}.
The closed form alone is weaker than Lieb below Z = 7.15, HPS below 9.76, Kawane's closed form below 10.95 and FormalChem below 12.32, and beats Kawane's table at 75
elements; the table below uses the best certificate for each Z.
Element table results/table_pauli.csv (code/pauli_final.py, Arb, rounded outward), certificates P1..P14, C8, C9 (cert/, each proved on the full domain by both programs, cut-off u = 12):
against Kawane's table: better at the 100 elements Z = 19..118 (338 electrons in total), equal at Z = 7, 11, 12, 16, 17, 18, worse at Z = 4, 5, 6, 8, 9, 10, 13, 14, 15.
Examples (HPS / Kawane / new): Fe 40/34/32, Xe 75/66/64, Au 105/95/91, U 120/110/105, Og 151/139/134.

## Checks done
- code/pauli_test.py: Tr A_s gamma on hydrogenic closed shells (1s2; n<=2; n<=3) and s-only configurations, s = 2.5, 3, 3.5, 4.9: 16/16 above the bound.
- Theorem 1 attacks: see the parent referee report. Direct minimisation (code/dir2.py) for s = 3: N = 90: 77.801, 140: 123.122 (lower bounds of the certificates are below).

## Prior art for the Lemma (referee, 22 Dec): web, arXiv, Zenodo, openai/math, physics-commons, hexagon (via web search only): no source states it; no explicit bound better than
the table for Z = 19..118 and none of the form a Z + b with a <= 1.0774 was found.
Not checked: the proofs of Kawane, FormalChem and OpenAI; the source of 1.456; a second rigorous interval program for S_s.
1abc0489f82f5a4e P1.json 59b213af02ae6332 P10.json 7384c5ec000fb3f2 P11.json 8dde66132ef109f4 P12.json 1ab1239f4fed62d0 P13.json 901441492fa595f6 P14.json cd21ed0fec888ebf P2.json 49e0066ea46fa741 P3.json e34baab42eea458f P4.json 3afc36bdaaadcc35 P5.json f2cfe982e55f127f P6.json 1d2ea34d1daea72e P7.json 2443ea6e7cb780e8 P8.json 44c80944b6258e29 P9.json 8079ebf37bab27c1 C8.json 309ae0f79a509d2e C9.json 