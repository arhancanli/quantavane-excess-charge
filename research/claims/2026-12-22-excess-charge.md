# Claim: a nucleus of charge Z binds fewer than 1.0654 Z + 4.38 Z^{1/3} + 9.62 electrons (22 Dec 2026)

Status: ACCEPT WITH FIXES (fresh referee, 22 Dec 2026, claims/2026-12-22-excess-charge.REFEREE.md; third checker code/referee_check.py). NOT PUBLISHED. Two separately written interval programs prove the pointwise inequality (P) for all nine
certificates; red controls fail. Not peer reviewed. Prior art read first-hand 22 Dec 2026 (below).

## Setting
H_{N,Z} = sum_i (-Delta_i/2 - Z/|x_i|) + sum_{i<j} 1/|x_i-x_j| on antisymmetric functions of N spin-1/2 electrons, Z > 0 real,
nucleus fixed. E_N = inf spec. N_c(Z) = max{N : E_N < E_{N-1}}.

Published bounds: Lieb 1984 N_c < 2Z+1; Nam 2012 (arXiv 1009.2367) N_c < 1.22 Z + 3 Z^{1/3}; Hundertmark-Pattakos-Schulz 2025
(arXiv 2504.18487, "HPS") N_c < (1+sqrt2)/2 Z + 2.96 Z^{1/3} for Z >= 2 and N_c < 1.1185 Z + 3.90 Z^{1/3} + 0.0134 + 0.184 Z^{-1/3} + 0.0196 Z^{-2/3} for Z >= 4.
**Best known for the elements: R. R. Kawane, Zenodo 10.5281/zenodo.24988799, 9 Dec 2026 (not peer reviewed; proofs not checked by us):
N_c < (4000/3681) Z + 3.3475 Z^{1/3} + 0.056 for integer Z >= 4, slope 1.08667, and a table for Z = 4..118 that beats ours at 112 elements and ties at
Z = 19, 20, 24 (C 8, U 110, Og 139). Our element values are therefore NOT records and must never be called so.**
OpenAI, "Uniform excess charge for Coulomb molecules and the outer radius of neutral atoms", 24 Sep 2026: claims N_c <= Z + C with no value for C (proof not
checked by us). If right, every slope above 1 loses for large enough Z, at an unstated threshold; our claim is about explicit constants only.
(As Z -> infinity, N_c/Z -> 1 is known: Lieb-Sigal-Simon-Thirring 1988; N_c <= Z + O(Z^{5/7}): Fefferman-Seco, Seco-Sigal-Solovej 1990.
Those give no explicit constants. The claim is about explicit bounds valid for all Z.)

## Theorem 1 (N points in R^3)
Let (s, beta, H0) be a row of the table, where H0 = sum of the certificate's coefficients. For all N >= 2 and all distinct
x_1..x_N in R^3 \ {0}:
    sum_{i<j} (|x_i|^s + |x_j|^s)/|x_i - x_j|  >=  ( beta (N-1) - H0 ) sum_i |x_i|^{s-1}.

| cert | s | beta | 1/beta | H0 |
|---|---|---|---|---|
| C1 | 2 | 0.82337 | 1.21453 | 0.87714 |
| C2 | 2 | 0.83083 | 1.20362 | 1.00530 |
| C3 | 2 | 0.84575 | 1.18239 | 1.42169 |
| C4 | 2 | 0.85384 | 1.17118 | 1.89001 |
| C5 | 2.25 | 0.87039 | 1.14892 | 2.01592 |
| C6 | 2.5 | 0.88380 | 1.13148 | 2.22022 |
| C7 | 3 | 0.90194 | 1.10873 | 2.56551 |
| C8 | 4 | 0.92817 | 1.07739 | 4.02104 |
| C9 | 4.9 | 0.93868 | 1.06533 | 8.08697 |

## Theorem 2 (atoms)
If E_N < E_{N-1} then for each row  beta (N-1) - H0 <= Z (1 + A_s N^{-2/3}),
    A_s = (s^2-1)/8 * C_{s-1}^{-1/(s-1)} * sqrt5 * (2R/(9 pi^2))^{1/3},  R = 1.456 (kinetic Lieb-Thirring ratio, Frank-Hundertmark-Jex-Nam).
In particular (C9, A = 4.28214): N_c(Z) < 1.0654 Z + 4.38 Z^{1/3} + 9.62 for all Z > 0. This closed form beats HPS only from Z about 237 and
Kawane only from Z about 923 (at Z = 118: 156, HPS 151, Kawane 139).
For integer Z the best row gives results/table_elements.csv: better than HPS 2025 for every Z = 4..118, NOT better than Kawane 2026 for any of them.
For integer Z = 119..20000 the best row beats Kawane's closed form (referee's computation; Z = 150: 178 vs 180, Z = 1000: 1111 vs 1120). Z = 2, 3 are settled more sharply elsewhere
(arXiv 2611.19370; Shelley-Yang-Tartakovsky 2026) and nothing is claimed there.

## Proof of Theorem 1
1. Put u = log|x|-log|y|, th = angle between x and y, m(x) = |x|^{(s-1)/2}. Since |x-y|^2 = |x||y| (2cosh u - 2cos th),
   (|x|^s+|y|^s)/(2|x-y|) = m(x)m(y) K(u,th),  K = cosh(su/2)/sqrt(2(cosh u - cos th)),
   (|x|^{s-1}+|y|^{s-1})/2 = m(x)m(y) cosh((s-1)u/2).
2. H(u,th) = sum_j c_j P_{l_j}(cos th) cos(k_j u) exp(-u^2/(2 g_j^2)) with c_j >= 0 is a positive definite kernel on R x S^2: P_l(x.y) is positive
   definite on S^2 (addition theorem); cos(ku)exp(-u^2/2g^2) has the nonnegative Fourier transform "two Gaussians centred at +-k";
   products (Schur) and nonnegative sums of positive definite kernels are positive definite. H(0,0) = sum c_j = H0.
3. (P): K(u,th) - beta cosh((s-1)u/2) >= H(u,th) for all u in R, th in [0,pi], (u,th) != (0,0). Checked by program (even in u).
4. sum_{i != j} m_i m_j [K - beta cosh((s-1)u/2)] >= sum_{i != j} m_i m_j H = sum_{i,j} m_i m_j H - H0 sum_i m_i^2 >= -H0 sum_i |x_i|^{s-1}.
   The left side is sum_{i<j}(|x_i|^s+|x_j|^s)/|x_i-x_j| - beta (N-1) sum_i |x_i|^{s-1}. QED

## Proof of Theorem 2
Benguria-Lieb-Nam argument as in HPS Sec. 3 (valid for every s > 0). psi = ground state for E_N < E_{N-1}; it decays exponentially.
0 = Re<|x_k|^s psi,(H_N - E_N)psi>, drop H_{N-1}^{(k)} - E_N >= 0, sum over k, rho = density, M = int |x|^{s-1} rho:
    sum_k (1/2) Re<|x_k|^s psi, -Delta_k psi> - Z M + < sum_{i<j} (|x_i|^s+|x_j|^s)/|x_i-x_j| >  <= 0.
- IMS + Hardy: Re<|x|^s f, -Delta f> >= -((s^2-1)/4) int |x|^{s-2}|f|^2. So beta(N-1) - H0 <= Z + ((s^2-1)/8) int|x|^{s-2}rho / M.
- Hoelder (s >= 2, int rho = N): int |x|^{s-2} rho / M <= (M/N)^{-1/(s-1)}.
- With p = s-1: (int rho^{5/3})^{p/2} int |x|^p rho >= C_p N^{1+5p/6}, equality at (1-|x|^p)_+^{3/2} (Lieb 1976; strictly convex problem, Euler-Lagrange), any p > 0.
- Lieb-Thirring + virial + -E_N <= (3/2)^{1/3} Z^2 N^{1/3}: int rho^{5/3} <= 2^{5/3}(3/2)^{1/3} Z^2 N^{1/3}/K, K = (3/5)(6 pi^2/R)^{2/3}.
Together (M/N)^{-1/p} <= C_p^{-1/p} sqrt5 (2R/(9pi^2))^{1/3} Z N^{-2/3}. My values reproduce HPS: C_1^{-1} = 2.3413, C_2^{-1/2} = 2.2154, A_2 = 0.6283, A_3 = 1.5854.
Closed form: either N <= Z/beta, or Z N^{-2/3} <= beta^{2/3} Z^{1/3}; so N <= Z/beta + A beta^{-1/3} Z^{1/3} + 1 + H0/beta.

## What is new against HPS
- They compare discrete to continuous charge by smearing (cost ~ Z^{1/3}); step 4 handles the points directly (cost a constant H0/beta).
- They bound the radial problem pair by pair (constant b(s) = max (1+t^{s-1})/(1+t^s)) and need s <= 3, because the l = 1 part of K stops being
  positive definite there. A positive-definite-plus-nonnegative split (a linear program on the cylinder R x S^2) works for any s; the best s in our search is 4.9.
- At s = 4 and s = 4.9 the constants 1.07739 and 1.06533 are below b(4) = 1.08303 and b(4.9) = 1.06544

## Programs (all in research/chem-constants/code, certificates in ../cert, exact decimals)
- Search (not part of the proof): ion_ck.py (row/column generation, HiGHS).
- A: ion_verify_arb.py CERT i n  (Arb balls, second-order Taylor cells, theta variable).  B: ion_verify_iv.py CERT i n  (float64 intervals with outward
  inflation, Clenshaw, first-order cells, quadtree). B relies on numpy's sin/cos/exp/cosh being within the stated ulp allowances; A does not.
- Red controls: beta + 0.001 on C9 and C4: A and B both report FAIL (C9 near (0, 0.45..0.47), C4 near (0, 0.74)).
- Direct attack (referee, own L-BFGS, N = 2..100): no violation; smallest excess C1 0.0099 (N = 10), C4 0.092, C6 0.086, C7 0.079 (N = 80), C8 0.445, C9 4.04 (N = 100); C2, C3, C5 not attacked.
- Table: ion_final_table.py (Arb, rounded outward).
