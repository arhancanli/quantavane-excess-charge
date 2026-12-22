# Referee report: excess-charge claim (22 Dec 2026)

**Verdict: ACCEPT WITH FIXES.** Theorem 1 and Theorem 2 are correct, and all nine rows are proved by a third program written before I opened
the two verifiers. The per-element table is computed correctly but is **not** the best known: a preprint dated 9 Dec 2026, missing from the
claim, is better at 112 of the 115 elements and equal at the other 3. Fixes 1 to 3 are required before anything is published or counted.

## Required fixes
1. **Missing prior art, and it beats the table.** R. R. Kawane, "Rigorous Zero-Float Upper Bounds on Maximal Atomic Negative Ionization Across the
   Periodic Table (Z = 4 to 118)", Zenodo, 10.5281/zenodo.24988799, 9 Dec 2026. Read first-hand (6 pages). It states
   N_c < (4000/3681) Z + (1339/400) Z^{1/3} + 7/125 for integer Z >= 4 (slope 1.08667), and a table for Z = 4..118.
   Claim versus Kawane: Be 7/6, C 10/8, Ne 15/13, Xe 68/66, Au 97/95, U 112/110, Og 142/139. The claim is never better, ties at Z = 19, 20, 24,
   and is worse at 112 values (by 1 to 3; 183 electrons in total). His preprint is not peer reviewed, discloses AI assistance, and says its full box
   trees are not all archived. I did not verify its proofs; its constants for beta_s are consistent with my trial measures (item 4).
   Fix: cite it; delete "an improvement of the best explicit bound above for every Z = 4..118" or say "improves on HPS 2025, but not on Kawane 2026";
   never call the element values records.
2. **Second missing prior art.** OpenAI, "Uniform excess charge for Coulomb molecules and the outer radius of neutral atoms", 24 Sep 2026, Theorem 1.1:
   strict binding implies n <= Z + CM, so N_c <= Z + C for one nucleus with Z >= 1. C is not given a value. It is cited in the lab's own copy of
   arXiv 2611.19370 (helium.tex line 222). I did not check its proof. Fix: add it to the "Z -> infinity" paragraph. If it is right, every slope above 1
   loses for large enough Z, at a threshold nobody has stated, so the claim must say "explicit constants".
3. **The headline formula is weaker than published bounds for every element.** 1.0654 Z + 4.38 Z^{1/3} + 9.62 beats HPS only from Z about 237 and
   Kawane's closed form only from Z about 923. At Z = 118 it gives 156, HPS 151, Kawane 139. Fix: say so next to the headline.
4. **Published-bounds list is incomplete.** The table also uses the HPS bound for s = 2, N_c < (1+sqrt2)/2 Z + 2.96 Z^{1/3} (Z >= 2);
   it is the "previous best" at 17 values of Z. Add it to the text.
5. **Red control quoted is not for a table certificate** (it is a 16-component search certificate). Replace it with beta + 0.001 on C9 and C4
   (results/red_C9.json, red_C4.json, same terms as the certificates). I ran these; outputs in item 3.
6. **"Direct attack" sentence is about s = 4.4 and 4.6**, which are not in the table. Replace it with the values in item 4.
7. **"The best s is near 4.9"** is a finding of one truncated search, not a fact. Say "the best s in our search".
8. **Program A, `ball(lo,hi)`**: the radius slack (1e-12 relative) is smaller than the rounding of the midpoint for thin strips, so the ball can miss an
   endpoint by about 2e-16 (it did in 74,916 of 200,000 random strips of width 4e-5 to 1e-3 at u in [1,7]). Only the second-derivative enclosures use it,
   and the effect is far below the accepted margins, so no row is in doubt. Fix: add 1e-15 to the radius, as the code already does for `a` and `bt`.
9. **Small text items.** Quote A_2 = 0.62834 and A_3 = 1.58544 (0.6283 and 1.5854 are rounded down). State that N = 1 is trivial. Add the two-line
   C_p proof of item 1(c). Put SHA-256 of the certificates in the claim; the files I checked
   start C1 bd7e80b8, C2 f60492fa, C3 39ff1c6f, C4 9c82f3e8, C5 53fb212f, C6 cebbbbb7, C7 6a66f205, C8 8079ebf3, C9 309ae0f7.

## What survives as new, as far as I could find
- Slope 1.0654 is the smallest explicit slope I found (HPS 1.1185, Kawane 1.0867).
- For integer Z above 118 the best row beats Kawane's closed form: strictly at every Z from 119 to 20,000 (recomputed), e.g. Z = 150: 178 against 180;
  Z = 1000: 1111 against 1120. His closed form is itself below HPS for every Z.
- Theorem 1: a direct N-point inequality whose cost is a constant H0 instead of order Z^{1/3}, for s > 3 as well.

## Item 1. Hand check of the proofs: no error found
- (a) |x|^s+|y|^s = (|x||y|)^{s/2} 2cosh(su/2) and |x-y| = (|x||y|)^{1/2} sqrt(2(cosh u - cos th)) give the stated K, with m^2 = |x|^{s-1}.
  Sum over i != j of m_i m_j K equals the sum over i < j of (|x_i|^s+|x_j|^s)/|x_i-x_j|. Sum over i != j of (|x_i|^{s-1}+|x_j|^{s-1})/2 equals
  (N-1) times the sum of |x_i|^{s-1}. The diagonal of H is H0 m_i^2, subtracted once. Factors and signs are right.
- (b) P_l on S^2 (addition theorem), cos(ku)exp(-u^2/2g^2) on R (nonnegative Fourier transform), Schur product, c_j >= 0: H is positive definite.
  All coefficients are positive, checked in exact rationals.
- (c) BLN step: the bound state is an isolated eigenvalue, so psi and grad psi decay exponentially and |x|^s psi is in the form domain for every s >= 1.
  Nothing needs s <= 3; in HPS that limit comes only from the reduction to radial measures (l = 1: s^2/4 <= 9/4).
  For fixed (x_k, spin) the function stays antisymmetric in the other N-1 electrons, so H_{N-1} >= E_{N-1} > E_N applies.
  IMS (-s^2/4) plus Hardy (+1/4) gives -(s^2-1)/4; with the 1/2 of the kinetic energy, (s^2-1)/8. Hoelder needs s >= 2; every row has s >= 2.
  C_p, any p > 0: for t >= 0, (3/5)t^{5/3} + (|x|^p-1)t is least at t = (1-|x|^p)_+^{3/2}, so this f minimises (3/5)int f^{5/3} + int|x|^p f - int f.
  Given any density, f -> a f(bx) can match both int f and int f^{5/3} to the optimiser, and the inequality is invariant under that scaling. QED.
  Spin: the Lieb-Thirring bound is used for each spin component, then int(rho_up^{5/3}+rho_down^{5/3}) >= 2^{-2/3} int rho^{5/3}. Right factor.
  1.456 is in arXiv 1808.09017 (abstract, all d). Energy: filled shells give -E <= K Z^2 at N = K(K+1)(2K+1)/3, and K <= (3N/2)^{1/3}; between
  shells -E is linear in N and the bound is concave. kappa = sqrt5 (2R/9pi^2)^{1/3} re-derived. The closed form follows in both cases.
- (d) Rounding: beta is exact; H0, 1/beta and A are rounded up in the table; 1.065326, 4.3734, 9.6152 -> 1.0654, 4.38, 9.62, so strict "<" is right.

## Item 2. Own checker, code/referee_check.py (Arb balls, exact dyadic quadtree)
Written before opening the two verifiers. H is an integral of cos(Xu)cos(mt) against a nonnegative measure, which bounds its second derivatives
globally by Muu = sum c(k^2+1/g^2) and Mtt = sum c l(l+1)/2. K uses ball Hessians on each cell. Next to (0,0): K >= 1/sqrt(D_max) and H <= H0.
Tail u >= 7: explicit increasing lower bound against H0. Theta is covered to 3.1875 > pi.
Command: `python3 -I code/referee_check.py cert/C9.json 0 2` (then `2 7`; the others `0 7`).

    C1 PROVED cells 9888    C2 PROVED 13864    C3 PROVED 26324    C4 PROVED 88988    C5 PROVED 68680
    C6 PROVED 65008         C7 PROVED 47428    C8 PROVED 104724   C9 PROVED 706464 (u in [0,2]) + 6656 (u in [2,7])
    Red control, C9 with beta + 0.0015: FAIL F<0 at (0.046875, 3.140625), F = -0.0011163853 +/- 3.25e-11

Self-test against scipy at 200 points per row: values and gradients agree to 5e-9 or better; the remainder bound held at 4,000 random steps per row
(largest ratio 0.993).

## Item 3. The two verifiers, read afterwards
- A (ion_verify_arb.py): strips share endpoints, no region skipped, singular corner and tail correct, Bernstein bounds l and l^2 correct.
  A NaN Hessian entry becomes 0 in `low`, but the mixed term then makes the value NaN and the cell is rejected, so it is safe. One flaw: fix 8.
- B (ion_verify_iv.py): the mean-value bound is sound, guards exceed the float error, shared cell edges, tail correct. It rests on libm accuracy, as stated.
- Logs in results/ver: A 6/6 and B 7/7 parts PASS for each of C1..C9, tail passed once each. I re-ran only some: B C7 part 0/7 PASS, A C7 part 5/6 PASS.
- Red controls re-run: A red_C9 FAIL near (0, 0.4536); B red_C9 FAIL near (0, 0.4712); A red_C4 FAIL near (0, 0.7393);
  mine red_C9 FAIL F = -0.000614, red_C4 FAIL F = -0.000528.

## Item 4. Attack on Theorem 1: no violation
Own L-BFGS code with checked gradients, N in 2..100, six start families (random, shells, lopsided, clusters, near a ray, radii up to e^8 apart).
Smallest excess of (left side)/(sum |x_i|^{s-1}) over beta(N-1)-H0; it must be >= 0:

    C1 0.0099 (N = 10; 8,854 more runs at N = 8..14 found nothing lower)   C4 0.092 (N = 80)   C6 0.086 (N = 80)
    C7 0.079 (N = 80)   C8 0.445 (N = 100)   C9 4.04 (N = 100)      C2, C3, C5 not attacked

Radial trial measures give the upper bounds beta_s <= 0.87052, 0.88848, 0.90226, 0.92153, 0.94545, 0.95777 at s = 2, 2.25, 2.5, 3, 4, 4.9 (floating
point). Every certified beta lies below them, and there is real room left at s = 4.9 (0.93868 against at most 0.9578).

## Item 5. Table
Own code (C_p by quadrature, not the Gamma formula): all 115 rows Z = 4..118 agree with results/table_elements.csv in both the new value and the previous
best, 0 mismatches. The "previous best" column is what the Lieb, Nam and HPS formulas give, and it equals the HPS column in Kawane's table at every Z.
b(4) = 1.083025 and b(4.9) = 1.065438 confirmed. Literature: fixes 1 and 2. The searches were few, so other preprints may exist.

## Not checked
The proofs in Kawane's preprint and in the OpenAI manuscript; the proof of the 1.456 constant (taken from the published paper); a full re-run of programs
A and B; the search code (not part of the proof).
