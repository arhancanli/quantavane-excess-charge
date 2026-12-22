# Referee report: Pauli bound for the weighted kinetic energy, N_c(Z) < 1.0774 Z + 7.59 (22 Dec 2026)

**Verdict: ACCEPT WITH FIXES.** I found no error in the Lemma, the Theorem, the closed form for all Z > 0, or the element table. The fixes are about prior
art, one program setting without which the filed numbers do not come out, and wording. Fixes 1 to 4 are needed before anything is published or counted.

Paths are relative to research/chem-constants; `PY` = `python3 -I`. My programs: code/referee2_S.py, referee2_table.py,
referee2_attack.py, referee2_count.py. referee2_S.py was written and run before I opened pauli_S.py or pauli_rig.py.

## Required fixes
1. **Missing prior art: FormalChem PR 35**, "Conjectures/UniversalIonization", author hukq16, merged 11 Dec 2026 (github.com/FormalChem/FormalChem/pull/35,
   paper/main.tex). It states N_c < (2500/2297) Z + 3.91 Z^{1/3} for Z >= 4 (slope 1.0884) and N_c < (5000/4327) Z + 2.87 Z^{1/3} for Z >= 2, with Lean-checked radial
   certificates, conditional on the analytic inputs of HPS. It is weaker than the claim at all 115 elements (Xe 73, Au 102, Og 147) and its slope is above
   Kawane's, but it is an earlier explicit bound and must be cited.
2. **The sentence "HPS, Nam and Kawane-type arguments use Hardy for every electron" is not safe for Kawane.** His Section 2 (page 3, Z = 4..18) adapts the
   quadratic-weight removal of Shelley-Yang-Tartakovsky with a "pure-rational Riccati Pauli spectrum certification". The 6 pages give no details, but this reads
   as a Pauli filling of a weighted one-body operator. Fix: limit the sentence to HPS, Nam and Kawane's Theorem 1, quote his phrase, and claim as new only the
   Lemma itself (any s > 2, constant S_s, bound through M alone, no dependence on Tr gamma), not "using Pauli in the weighted problem". Also cite:
   - Shelley, Yang, Tartakovsky, hexagon 2611.00325, file 08-counts.tex, lines 193-201: 0 <= gamma <= 1 with hydrogenic shells, T - zeta U >= -(3/2) zeta^2 for
     6 electrons. Their weighted kinetic term is still bounded by Hardy (constant 9/4).
   - OpenAI, 24 Sep 2026, Lemma 3.2: 0 <= gamma <= 1 with the unweighted Lieb-Thirring inequality; no explicit constants.
3. **The filed S_s values cannot be reproduced from the claim as written.** They need step ratio 1.03, which is stated nowhere. The default (1.06) gives .200114 at s = 3,
   above the filed .199125. Ratio 1.02 is also above the filed value at s = 2.5, 3, 3.25 and 3.5. This is not a soundness problem: every run is a valid upper
   bound. Fix: write `pauli_rig.py S 1.03`. I ran it for all 14 values of s and each result matches the filed value. Remove the stray "undecided" line in S_proven.jsonl.
4. **Say where the headline is the best bound.** 1.0774 Z + 7.59 holds for all Z > 0, but it is weaker than Lieb below Z = 7.15, than HPS below 9.76, than Kawane's
   closed form below 10.95, and than FormalChem below 12.32. Against Kawane's table the closed form is better at 75 elements, equal at 10, worse at 30.
   The "100 elements" result belongs to the table, not to the closed form.
5. **C9 line.** The exponent is exactly 1/3 - 10/39 = 1/13 = .076923, not .077. For Z < 1, Z^{.077} is the smaller one, so the printed formula is saved only by the rounding of 9.6152
   to 9.62 (needed .0013, available .0047). Write 3.36 Z^{1/13}. Add that this line beats the C8 line only from Z about 629.
6. **"Independent numerics" at s = 4 and 4.9 are slightly low.** They should be .44640 and 2.35559, not .44638 and 2.35468 (a finite-difference error).
7. **Make the file self-contained**: define C_p and kappa, give R = 1.456 with its source, and add three sentences to the proof:
   (a) for t > 0 the potential e^u + t e^{-(s-2)u} grows at both ends, so N_l(t) is finite, the form is bounded below, and the essential spectrum lies in [0, inf);
   (b) Tr A_s gamma means the sum of n_j q(phi_j) over natural orbitals, finite because psi and grad psi decay exponentially; (c) N = 1 is trivial (Theorem 1 needs N >= 2).
8. **SHA-256 prefixes of the files I checked**, to be put in the claim: P1 1abc0489, P2 cd21ed0f, P3 49e0066e, P4 e34baab4, P5 3afc36bd, P6 f2cfe982, P7 1d2ea34d,
   P8 2443ea6e, P9 44c80944, P10 59b213af, P11 7384c5ec, P12 8dde6613, P13 1ab1239f, P14 90144149, C8 8079ebf3, C9 309ae0f7 (C8, C9 unchanged since the parent report).

Optional: the Lemma is sharp for the true S_s, which is worth stating (item 6). Taking S_s closer to its true value would remove 2 to 8% of slack.

## Item 1. Lemma, by hand: correct
- <f,A_s f> = (1/2)[int |x|^s |grad f|^2 - (s(s+1)/2) int |x|^{s-2}|f|^2]. With f = r^{-s/2} g the remainder is -(s^2/4) int |g|^2/r^2, since s/2 + s^2/4 - s(s+1)/2 = -s^2/4.
  With g = r^{-1/2} h(log r) Y_lm the radial part gives |h'|^2 + |h|^2/4, so a_l = (l+1/2)^2 - s^2/4. The powers r^{p-s-1+3} = e^u and r^{-s-1+3} = e^{-(s-2)u} are right.
- Both ends are limit-point for E < 0 (e^u on the right, t e^{-(s-2)u} on the left), so no boundary condition is hidden. Cut-offs near 0 cost O(eps^{s-2}), so C_c^inf(R^3 minus 0) is a core.
- N_l(t) = O(log(1/t)) as t -> 0, hence int N_l dt is finite for s > 2 and the negative part is trace class. Infinitely many negative eigenvalues are harmless:
  Tr H gamma >= -Tr H_- gamma >= -Tr H_- for 0 <= gamma <= 1.
- a_l < 0 exactly for l + 1/2 < s/2: l = 0 up to s = 3, l = 0, 1 up to s = 5. Factor 2(2l+1) is right. <f,(A_s+|x|^p+t)f> < 0 is the stated 1D form, so Sylvester with the weight e^{-(s-2)u} is right.
- x -> x/mu gives mu^{-(s-2)} for both terms. The best mu = ((p-1)S/M)^{1/p} gives (p/(p-1))((p-1)S)^{1/p} M^{(p-1)/p}.
- For antisymmetric psi, gamma = N Tr_{2..N}|psi><psi| on L^2(R^3;C^2) has 0 <= gamma <= 1 and trace N, and the sum over k of (1/2)Re<|x_k|^s psi,-Delta_k psi> equals Tr A_s gamma.

## Item 2. Theorem, by hand: correct
- (beta(N-1) - H0 - Z) M + Tr A_s gamma <= 0, divided by M, leaves M^{-1/p}, which decreases in M. A lower bound on M/N is therefore the right direction, and
  M^{-1/p} = (M/N)^{-1/p} N^{-1/p} gives the exponent -2/3 - 1/p.
- kappa = sqrt5 (2R/(9 pi^2))^{1/3} re-derived from int rho^{5/3} <= 2^{5/3}(3/2)^{1/3} Z^2 N^{1/3}/K, with spin and the kinetic form (R^{2/3}) right.
- s = 4: exponent exactly -1. If N >= Z/beta then Z Lambda/N <= beta Lambda and N <= Z/beta + 1 + H0/beta + Lambda. If N < Z/beta the bound is immediate. Both cases hold for every real Z > 0.
  My numbers: 1/beta = 1.07738884, 1 + H0/beta = 5.3322166, Lambda = 2.2487844, sum 7.5810 < 7.59. For C9: 1.06532578, 9.6152485, 3.3584505.

## Item 3. S_s by my own methods, and pauli_rig.py
`PY code/referee2_S.py 3 4 4.9`: sinc (spectral) collocation in u at two mesh sizes, plus shooting with a Pruefer angle for the first two levels of each l. They agree to 8 digits.

    s        2.25    2.35    2.5     2.6     2.75    2.85    2.9     3       3.2     3.25    3.4     3.5     4       4.9
    mine     .525377 .379024 .276766 .241236 .211265 .200873 .197744 .194881 .201213 .205439 .224914 .244005 .446401 2.355589
    filed    .537604 .387088 .282157 .250121 .217481 .205371 .202595 .199125 .211268 .211255 .237203 .253536 .473181 2.543602

- Every filed bound is 1.9 to 8.0% above my value. The variational value from direct 3D integrals (item 6) also reaches 2.355588 at s = 4.9.
- pauli_rig.py, read line by line, no soundness error: V >= 0 outside [lo,hi]; Neumann cuts only raise the count; the tangent line is a lower bound of the convex V; at most one
  zero per cell (kL < 1.5); zeros plus one when h h' < 0 is the exact Neumann count; undecided signs are rejected, and the retry at smaller t only raises N; the upper Riemann sum
  uses the left value of a non-increasing N; the loop stops only when the count is 0; the tail 0 < t < 1e-7 uses N <= 1 + sqrt(2m) width/pi and its exact integral.
- `PY code/referee2_count.py` -> `tests 480 below true count (must be 0) 0 equal 475`.

## Item 4. Inequality (P): all 14 P certificates, C8 and C9 proved with code/referee_check.py
I read the checker first. Its second-derivative bound (k^2 + 1/g^2) holds for any width, including g = 6. Its tail bound uses only H <= H0 and increases in u, so U = 7 covers all
u >= 7. The tail test is True for all 16 files at U = 7 and at U = 12. Command `PY code/referee_check.py cert/P1.json 0 7`:

    P1 PROVED cells 8968    P2 14100    P3 12528    P4 14172    P5 32428    P6 35276    P7 16552    P8 37436
    P9 56356    P10 39364 (depth 7)    P11 92560    P12 59468    P13 78204    P14 173396    C8 104724    (all PROVED)
    C9 PROVED on [0,.5] 266984, [.5,1] 314116, [1,2] 125364, [2,7] 6656
    Red controls: P10 with beta + 0.0001 FAIL F<0 at (1.4373, 2.2815); P1 with beta + 0.001 FAIL F<0 at (.03125, 3.15625)

- Dense grid scan: the smallest value of F is 1.8e-6 (P10) and 1.3e-5 (P13); every other file is at least 5e-5. P10 and P13 are thin but proved.
- results/ver: A 6/6 and B 7 PASS lines for each P file, no FAIL. Program B prints a numpy overflow warning on P files; I did not trace it, and no row depends on B now.

## Item 5. Table: 115 of 115 rows agree
`PY code/referee2_table.py` (C_p by quadrature, own loop) -> `mismatch with table_pauli.csv (new): []  Kawane col: []  HPS col: []`.
Kawane's Table 3 was typed from the PDF, then read again by machine with PDFKit: 115 rows, 0 mismatches. Against Kawane: better at all 100 elements Z = 19..118, 338 electrons in total; equal at
Z = 7, 11, 12, 16, 17, 18; worse at Z = 4, 5, 6, 8, 9, 10, 13, 14, 15. Against HPS: better at all 115. The five quoted examples are right. Tightest exclusion: Z = 116, N = 133 by P8, relative margin 8.6e-5.

## Item 6. Attack on the Lemma: no violation, and it is sharp
`PY code/referee2_attack.py` uses direct 3D Gaussian radial integrals, with no log substitution and no a_l. Ratio Tr A_s gamma / bound(true S) must be <= 1.

    s = 2.5  perturbed near-optimal states .996884    s = 3  .999552    s = 4  .999963    s = 4.9  .999989
    random multi-scale s, p, d packets (6000 per s): largest 0, .198, .597, .712     hydrogenic shells n <= 1..8: largest .400, .694, .854, .848

The projection on the negative eigenspace of A_s + |x|^p gives M = (p-1)S and reaches the bound (s = 4.9: -9.186793 against -9.186794). So the constant and the exponent cannot be improved,
and neither the reduction nor the multiplicity hides an error.

## Item 7. Prior art
Searched: web (extended mode, 8 queries), arXiv API (4 queries), Zenodo API (4), hexagonmath.org, GitHub issues, repositories and physics-commons, the openai/math index and manuscript text.
- No source states the Lemma, and none has an explicit bound better than the table for any Z in 19..118 or an explicit a Z + b with a <= 1.0774.
- Nearest hits: fixes 1 and 2; Kawane, Zenodo 24988799 (one version, no code archived); HPS, arXiv 2504.18487, Sections/upper_bound.tex Lemma "IMS+Hardy" (Hardy for every electron; Pauli only through
  int rho^{5/3}); OpenAI, N_c <= Z + C with no value for C; physics-commons issues 2720 (threshold case of that result), 4668 and 2155 (no explicit constant).
- Hardy-Lieb-Thirring inequalities (Ekholm-Frank; Frank-Lieb-Seiringer) are related in spirit, with a different operator. A one-line citation is advisable.
- Kawane, FormalChem and the OpenAI manuscript are not peer reviewed, so "better than Kawane" compares with an unverified preprint. "Better than HPS at all 115 elements" does not depend on it.

## Not checked
The proofs in Kawane's, FormalChem's and OpenAI's texts; the source of the constant 1.456; what Kawane's "Riccati Pauli" step really does (no code is public); a second rigorous (interval) program for S_s, since
my values are floating point, although three methods agree; full re-runs of verifiers A and B. The hexagonmath.org search page returned nothing, so that site was searched only through the web.
