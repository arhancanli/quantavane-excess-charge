# Proof

Atomic units, `N` electrons of spin 1/2, nucleus of charge `Z > 0` fixed at the origin,

    H_{N,Z} = sum_i ( -Delta_i/2 - Z/|x_i| ) + sum_{i<j} 1/|x_i - x_j|,   E_N = inf spec H_{N,Z},   N_c(Z) = max{ N : E_N < E_{N-1} }.

Throughout `s > 2`, `p = s - 1`. A *certificate* is `s`, `beta` and finitely many terms `(l_j, k_j, g_j, c_j)` with `c_j >= 0`; `H0 = sum c_j`.

## Theorem 1 (N points)

If for all `u` in R and `t` in [0, pi], not both zero,

    (P)   cosh(su/2) / sqrt(2(cosh u - cos t)) - beta cosh((s-1)u/2)  >=  H(u,t) := sum_j c_j P_{l_j}(cos t) cos(k_j u) exp(-u^2/(2 g_j^2)),

then for all `N >= 2` and distinct nonzero `x_1, ..., x_N` in R^3

    sum_{i<j} (|x_i|^s + |x_j|^s)/|x_i - x_j|  >=  ( beta (N-1) - H0 ) sum_i |x_i|^{s-1}.

*Proof.* Let `u = log|x| - log|y|`, `t` the angle between `x` and `y`, `m(x) = |x|^{(s-1)/2}`. As `|x-y|^2 = 2|x||y|(cosh u - cos t)`,
`(|x|^s+|y|^s)/(2|x-y|) = m(x)m(y) K(u,t)` with `K` the first term of (P), and `(|x|^{s-1}+|y|^{s-1})/2 = m(x)m(y) cosh((s-1)u/2)`.
`P_l(cos t)` is a positive definite kernel on the sphere (addition theorem), `cos(ku)exp(-u^2/2g^2)` is one on R (its Fourier transform is a sum of two
Gaussians), so by Schur's product theorem `H` is a positive definite kernel on R x S^2, with diagonal value `H0`. Multiply (P) by `m(x_i)m(x_j)` and sum over
`i != j`: the right side is `sum_{i,j} m_i m_j H - H0 sum m_i^2 >= -H0 sum_i |x_i|^{s-1}`, and the left side is
`sum_{i<j}(|x_i|^s+|x_j|^s)/|x_i-x_j| - beta (N-1) sum_i |x_i|^{s-1}`. QED

(P) for the 16 files in `cert/` is proved by computer on the whole domain, including the neighbourhood of (0,0) and the tail `u -> infinity`.

## Lemma (the kinetic term and the Pauli principle)

Let `A_s = (1/2) Re |x|^s (-Delta)` on `L^2(R^3; C^2)`, that is `<f, A_s f> = (1/2) int |x|^s |grad f|^2 - (s(s+1)/4) int |x|^{s-2}|f|^2`. Let `S_s` be the sum of
the absolute values of the negative eigenvalues of `A_s + |x|^p`. If `0 <= gamma <= 1` and `M = Tr |x|^p gamma < infinity`, then

    Tr A_s gamma  >=  - (p/(p-1)) ((p-1) S_s)^{1/p} M^{(p-1)/p}.

The bound does not contain `Tr gamma`, the number of electrons.

*Proof.* The dilation `x -> x/mu` turns `A_s + mu|x|^p` into `mu^{-(s-2)}(A_s + |x|^p)`. Since `0 <= gamma <= 1`, `Tr (A_s + mu|x|^p) gamma >= -S_s mu^{-(s-2)}`
for every `mu > 0`. Take `mu = ((p-1)S_s/M)^{1/p}`. `S_s` is finite: write `f = |x|^{-s/2} r^{-1/2} h(log r) Y_lm`, `u = log r`, `a_l = (l+1/2)^2 - s^2/4`. Then

    <f,A_s f> = (1/2) int |h'|^2 + a_l |h|^2 du,   int |x|^p |f|^2 = int e^u |h|^2 du,   int |f|^2 = int e^{-(s-2)u} |h|^2 du,

so only `l + 1/2 < s/2` contributes, and by Sylvester's law of inertia

    S_s = sum_l 2(2l+1) int_0^infinity N_l(t) dt,   N_l(t) = number of negative eigenvalues of -(1/2)d^2/du^2 + a_l/2 + e^u + t e^{-(s-2)u}.

For `t > 0` the potential grows at both ends, so `N_l(t)` is finite and the essential spectrum of `A_s + |x|^p` lies in [0, infinity); `N_l(t) = O(log 1/t)` as
`t -> 0`, and `N_l(t) = 0` for large `t`. QED

`code/pauli_constant.py s 1.03` proves the upper bounds for `S_s` in `cert/pauli_constants.json` (Neumann bracketing, a piecewise constant lower potential, an
exact node count and an upper Riemann sum in `t`, all in ball arithmetic). For `s = 3` it gives 0.1992; the value is 0.19488.

## Theorem 2 (atoms)

If `N >= 2` and `E_N < E_{N-1}`, then for every certificate

    beta (N-1) - H0  <=  Z ( 1 + Lambda_s N^{-2/3-1/p} ),    Lambda_s = (p/(p-1)) ((p-1)S_s)^{1/p} C_p^{-1/p} sqrt(5) (2R/(9 pi^2))^{1/3},

with `R = 1.456` and `C_p = (int f^{5/3})^{p/2} int |x|^p f / (int f)^{1+5p/6}` evaluated at `f = (1-|x|^p)_+^{3/2}`.

*Proof.* Let `psi` be the ground state; `psi` and its gradient decay exponentially. Pair `(H_{N,Z} - E_N)psi = 0` with `|x_k|^s psi` and use
`H_{N-1,Z} >= E_{N-1} > E_N` in the other variables (Benguria, Lieb, Nam). Summing over `k` and using Theorem 1, with `gamma` the one-body density matrix
(`0 <= gamma <= 1`, `Tr gamma = N`), `rho` its density and `M = int |x|^p rho`,

    ( beta (N-1) - H0 - Z ) M + Tr A_s gamma <= 0.

By the Lemma, `beta(N-1) - H0 - Z <= (p/(p-1)) ((p-1)S_s)^{1/p} M^{-1/p}`. It remains to bound `M/N` from below.
(i) `(int rho^{5/3})^{p/2} int |x|^p rho >= C_p N^{1+5p/6}`: for `t >= 0` the function `(3/5)t^{5/3} + (|x|^p - 1)t` is least at `t = (1-|x|^p)_+^{3/2}`, and both sides scale alike (Lieb 1976).
(ii) The Lieb-Thirring inequality with ratio `R = 1.456` (Frank, Hundertmark, Jex, Nam), the virial theorem and `-E_N <= (3/2)^{1/3} Z^2 N^{1/3}` give
`int rho^{5/3} <= 2^{5/3} (3/2)^{1/3} Z^2 N^{1/3} / K`, `K = (3/5)(6 pi^2/R)^{2/3}`. Together `(M/N)^{-1/p} <= C_p^{-1/p} sqrt(5) (2R/(9 pi^2))^{1/3} Z N^{-2/3}`. QED

**Corollary.** `N_c(Z) < 1.0774 Z + 7.59` for every real `Z > 0`. Take `C8` (`s = 4`, `beta = 0.92817`), where the exponent is exactly `-1`. If `N < Z/beta` there is
nothing to prove; otherwise `Z Lambda/N <= beta Lambda` and `N <= Z/beta + 1 + H0/beta + Lambda = 1.07739 Z + 7.581`. (`N = 1` is trivial.)
