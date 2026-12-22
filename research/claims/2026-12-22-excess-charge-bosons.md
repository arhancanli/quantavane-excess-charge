# Claim: bosonic atoms of nuclear charge Z bind fewer than 1.3666 Z + O(Z^{1/3}) particles (22 Dec 2026)

> **Correction, 22 December 2026.** Two inputs below, `C = 0.1242` and `D = 0.4433`, are numerical values from arXiv 2511.07582, so this note is conditional on them. `C` is right (we have since proved
> `C <= 0.1242`), but `D` uses a Gagliardo-Nirenberg constant 0.2812 that is too small: `exp(-|x|^2)` already gives 0.2992. The slope 1.3666 is not affected, the finite values of `N` below are not proved.
> Earlier work missed here: K. Hu, doi:10.5281/zenodo.25106392 (11 December 2026), `1.4126 Z + 3.044 Z^(1/3)` for `Z >= 10`, conditional on the same constants.

Status: PENDING FRESH REFEREE. Theorem 1 of the parent claim is refereed (accept with fixes); this claim's own steps and its prior art are not.
Published: N < 1.4811 Z + 3.1516 Z^{1/3} for Z >= 12 (Gonzalez-Brantes et al., arXiv 2511.07582, Nov 2025), improving Lieb's 2Z+1.
True mean-field limit: 1.21 (Benguria-Lieb, Baumgartner, Solovej), an asymptotic value, not an explicit bound.

Certificates D1 (s = 1.55, beta = 0.80912, H0 = 2.54391) and D2 (s = 1.6, beta = 0.81726, H0 = 2.61145): Theorem 1 of the parent claim, inequality (P)
proved on the whole domain by both programs (cut-off u = 11); red control beta + 0.0015 fails in both.

Units of 2511.07582: H = sum(-Delta_j - Z/|x_j|) + sum 1/|x_i-x_j|, bosons. The Benguria-Lieb-Nam step gives
    beta (N-1) - H0 <= Z + ((s^2-1)/4) <|x|^{s-2}>/<|x|^{s-1}>.
New step for every s >= 1: |x|^{s-1} increases and |x|^{-1} decreases in |x|, so (Chebyshev) <|x|^{s-2}> <= <|x|^{s-1}> <|x|^{-1}>.
Then, as in that paper, <|x|^{-1}> <= (-E/N)^{1/2} and -E(N,Z) <= C Z^3 + D 2^{-1/2} N^{4/3} Z with C = 0.1242, D = 0.4433 (their eq. for E(N,Z); used as published).
With x = N/Z the leading constant solves x = 1/beta + ((s^2-1)/4) C^{1/2} / (beta x^{1/2}): x = 1.36655 (D1), 1.36742 (D2).
Largest N allowed: Z = 12: 20 (published 24); 20: 31 (38); 50: 73 (85); 100: 141 (162); 1000: 1372 (1512).
To check: the inputs C, D and the statement -E <= ... in 2511.07582; the Chebyshev step; units.
