# How many electrons can an atom bind? Explicit bounds from the Pauli principle

Let `N_c(Z)` be the largest number of electrons that a nucleus of charge `Z` can bind (non-relativistic, spin 1/2, nucleus fixed: the largest `N` with
`E_N < E_{N-1}`). Then

> **`N_c(Z) < 1.0774 Z + 7.59` for every `Z > 0`,**

and the table [tables/elements.csv](tables/elements.csv) gives a sharper value for each element `Z = 4, ..., 118`.

Status, 22 December 2026: every certificate is proved by two separately written interval-arithmetic programs, and the proof, the constants and the table were
checked by an internal referee (a separate AI agent) with its own programs. **Not yet peer reviewed.** The proof is in [PROOF.md](PROOF.md), a paper draft in
[paper/](paper/), and the full research record, with unfinished and failed attempts, in [research/](research/).

| | Fe (26) | Xe (54) | Au (79) | U (92) | Og (118) | explicit formula |
|---|---|---|---|---|---|---|
| Hundertmark, Pattakos, Schulz 2025 | 40 | 75 | 105 | 120 | 151 | 1.1185 Z + 3.90 Z^(1/3) + ... |
| Kawane, 9 December 2026 | 34 | 66 | 95 | 110 | 139 | 1.08667 Z + 3.3475 Z^(1/3) + 0.056 |
| this repository | **32** | **64** | **91** | **105** | **134** | 1.0774 Z + 7.59 |

Against Kawane's table the values here are smaller for `Z = 19, ..., 118`, equal for `Z = 7, 11, 12, 16, 17, 18` and **larger (weaker) for
`Z = 4, 5, 6, 8, 9, 10, 13, 14, 15`**. For helium and lithium sharp bounds are known (see below). The simple formula on its own is weaker than earlier formulas for
`Z` below about 13; use the table there.

## What is new

1. **The kinetic term.** In the argument of Benguria, Lieb and Nam the Schrodinger equation is multiplied by `|x|^s`. For `s > 1` the kinetic term can then be
   negative, and it has been controlled by Hardy's inequality for each electron, at a cost that grows with the number of electrons. The Lemma in PROOF.md uses
   `0 <= gamma <= 1` instead. For `s > 2` the total negative part is at most `c_s M^{(s-2)/(s-1)}`, `M = <sum |x_i|^{s-1}>`, with a constant that does not depend
   on `N`. For `s <= 3` only s-waves contribute at all.
2. **The repulsion term.** In logarithmic polar coordinates the needed inequality for `N` points is a positive-definiteness question on `R x S^2`, solved by linear
   programming. It applies to the points directly, at the cost of a constant, and it works for `s > 3` too.

## Earlier work

- E. H. Lieb, Phys. Rev. A 29 (1984): `N_c < 2Z + 1`, and the method, after R. Benguria. P. T. Nam, Comm. Math. Phys. 312 (2012): `1.22 Z + 3 Z^(1/3)`.
- D. Hundertmark, N. Pattakos, M. R. Schulz, arXiv:2504.18487 (2025): `1.1185 Z + 3.90 Z^(1/3) + ...`; the general weight `|x|^s` and the reduction used here are theirs.
- R. R. Kawane, doi:10.5281/zenodo.24988799 (9 December 2026): the formula and table quoted above, still the best values known to us for nine light elements.
- K. Hu, doi:10.5281/zenodo.25106392 (11 December 2026; FormalChem pull request 35): `(2500/2297) Z + 3.91 Z^(1/3)`, with Lean-checked radial certificates.
- A. Shelley, C. F. Yang, D. M. Tartakovsky, hexagon 2611.00325 (2026), and arXiv:2611.19370 (2026): sharp results for helium and lithium.
- Asymptotic neutrality `N_c/Z -> 1`: Lieb, Sigal, Simon, Thirring (1988), with rates by Fefferman and Seco and by Seco, Sigal and Solovej (1990).
  A manuscript by OpenAI (24 September 2026) states `N_c <= Z + C` with no value for `C`; if so, it is stronger for large enough `Z`.
- Kinetic constant 1.456: R. L. Frank, D. Hundertmark, M. Jex, P. T. Nam, arXiv:1808.09017.

We have not checked the proofs of the 2026 preprints listed here.

## Check it

    pip install numpy python-flint
    ./check.sh            # about 3 minutes; J=8 ./check.sh for 8 parallel jobs

It must print `program A: 96/96 parts proved; program B: 96/96 parts proved; failures: 0` and `table reproduced`.

- `cert/`: the 16 certificates (exact decimals) and the proven Pauli constants `S_s`.
- `code/verify_arb.py` (Arb balls), `code/verify_interval.py` (floating-point intervals, written separately; it relies on the accuracy of numpy's elementary
  functions), `code/verify_third.py` (the referee's program: `verify_third.py ../cert/C8.json 0 7`).
- `code/pauli_constant.py s 1.03` proves the bound for `S_s`; `code/pauli_constant_numeric.py` computes `S_s` by finite differences; `code/lemma_test.py` tests the
  Lemma on hydrogenic configurations.
- `code/table.py` recomputes the table.

## Authorship and the role of AI

Author and maintainer: Arhan Canli (Quantavane, https://quantavane.com), who takes responsibility for the content. The searches, proofs, programs and text were
produced by AI agents (Claude, by Anthropic) working for Quantavane under Arhan Canli's direction.

Code: MIT licence. Certificates, tables and text: CC BY 4.0. Corrections are welcome as issues.
