# Research record

The working files behind the result on the front page, including what is unfinished and what did not work. Only the front page, `PROOF.md`, `cert/`, `code/` and
`tables/` at the top level are the checked release; `paper/` is a draft that has not been reviewed.

| File in `claims/` | Statement | State on 22 December 2026 |
|---|---|---|
| `2026-12-22-pauli-kinetic.md` | `N_c(Z) < 1.0774 Z + 7.59` and the element table | internal referee: accept with fixes, fixes applied (`.REFEREE.md`) |
| `2026-12-22-excess-charge.md` | the N-point theorem and a first bound, `1.0654 Z + 4.38 Z^(1/3) + 9.62` | internal referee: accept with fixes, fixes applied (`.REFEREE.md`). Its element table is superseded |
| `2026-12-22-excess-charge-bosons.md` | bosonic atoms, `1.3666 Z + O(Z^(1/3))` | **not refereed, depends on two borrowed numerical constants, one of them wrong (see the correction in the file). Do not cite as a result** |

The internal referees are separate AI agents that wrote their own programs (`code/referee_check.py`, `code/referee2_*.py`). None of this is peer reviewed.

## What did not work

- **Lieb-Oxford constant.** Two-point kernels that depend on scale only, meant to hold for all densities (`code/lo_*.py`), stall at 1.565, 1.559, 1.557, 1.553 as the
  degree grows. The best published upper bound is 1.45079, so this route gives nothing new. Lower values in some early log files are grid artefacts.
- **Uniform electron gas.** The two-point linear program (`code/uniform_lp.py`) gives 1.448105, which was already published (physics-commons PC-4731, 1.4481061).
- **More components in the repulsion certificate.** Direct minimisation (`code/ion_direct.py`, `code/dir2.py`) shows that pair certificates are nearly exhausted:
  for `s = 3`, `N = 140` the smallest value found is 123.122 and the certificate gives 123.04.

## Folders

- `code/`: search programs (`ion_*.py`), the kinetic constant (`pauli_*.py`), referee programs, the attempts above. Run search programs from `code/`, referee programs
  from `research/`. They need numpy, scipy, highspy, clarabel, mpmath and python-flint.
- `cert/`: every certificate, also the ones not used in the release (C1 to C7, and D1, D2 for bosons).
- `results/`: raw logs, solver checkpoints and verifier output (`ver/`). `table_pauli.csv` is the current table, `table_elements.csv` an older one.

Local folder names were removed from the logs and reports; nothing else was changed.
