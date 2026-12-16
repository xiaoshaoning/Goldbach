# Goldbach and Twin Primes over F_q[t] and Z

> **New: machinery-first entry point:** see [`MACHINERY.md`](MACHINERY.md).
> Goldbach and twin primes are applications ("eggs") of the cohomological,
> homological, Witt-character, and tensor-geometric machinery ("the hen").

Research repository by **Shaoning Xiao** (<xiaoshaoning@foxmail.com>).

> **Important status:** there is **no unconditional binary Goldbach or
> twin-prime theorem over Z** in this repository. The Z-side results are
> conditional reductions with two open analytic inputs. On the function-field
> side, Goldbach is proved unconditionally asymptotically for all sufficiently
> large odd prime powers `q=p^E`, `E>=3`; twin primes hold for `q>211540 p^2`;
> the exact Goldbach threshold `q>75353 p^2` remains conditional on a recorded
> boundary estimate (Lemma BC gap), with a finite residual set of 4515 fields.

## Papers

- `docs/paper/goldbach_full.pdf` — self-contained full paper (31 pp.): both sides,
  proofs and gaps, detailed cohomological/homological models, appendices for
  Euler products, twin input, asymptotic slicing and exact-degree bound,
  numerical enforcers, Lean verification scope.
- `docs/paper/ff_goldbach_note.pdf` — detailed function-field note: unconditional
  asymptotic Goldbach, conditional exact threshold with erratum, twin primes,
  Euler-product lemmas.
- `docs/paper/z_progress.pdf` — Z-side status: Li--Liu reduction, finite-model
  operator norms, function-field non-transfer, remaining inputs.
- `docs/paper/cohomology_theories.pdf` — survey/reference on the cohomological
  and homological models used: finite-field 'etale/Weil cohomology, analytic
  explicit-formula/Dwork--Cartier structures, integer incidence/exterior
  homology, twisted fixed-modulus model, and tensor-geometry functionals.
- `docs/paper/ac2_report.pdf` — AC2 report: deterministic reductions and Lean
  theorems, Fourier factorization, finite diagnostic programme, correct
  RMS/Gaussian scaling, and the remaining Type III / Diophantine obstructions.

## Repository layout

- `MACHINERY.md` — machinery-first index and new research targets.
- `docs/notes/` — research notes and literature log (`STATUS.md` is the current
  ledger; many older notes are historical records).
- `scripts/` — numerical enforcers and finite diagnostic probes. Shared helpers:
  `numeric_utils.py`, `lww_finite_model.py`, `smallff.py`.
- `lean/Goldbach/` — Lean 4 verification of all deterministic argument steps:
  - `Deterministic.lean` — incidence model, `S2=D+OffPair`, random-sign
    orthogonality, `(AB-star) => S2 <= C D`.
  - `PaperSkeleton.lean` — transfer positivity, QY fraction parameterization,
    determinant gcd split, exact-degree rational arithmetic.
  - `Arguments.lean` — conditional Goldbach/twin existence chains, rational
    major-arc exponent saving, machine-checked residual prime counts
    (`4497+13+2+1+1+1=4515`).
  - `GaloisResults.lean` — Galois/commutative-conjugacy obstruction and
    rational arithmetic for the exact-degree/gcd overlap route (`R=112`,
    required gcd saving `29/100` to reach `R<100.98`).
  - `CohomologyFrobenius.lean` — twisted Euler-product/crosscut identity,
    twisted shift eigenvalue relation, `D T_p = p T_p D`, and `T_p²=0` in
    the squarefree exterior sector.
  - `FullClaims.lean` — rational threshold/gcd implications and exact-degree
    `R` arithmetic.
  - `FFInventedCohomology.lean` — finite abelian group multiplicative-character
    orthogonality, Fourier inversion, and scalar-line sum identities for the
    invented FF incidence/Witt-character layer.
  - `FFLocalComplex.lean` — coprime-restricted local complex `C(f;k)` Euler
    characteristic and squarefree/coprime sign identities.
- `data/` — generated numerical data (git-ignored in the public snapshot;
  regenerate with the scripts).
- `refs/` — third-party source papers/texts used during research (not
  redistributed in the public snapshot; see the citations in the papers and
  `docs/notes/LITERATURE_2026.md`).

## Reproducing the checks

From the repository root:

```bash
python -m pip install -r requirements.txt
python -m pip install pyflakes
pyflakes scripts/*.py

python scripts/verify_paper.py
python scripts/verify_proofs.py
python scripts/verify_prop81.py
python scripts/bc_lemma_check.py
python scripts/ff_lem12_check.py
python scripts/twin_param_check.py
python scripts/big_steps.py
```

`ENFORCERS.md` lists all scripts and diagnostic probes. Finite probes are
diagnostic only, not proofs.

Lean 4.36 + Mathlib (pinned at `D:/Lean/verify` in the original environment):

```bash
cd /d/Lean/verify
lake env lean D:/math/Goldbach/lean/Goldbach/Deterministic.lean
lake env lean D:/math/Goldbach/lean/Goldbach/PaperSkeleton.lean
lake env lean D:/math/Goldbach/lean/Goldbach/Arguments.lean
lake env lean D:/math/Goldbach/lean/Goldbach/GaloisResults.lean
lake env lean D:/math/Goldbach/lean/Goldbach/CohomologyFrobenius.lean
lake env lean D:/math/Goldbach/lean/Goldbach/FullClaims.lean
lake env lean D:/math/Goldbach/lean/Goldbach/FFInventedCohomology.lean
lake env lean D:/math/Goldbach/lean/Goldbach/FFLocalComplex.lean
```

## Verification status

- All baseline Python enforcers pass; `pyflakes scripts/*.py` is clean.
- All deterministic argument steps in the papers are Lean-verified; analytic
  conditions (GRH, AC2/EH_Lambda, twisted EH_mu, Bagshaw, Sawin--Shusterman)
  remain hypotheses.
- The main open gaps are: (1) AC2/OFF-CHAR (short-window `Lambda x Lambda`
  pair correlation in AP), (2) twisted `EH_mu` / Twin Type II (minor arcs or
  weighted LWW QY operator moment), and (3) the FF exact-threshold Lemma BC
  boundary estimate / finite residual fields.

## Citation

See `CITATION.cff`. No license has been chosen yet; please contact the author
before redistribution.
