# Attack on the required `29/100` common-gcd saving

## Target

At the worst exact-degree long-divisor point (`n` large):
- `e/n = 9/19`,
- `D = n-e`,
- `d_v = D-s = n/38` (normalized `1/38`).

The exact-degree bound is
`R_actual <= ((37/38)+(75/38))/(1/38) = 112`.
To reach the claimed threshold `q > 75353 p^2`, one needs
`R <= sqrt(75353)/e < 101`, equivalently a uniform common-gcd saving of
normalized degree `g >= 29/100` (in units of `n`):
`(56/19 - g)/(1/38) <= 100.98`.

## Finite-field random probe (`scripts/ff_gcd_saving_probe.py`)

We sampled generic long-divisor data over `F_3` at normalized proportions
`n=190, e=90, s=95, D=100, d_v=5`:
- chose random monic `F,k,d,g`;
- set `c0 = (F mod k) * d^{-1} mod k` (the correlation from `dc == a mod k`);
- formed the two long-divisor linear forms
  `c0 + k g` and `(F-d c0) - d k g`;
- computed `D_i = M_i^2 g' + a_i' M_i - a_i M_i'` (SS22 Lemma 3.2) and
  `gcd(D_1,D_2)`, an upper bound on the common radical gcd `gcd(E_1,E_2)`.

Results for 20 samples:
- gcd degrees `[14,0,0,1,0,0,4,5,0,0,0,5,6,3,0,4,1,1,10,7]`;
- min `0`, average `3.05`, max `14`.

The required saving is `0.29 n = 55.1`, vastly larger than the observed
common gcd (and one sample has gcd 0).  Thus **no uniform deterministic
`0.29n` gcd saving exists** for generic long-divisor data; the exact-degree
bound cannot be improved by a pointwise common-factor theorem of this form.

## Consequence

The residual 4515 fields cannot be removed via a uniform `gcd(E1,E2)`
degree saving.  Any improvement of the exact threshold would need either:
- an **average** overlap/gcd saving over many configurations (not pointwise),
- cancellation in the SS22 linear-forms theorem itself (not degree
  bookkeeping), or
- a fixed-`q` argument for the finitely many residual fields.

Finite diagnostic only; the gcd-zero sample explicitly refutes a uniform
large-saving claim based solely on common factors.
