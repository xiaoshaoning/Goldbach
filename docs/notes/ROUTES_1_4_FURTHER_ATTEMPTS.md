# Routes 1-4 further attempts (one by one)

## 1. Uniform slice Betti/vanishing B(U_D,L_chi) <= d^C

Attempt: combine Deligne's trace formula with a hypothetical uniform Betti
bound for the discriminant complement slice
`U_D = {monic Q-h with fixed low congruence}`, rank-one Kummer sheaf
`L_chi`.

Status:
- Deligne/Weil gives `|S| <= B(U_D,L_chi) q^{D/2}`.
- Known generic Betti estimates for discriminant/hypersurface complements
  are `O(d^D)` (and sharp in generic families); fixed low-coefficient
  slices are not simpler, and the full `S_d` symmetry is broken.
- No proof, no new finite counterexample to the uniform bound; the
  hypothesis would imply T1/T2, but uniform Betti is precisely the missing
  small-model input.  Open.

## 2. Uniform fourth-moment / large-sieve over Witt characters U_L

Added `scripts/ff_witt_utils.py` (shared compute_B) and
`scripts/ff_witt_fourth_probe.py`.

Finite results (`F_3[t]`, d<=7; `F_5[t]`, d<=4):
- `p=3`: max/rms ranges `1.22` (`L=2`) and `1.56`--`2.25` (`L=3,4`);
  fourth-moment kurtosis `m4/rms^4` ranges `1.5`--`3.3`, centered near the
  Gaussian value `3` (finite-size fluctuations).
- `p=5`: max/rms `1.12` (`L=2`) and `1.46`--`2.18` (`L=3`); kurtosis
  `1.25`--`2.42`.

Interpretation: the distribution of `B_L(R)` looks flat/random (no heavy
peaks); finite data are consistent with a large-sieve/`L^4` bound.
Obstruction: Plancherel gives only the second moment
\[
  \frac1{|U_L|}\sum_R |B_L(R)|^2
  =\frac1{|U_L|^2}\sum_\chi |c_d(\chi)|^2
\]
(or equivalent residue collision sum); a fourth-moment bound
`sum_R |B(R)|^4 <= ...` still requires cancellation of pairs of
squarefree/Mobius residues (a four-point correlation) and does not by
itself bound the maximum without a large-values/maximal argument.  No
uniform fixed-`q`, growing-`L` theorem is known.  Open.

## 3. Special discriminant-slice cohomology/monodromy/representation stability

Attempt: exploit the special `S_d`/discriminant structure of the family
`f=Q-h` to reduce the `d^D` Betti prefactor.

Findings:
- The full configuration-space `S_d` symmetry is broken by fixing the low
  `L` coefficients (or equivalently fixing high coefficients of `Q-h`).
- The local system is rank one (quadratic discriminant character), so
  monodromy is only `Z/2`; representation theory of `S_d` cannot decompose
  a large nonabelian monodromy trace on the fixed slice.
- Generic sharp Betti bounds `~d^D` show that degree/dimension estimates
  alone cannot yield `d^C`; one would need a new vanishing theorem or a
  special Morse stratification for this slice.  Open.

## 4. Averaged transfer reformulation

Attempt: replace pointwise `max_R`/sum over `k` by a smooth average that
large-sieve/Plancherel can control.

- For the FF transfer, Cauchy over moduli `k`:
  \[
    \Bigl(\sum_{k\le K_F}|T_F(k)|\Bigr)^2
      \le |K_F| \sum_k |W(k)|^2
      = |K_F| S_2(F,e).
  \]
  So an average/`L^2` bound over `k` is exactly the unresolved `S_2` /
  off-diagonal pair-correlation target; it is not easier.
- For T2, replacing `max_R` by average over `R in U_L` gives Plancherel /
  residue-collision `L^2`, which is tautologically self-referential for
  `B_L` and does not bound the maximum; a maximal inequality or extra
  fourth-moment estimate is still required.
- A genuinely new averaged transfer could use smoother sums over `Q` or
  `k` tied to the analytic weights, but no explicit path to an
  unconditional `L^2` bound is currently known.

## Summary

None of routes 1-4 closes the central `L,D~d/2` gap.  Route 2 now has
finite random-flat evidence (max/rms ~1.2-2.25, kurtosis near 3); Routes
1/3/4 remain structural obstructions.  The most concrete remaining
quantitative target is a uniform `L^4`/large-values theorem or a uniform
slice Betti vanishing theorem.
