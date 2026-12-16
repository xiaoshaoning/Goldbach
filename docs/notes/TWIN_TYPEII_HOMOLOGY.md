# Finite homology/chain model for Twin Type II determinant tuples

We implemented the explicit bigraded chain/Euler-trace model for the Twin
Type II sum (scripts/twin_typeii_homology_probe.py).

## Construction
For tuples
    k*m - d*ell = h,   k<=K, d>U, ell>V, rough,
with mu(d),mu(m)!=0, attach the parity class
    [d] tensor [m],  sign = (-1)^{omega(d)+omega(m)} = mu(d)mu(m),
with positive coefficient weight log(m)*c_V(ell)*W(k*m-h).
The alternating parity trace is
    sum sign * weight = sum mu(d)mu(m) log(m)c_V(ell)W(...) = T3W.

## Finite verification
At N=1500, K=30, h=2, U=V=5, Z=3, bands P1={5,7}, P2={11,13,17},
rho=0.5:
- terms (tuples) = 170
- direct T3W = -582.37318977
- weighted Euler parity trace = -582.37318977, mismatch = 0.00e+00
- rank by parity: even=88, odd=82, total=170, unweighted Euler=6
- divisor-incidence boundary test: removing one prime from d or m changed
  the determinant equation in 512/512 checks (boundary_preserved=0/512).

## Meaning / obstruction
- The table gives an exact chain-group model of the signed Type II trace,
  analogous to the product incidence homology over F_q[t].
- However, the natural divisor-incidence boundary does NOT preserve
  k*m-d*ell=h (0/512); so there is no natural differential/homology
  theory on these determinant-constrained tuples. One can only work with
  the huge trivial chain group (rank 170 here, ~number of tuples
  asymptotically).
- The Euler parity trace still requires the analytic sign cancellation
  (finite direct T3W probes show strong cancellation); homology alone
  provides no small-model/Morse compression or Frobenius weight bound to
  produce the N/L^A estimate.
This finite model confirms the structural limitations recorded earlier and
provides a concrete exact chain representation for further compression
experiments.
