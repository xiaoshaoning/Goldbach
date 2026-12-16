# Applying our Möbius incidence / exterior cohomology to AC2

We try to represent the AC2 off-diagonal product-congruence energy in the
invented incidence/exterior complex
`C_{Z,q}=Lambda^*(V) tensor Q[G_q]^dual` and its interval/order-complex
model.

## 1. Construction

Let `Delta(P_m)` be the order complex of the divisor poset of `m`
(reduced homology `S^{omega(m)-2}` for squarefree `m`, contractible
otherwise).  For four prime-power variables define
\[
  C_{\rm AC2}(X,q)
   =\bigoplus_{\substack{m,n,r,s\le X\\ mr\equiv ns\ (q)}}
      \Delta(P_m)\otimes\Delta(P_n)\otimes\Delta(P_r)\otimes\Delta(P_s)
      \otimes Q[G_q]^\vee .
\]
Using the Stickelberger/crosscut identity
\[
  \Lambda(m)=-\sum_{d\mid m}\mu(d)\deg d,
\]
the alternating Euler characteristic/trace of `C_AC2` reproduces the
four-`Lambda` product-congruence sum:
\[
  \chi_{\rm alt}(C_{\rm AC2})
   = \sum_{mr\equiv ns(q)}\Lambda(m)\Lambda(n)\Lambda(r)\Lambda(s)
     \quad(\text{times character/crosscut weights}).
\]
Twisting by `Q[G_q]^\vee` diagonalizes the congruence into characters,
and the fixed-q Frobenius `T_{p,chi}` recovers local Euler factors as in
`C_{Z,q}`.

## 2. Homology / Betti behavior

By Künneth, for squarefree `m,n,r,s`:
- each `Delta(P_m)` has reduced homology one-dimensional in degree
  `omega(m)-2`;
- the tensor product has reduced homology concentrated in degree
  `omega(m)+omega(n)+omega(r)+omega(s)-8`, with total Betti `1` per
  tuple;
- if any variable is non-squarefree, the corresponding interval complex
  is contractible, so its contribution vanishes.

Thus the total Betti number of `C_AC2` is at least the number of
squarefree quadruples satisfying `mr≡ns mod q`:
\[
  B(C_{\rm AC2})\gtrsim
  \#\{(m,n,r,s):m,n,r,s\le X\text{ squarefree},\ mr\equiv ns(q)\}.
\]
This grows like `X^4/q` (more precisely `~c X^4/q` with `c=(6/pi^2)^4`),
with no subexponential/small-model compression in `X`.  In particular,
there is no Betti bound comparable to the zero-pair scale `T^2log^C`;
the cohomology is a direct sum over tuples.

## 3. Obstructions from earlier incidence probes

1. **No cross-fiber differential.**  The natural common-divisor/MV maps
   between interval complexes vanish on reduced homology (cones; see
   `CROSS_DIFFERENTIAL_OBSTRUCTION.md`).  The congruence condition
   `mr≡ns` couples different tuples only through coefficient-space
   characters; no boundary operator connects their homology classes.
2. **Coefficient Fourier/translation obstruction.**  Translating or
   rescaling the log/coefficient variables changes Betti ranks and makes
   the Euler trace DFT dense (`COEFF_FOURIER_OBSTRUCTION.md`); one cannot
   compress tuple labels into a small quotient.
3. **Prime powers/Λ absent in exterior sector.**  `T_p^2=0` kills
   non-squarefree variables; adding divided powers gives the infinite-rank
   sector constructed in `AC2_COHOMOLOGY_ADDITIONS.md` and does not reduce
   Betti.
4. **No Frobenius purity/Weil bound.**  The fixed-q character twist
   recovers Euler factors and character weights, but the interval
   complexes are combinatorial spheres with no Frobenius eigenvalue
   purity or zero-pair repulsion; the analytic fourth-moment bound cannot
   be read off.
5. **Growing q.**  For `q<=Q`, the direct sum has Betti
   `gtrsim X^4 sum_{q<=Q}1/q ~ X^4 log Q`, while character space dimension
   `sum phi(q)^2~Q^3`; no uniform growing-modulus compression.

## 4. Why the FF geometric argument does not transfer

In the FF slice, Deligne/Weil gives purity and Betti bounds for a single
compact finite-type variety/slice; cancellation comes from Frobenius
eigenvalues of weights bounded by `q^{D/2}`.  Here the incidence complex
is a disjoint union over exponentially many arithmetic tuples; its
homology has no finite-type Frobenius geometry and no weight bound.  The
only algebraic Frobenius present is the fixed-q character twist, which is
one-dimensional bookkeeping and supplies no purity/repulsion.

## Verdict

The Möbius incidence/exterior complex gives an exact combinatorial
encoding of the four-`Lambda` product congruence, but:
- its Betti number is `~X^4/q` (exponential in the number-theoretic
  scale), with no small model;
- there is no cross-fiber differential or compressed quotient;
- the fixed-q character Frobenius is only Euler-factor bookkeeping and
  gives no zero-pair/Weil bound.

Therefore this cohomology does not prove the AC2 `||K_off||_F^2`
estimate.  The obstruction is structural: the incidence complex has too
many disconnected homology classes and no Frobenius weight/purity
mechanism.
