# Route 3 progress: exact discriminant-degree version of SS22 Prop. 4.3

We extracted the actual discriminant-degree dependence from the proof of
SS22 Proposition 4.3 (rather than the crude bound (4.24)) and applied it
to our two long-divisor forms.  This is a valid new corollary of the SS22
proof and lowers the E=3 threshold from p>~166254 to p>~92689, but it
still does not reach p>75353.

## 1. Exact degree bound in Lemma 3.2 / Prop. 4.3

For a linear form a+gM with
    k = deg a,  m = deg M,  d_v = deg g,
Lemma 3.2 defines
    D = M^2 (g + a/M)' = M^2 g' + a'M - aM'.
Hence
    deg D <= max{d_v - 1 + 2m,  k + m - 1}.
Since E = rad(D)/gcd(M,rad(D)) divides rad(D),
    deg E <= max{d_v - 1 + 2m,  k + m - 1}.               (1)
In SS22 Prop. 4.3 the moduli E_r^{(i)} have degrees satisfying (1).
After removing the common gcds via U_r and taking the pairwise coprime
product E_r = prod_i \hat E_r^{(i)}, one has
    deg E_r <= sum_{i=1}^n deg E_r^{(i)}.                 (2)
The proof only needs eta = t/deg(E_r) with t=d_v/p.  Thus (4.24) and the
q-condition (4.25) can be replaced by
    q > (p * e * R_actual)^{2/(1-2 beta)},
    R_actual := (sum_i deg E_r^{(i)}) / d_v,              (3)
where `e=exp(1)` is Euler's number (SS22 uses the same lowercase e in
Eqs. (4.6),(4.25),(4.33)); it is NOT the field exponent E.  Letting
beta -> 0 gives
    q > (p * e * R_actual)^2.                             (4)
For q=p^E this is p^{E-2} > (e*R_actual)^2.

## 2. Exact R_actual for our long-divisor pair

Long terms have variable g of degree d_v = D-s (normalized d_v=d_vn*n etc.),
and two forms:
    (a_1,M_1) = (c_0, k),        k1<e,  m1=e,
    (a_2,M_2) = (F-d c_0, -d k), k2=n,  m2=s+e,
where e=deg k, n=deg F, r_e=e/n, D=D/n.
Using (1):
- E1: deg <= max{d_v-1+2e, k1+e-1} <= d_v+2e.
- E2: deg <= max{d_v-1+2(s+e), n+s+e-1}.
  Since d_v+s+e = D+e < n (because D<n-e), we have
      d_v-1+2(s+e) < n+s+e-1,
  so E2: deg <= n+s+e-1.
Thus
    deg E1 + deg E2 <= d_v + 2e + n+s+e - 2
                      = D + n + 3e - 2,                  (5)
which is independent of s!  Dividing by d_v=D-s gives
    R_actual <= (D+n+3e)/(D-s) + o(n).                    (6)
For fixed D,e, R_actual is largest when s is largest, i.e. at the long
cutoff Rcut=min(D-delta n,(D-eps e)/(1+eps)), where D-s is smallest.

## 3. Optimization under the coverage constraints

The coverage constraints from emptiness of the middle range are, with
theta'=theta'_min=1/2-1/38=9/19,
    delta <= (1-2 theta')/2 = 1/38,
    eps   <= delta/(2 theta'+delta).
At the boundary delta=1/38, normalized s=Rcut with D+s? the worst case
occurs at D = n-e (i.e. alpha=1-r_e) and r_e=theta'=9/19, giving
    R_actual,max = 4(1+theta')/(1-2 theta')
                  = 4*(28/19)/(1/19) = 112.               (7)
(Choosing eps smaller or larger within the coverage bound does not lower
this maximum, because the worst point lies on the branch D-s=delta n.)
Consequently (4) at E=3, theta'=9/19, becomes
    p > (e*112)^2 = 92688.32...                            (8)
For small beta>0 the exact constant is slightly larger; taking beta -> 0
is valid because beta is a freely chosen proof parameter.  (Note: the
earlier draft and STATUS mistakenly replaced Euler's e by the field
exponent 3, giving 112896; the correct constant is 92688.)

## 4. Effect on the residual fields (including Bagshaw q-condition)

The exact-degree SS22 condition must be combined with Bagshaw's q-condition
q > p^2 e^2 ((10-theta)/(10-19 theta))^2, theta=1-theta'.  Optimizing the
two p-thresholds at E=3 gives theta=0.5225151, 
R=(10-theta)/(10-19theta)=4(2-theta)/(2theta-1)=131.244, and
    p > e^2 * 131.244^2 = 127276.
Residual fields for q>75353p^2: 4515 in total:
- E=3: 4497 primes with 75353<p<127277;
- E=4: 13 primes 277..353;
- E=5: p=43,47; E=6: p=17; E=8: p=7; E=9: p=5.
(An earlier note quoted p>92689/1535 fields by omitting Bagshaw's
q-condition; corrected here and in BAGSHAW_IMPROVEMENT_ATTEMPT.md.)

## 5. What is gained and what remains

Gained: a rigorous explicit-degree version (3) of the SS22 multi-linear-
forms q-condition, and an improved E=3 threshold p>112896 (factor 1.79
improvement over the corrected crude 166254; including Bagshaw gives 127276).  This is the only degree-bookkeeping gain available from the exact formula; it reduces the finite residual set substantially but does not close it.

Remaining obstruction: the `2*theta'`/coverage relation forces
R_actual >=131.24 at the joint optimum, whereas reaching
p=75353 would need both R_actual and Bagshaw factor <= sqrt(75353)/e = 100.99.  Since the exact
degree formula saturates at 112, no further improvement of this type
(without a new cancellation/overlap estimate beyond deg E_r <= sum
deg E_i) can cross the gap.

Verdict: Route 3 has produced the sharpest currently provable
degree-bookkeeping theorem; the remaining E=3 window 75353<p<127277 and
smaller residual fields still require either a genuinely new
multi-form overlap/gcd estimate (subtracting a positive multiple of
deg gcd(E1,E2) in the worst case) or Route 4 fixed-q estimates.
