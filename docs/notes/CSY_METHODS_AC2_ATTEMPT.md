# Trying Soundararajan/Young/Conrey–Iwaniec–Soundararajan methods for AC2

The known fourth/sixth moment methods for Dirichlet L-functions all use
an approximate functional equation (AFE), character orthogonality, and
diagonal/off-diagonal analysis with spectral/large-sieve input.  We try
their templates on the AC2 zero-pair kernel.

## 1. Soundararajan (2005): fourth moment central values

Soundararajan (arXiv:math/0507150) establishes the fourth-moment
asymptotic for central values of primitive Dirichlet characters mod q,
extending Heath-Brown.  The method:
- approximate functional equation expresses `L(1/2,chi)^2` by Dirichlet
  polynomials of length ~sqrt(q);
- summing over `chi mod q` uses character orthogonality (Ramanujan sums);
- diagonal and off-diagonal terms are separated, with bounds via divisor
  sums/large sieve.

Attempt on AC2:
- our kernel involves zeros `1/2+i gamma` at varying height `T`, not
  central values `L(1/2,chi)`;
- there is no AFE reducing the zero-pair kernel to polynomial length
  `sqrt(q)`; the explicit formula keeps prime variables near `e^t`;
- the four-prime product congruence is the four-variable analogue of the
  orthogonality term, but no diagonal shortening/AFE is available.
No proof.

## 2. Young (2011): fourth moment with power savings for prime moduli

Young (Annals 173) computes the central fourth moment for prime q with a
power-saving error, using a refined AFE and bounds for character sums/
shifted convolutions plus spectral/large-sieve input.

Attempt on AC2:
- the power saving comes from shortening Dirichlet polynomials and
  controlling the resulting off-diagonal character sums; the zero-pair
  kernel has no analogous AFE shortening in `T` or `q`;
- the required level-aspect uniformity `q<=x^{1-eps}`, `T<=x` is absent
  from the central-value theorem;
- our product phase `e(hmr/q)` is not the character/Kloosterman kernel
  handled by the AFE/spectral estimates.
No proof.

## 3. Conrey–Iwaniec–Soundararajan: sixth-moment/combinatorial framework

Conrey--Iwaniec--Soundararajan (GAFA 2012) compute the sixth moment of
Dirichlet L-functions using the CFKRS/Ratios combinatorial framework and
Dirichlet-polynomial moment analysis.

Attempt on AC2:
- the method still begins with a functional equation/AFE for L-values;
- the zero-pair kernel has no central L-value multiplier or AFE;
- the combinatorial moment analysis assumes polynomial size lengths and
  diagonal pairings; it does not control the zero-pair Lorentzian kernel
  or the `q<=x^{1-eps}` uniformity.
No proof.

## 4. Variants (Bui--Heath-Brown, Topacogullari, Petrow--Young, function fields)

- Bui--Heath-Brown: variant of the fourth-moment AFE; same obstruction.
- Topacogullari: fourth moment of individual Dirichlet L-functions on
  the critical line (mentions `t`-aspect); closer to our height `T`, but
  it is an integral over `t` of a single character's L-value, not the
  zero-pair kernel across character pairs; no product congruence.
- Petrow--Young: fourth moment along a coset/Weyl bound; AFE and Weyl
  input again.
- Function-field analogues (Tamam, Florea): geometry/Weil works there;
  no transfer to integer Λ/μ.

## Outcome

The CSY methods are the closest rigorous diagonal/off-diagonal
fourth-moment templates, but they rely essentially on:
1. the approximate functional equation shortening `L`-values to
   Dirichlet polynomials;
2. central-value/critical-line integral structure;
3. character/Kloosterman/spectral estimates tied to polynomial lengths.

The AC2 zero-pair kernel has no AFE shortening, involves zeros at
variable height and a four-prime product congruence, and needs uniform
level-aspect `q<=x^{1-eps}`; none of these methods applies directly.
AC2 remains open.
