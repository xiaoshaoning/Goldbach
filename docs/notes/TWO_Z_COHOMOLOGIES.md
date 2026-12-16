# Two Z-side cohomologies and their crosscut correspondence

In the function-field story we have two cohomologies:
(1) standard etale/Weil cohomology of the discriminant sheaf;
(2) our invented Mobius incidence homology (order complex of divisor
    intervals), mapped to (1) by the Stickelberger/crosscut map
    mu(f)=chi(Disc f).
On Z there should likewise be two corresponding objects.  We propose:

(A) Standard/analytic cohomology:
    - the de Rham/Cartier crystalline cohomology obtained by reducing
      Alpoge's CM/theta differential algebra D over F_p (finite-dimensional on
      modular curves; Frobenius weights; GRH-type purity), together with
    - the Weil explicit-formula Hermitian/finite-compression side (zeros of
      zeta/Dirichlet L-functions; Alpoge--Furman finite compression G, Gabor
      frame, trace/HS second moment), which supplies the zero-side weight
      (zeros on Re=1/2 under GRH) and prime-side explicit formula.

(B) Invented incidence cohomology:
    - integer divisor order complex Delta(P_n), reduced chi=mu(n);
    - exterior algebra Lambda^*(V) on prime symbols e_p, with prime
      suspension T_p(e_m)=e_p wedge e_m=[pm], log operator L(e_p)=log p e_p,
      and Alpoge D/Cartier on q-graded version.

## The crosscut map (multiplicative/Mellin side)

Define a linear functional/Mellin character on squarefree basis elements:
    rho_s([m]) = m^{-s}   for squarefree m.
This extends linearly from the exterior incidence homology to Dirichlet
series (it is multiplicative on coprime disjoint prime supports; it is not
an algebra homomorphism on the exterior algebra itself because e_p wedge
e_p=0 whereas p^{-s}p^{-s} != 0, but it is a linear crosscut map on the
homology basis).

Under rho_s:
- the global Mobius class V = prod_p (1-e_p) maps to
      rho_s(V) = prod_p (1-p^{-s}) = 1/zeta(s);
  its poles are the non-trivial zeros of zeta(s) (on Re s=1/2 by GRH).
- prime suspension T_p (wedge by e_p) maps to multiplication by p^{-s}
  on supports with p not dividing m (and to 0 if p divides m, matching
  exterior duplicate cancellation).
- the log operator L maps to -d/ds:
      rho_s(L[m]) = log(m) m^{-s} = -(d/ds) rho_s([m]).
- L T_p = T_p(L+log p) maps to the derivation/product relation
      (-d/ds)(p^{-s} m^{-s}) = p^{-s}(-d/ds)(m^{-s}) - (log p)p^{-s}m^{-s}.
- Alpoge D/Cartier on the q-graded complex remains a separate additive
  grading (eigenvalue m), with mod-p kernel q^{pm}.

Thus the crosscut map sends incidence homology to the Mellin/Dirichlet
side, where zeta zeros (standard cohomology weights Re=1/2) appear as
poles of rho_s(V).  This is the cleanest Z analogue of Stickelberger's map:
Euler characteristic/orientation mu -> Dirichlet character/Mellin pole.

## Obstruction 1: additive convolution n+(N-n)=N

The Mellin/Dirichlet crosscut encodes **multiplicative** convolution
(coeff of product of Dirichlet series = Dirichlet convolution), whereas
Goldbach uses **additive** convolution:
    sum_{n+m=N} Lambda(n) mu(m).
Additive convolution would require power-series/circle Fourier transform
    A(q)=sum Lambda(n)q^n,  M(q)=sum mu(m)q^m,
coefficient of q^N in A(q)M(q), not the Dirichlet series product
(-zeta'/zeta)(s)*(1/zeta(s)) (that product gives Dirichlet convolution
sum_{d|N} Lambda(d)mu(N/d)).
No standard zeta/etale cohomology object has Frobenius trace equal to
additive convolution; the FF proof uses trace-sheaf convolution via
Grothendieck six functors on the affine line, which has no Z analogue
without the missing sheaf F_mu.  This is the exact crosscut failure for
the additive Goldbach correlation.

## Obstruction 2: prime powers and Lambda

The exterior model kills e_p^2=0, so it captures squarefree mu but not
prime powers p^k; Lambda is supported on prime powers and requires a
symmetric/divided-power sector in addition to the exterior sector.  In the
FF order complex, non-squarefree f gives contractible/zero Euler, while
Lambda is handled by a separate divisor identity (Lambda=-1*mu deg/log).
Over Z the natural enlargement is a graded-commutative/divided-power
algebra with p^k stamps, or a bicomplex of exterior (mu) and symmetric
(prime-power) generators; then the Euler product can also produce
-zeta'/zeta(s) via the log derivative.  This sector is not yet built with
D/Cartier and does not resolve the additive convolution.

## Summary

Z has two candidate cohomologies parallel to FF:
- (A) standard/analytic: Alpoge D de Rham/Cartier and Alpoge--Furman
  Weil-form finite compression (zero-side weights Re=1/2);
- (B) invented: integer divisor order-complex/exterior homology.

The crosscut map rho_s([m])=m^{-s} is explicitly built:
  V=prod(1-e_p) -> 1/zeta(s);  T_p -> p^{-s};  L -> -d/ds;
  zeros of zeta = poles of rho_s(V) (GRH weights).
It succeeds for multiplicative/Euler-product structure, and provides a
genuine Z counterpart of Stickelberger's crosscut.

It fails for the two features needed for Goldbach/twin:
  1. additive convolution n+(N-n)=N (needs power-series/circle/Fourier or
     a trace sheaf with six-functor convolution; Dirichlet Mellin gives
     multiplicative convolution instead);
  2. prime powers/Lambda (needs symmetric/divided-power sector beyond the
     exterior squarefree model).

These are the precise Z analogues of the remaining FF-to-Z gaps.
