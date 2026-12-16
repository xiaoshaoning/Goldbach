# Attempt at a period-uniform Hughes cofactor estimate

We inspect the exact factor coming from modulo k in Hughes
(arXiv:2612.15815, universal.tex) and try to reduce it.

## 1. Where the modulus dependence enters in the source

In the proof of Theorem 1 (for forms a1 n+b1, a2 n+b2), Hughes sets
e0=(a1,a2), a_i'=a_i/e0, Delta=a2'b1-a1'b2, N_i=a_i n+b_i, and rewrites
the sum over n as a sum over N1 in an interval of length ~a1 x:
    sum_{x<n<=2x} g(N1) f(N2) F_T(N2)
      = sum_{x1<N1<=2x1} g(N1) H_T(a2'N1-Delta),
where H_T(M)=1_{a1'|M}(fF_T)(M/a1') 1_{M/a1' == b2 (mod a2)}.

Two modulus-dependent losses appear for our AP forms a1=a2=k,
b1=a, b2=a+h:
(1) Change of variable length: x1=a1 x=k x.  The cofactor estimate (2.2)
    is stated for sums over a full interval x1<n<=2x1 and gives
    O(x1 L^{-A}).  In terms of the AP variable m<=x=N/k this is
    k * (N/k) L^{-A} = N L^{-A}; thus a factor a1=k appears when one
    insists on the progression length normalization x=N/k.
(2) The congruence indicator M/a1' == b2 (mod a2=k) is expanded to
    separate the divisor a and cofactor h of M/a1'=a h.  The direct
    character expansion for units modulo k uses ~k characters; Hughes
    writes total coefficient mass at most a2=k (handling nonunits by a
    sum over residues c and characters psi modulo a2).

So the naively tracked modulus factor is a1*a2 = k^2 (one k from the
interval rescaling, one k from the congruence expansion).

## 2. Reducing the character/coefficient mass to 3^{omega(k)}

For q=a2 squarefree (our moduli k are squarefree), the indicator
    1_{a h == b (mod q)}
can be separated into multiplicative weights in a and h with total
coefficient mass at most 3^{omega(q)}, uniformly in the size of the primes,
and without assuming (a h,q)=1:

For each prime p|q, factor the condition modulo p independently.
- If b != 0 mod p: necessarily p nmid a and p nmid h; over F_p^*,
      1_{a h == b (mod p)} = 1_{(a,p)=1}1_{(h,p)=1}
          (1/(p-1)) sum_{chi mod p} bar{chi}(b) chi(a) chi(h).
  The coefficients have total mass 1 (not p), and the unit indicators are
  local multiplicative factors on squarefree a,h.
- If b == 0 mod p: the condition is p|a or p|h:
      1_{p|a or p|h} = 1_{p|a} + 1_{p|h} - 1_{p|a}1_{p|h},
  a sum of 3 product-type local indicators (each expressible as a linear
  combination of multiplicative local functions on squarefree numbers).

Multiplying over p|q gives at most 3^{omega(q)} separable terms of
coefficient mass <=1 each, total mass <=3^{omega(q)}.  For q=k squarefree,
3^{omega(k)} is k^{o(1)} and, crucially, summing over k<=K with the 1/k
normalization gives
    sum_{k<=K} 3^{omega(k)}/k << (log K)^{O(1)},
so the average modulus-congruence cost is only a power of log K (not
polynomial K).  This improves the coefficient-mass factor from q to
3^{omega(q)} (and handles nonunit a,h and primes dividing q automatically).

## 3. The scale factor a1=k remains

Even after reducing the congruence-character mass to 3^{omega(k)}, the
factor a1=k from changing N1=a1 m+b1 (interval length k x instead of x)
remains.  Absorbing it into a final saving requires:
    k * 3^{omega(k)} L^{-A} <= L^{-c},
i.e. thresholds
    log x >= C (k * 3^{omega(k)})^{1/(A-c)}.
For polynomial k=N^{theta'} this requires A to grow like
log(k 3^{omega(k)})/log log x ~ theta' log N / log log N, unless one proves
a direct AP version of the cofactor estimate whose bound scales with the
number N/k of terms in one residue class rather than with the enclosing
interval length N.

## 4. What would remove the remaining scale factor

We would need a version of (2.2) directly for sums restricted to an
arithmetic progression:
    sum_{x<n<=2x, n==r (mod k)} g(a1 n+b1) Fb(fa n+nu)
with bound O(x L^{-A}) in terms of the AP length x (not kx), uniformly in
k,r and coefficients.  The current proof first transforms to the full N1
interval and loses the sparsity of the progression.  A direct proof would
have to run the band decomposition of g(a1n+b1) on the progression without
expanding over k characters, or use a large-sieve/AP version of the
amplifier estimate.

So the reduction to 3^{omega(k)} handles the congruence expansion, but
the rescaling/sparsity loss k remains; this is the precise period-uniform
obstruction in Hughes.
