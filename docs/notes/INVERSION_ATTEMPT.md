# Inverting one cancellation mechanism: Poincare/Verdier duality

Idea: instead of applying Deligne's trace bound directly to
    S(Q) = sum_{h in M_D} mu(Q-h) = Tr(Frob | H_c^*(U, L)),
where `U=A^D \ {Disc(Q-h)=0}` and `L` is the rank-one quadratic
discriminant sheaf, invert the cohomology using Poincare/Verdier duality
and the functional equation of the double-cover L-function, hoping that
the dual (ordinary cohomology / inverse Frobenius) gives a smaller trace
or a cancellation.

## 1. Duality identity

Let `dim U = D`, and `L^∨=L` (quadratic character is self-dual), with
Tate twist `(D)`.  Verdier duality gives
    H_c^i(U, L)^∨ ≅ H^{2D-i}(U, L)(-D).
Equivalently the Frobenius eigenvalues on `H_c^i` and on `H^{2D-i}`
are paired by `λ -> q^D/λ`, with a root number `ε = ±1`:
    S(Q) = sum_i (-1)^i Tr(Frob | H_c^i(U,L))
         = ε q^D * sum_i (-1)^i Tr(Frob^{-1} | H_c^i(U,L)) = ε q^D * \bar{S(Q)}
(using `L` self-dual and `S(Q)` real/rational).  This gives only the
functional equation/root number, not an upper bound.  Absolute values
of paired eigenvalues are unchanged (`|λ|=q^{D/2}` in middle
cohomology), so the Betti bound
    |S(Q)| <= b_c(U,L) q^{D/2}
is identical under duality.

## 2. Dual (ordinary) cohomology

By duality, bounding `H_c^*` is equivalent to bounding `H^*(U,L)`; the
same Betti numbers `b_i(U,L)` occur in complementary degrees.  Thus
switching compact to ordinary cohomology cannot reduce `b_c ~ (2d)^D`
from Pan-Zhang-Zhang/Hu-Teyssier.  The `D=1` hyperelliptic case is
self-dual with `H^1` dimension `2g`; duality fixes the pairings
`λ_i λ_{2g+1-i}=q`, but does not force cancellation between different
pairs, and `|S|~(2g)√q` remains.

## 3. Lefschetz-trace inversion

From the Lefschetz trace formula,
    S(Q) = #{(h, y) : y^2=Disc(Q-h)} - #A^D(F_q)
(counting the double cover with sign).  Poincare duality is equivalent
to the standard functional equation of the zeta function of the double
cover; writing `S(Q)` via inverse Frobenius gives the same finite point
count.  No linear-algebraic inversion can turn a sum of `(2d)^D`
Frobenius eigenvalues of equal absolute value into a small bound
without additional information about their phases.

## 4. Inverting the dual trace via characters?

One could try to express `S(Q)` as a trace in a dual representation
(e.g. Fourier transform of `L`), hoping for smaller rank.  For
`L=χ(Disc)`, Fourier transform in one coefficient variable turns
`χ(P(w))` into a sheaf whose rank is controlled by the number of critical
points of `P` in that variable, degree `<=2d`; iterating over `D`
variables gives rank growth `d^D` again (same Betti scale).  The sheaf
is not of bounded rank uniformly in `d`, so the dual route recovers the
same obstruction.

## 5. Dual large-sieve variant (related inversion)

A different inversion is to dualize the incidence operator `B`:
    S2 = ||B w||^2 = sup_{||alpha||_2<=1} |<alpha, B w>|^2.
The dual vector is a divisor-sum function
    g_alpha(y) = sum_{k in K_e, k|y} alpha_k.
Mobius inversion on the divisor lattice writes `g_alpha = 1 * h_alpha`
with `h_alpha = mu * alpha`; the dual norm is exactly the norm of
`w -> <w, g_alpha>` (the original S2).  The dual divisor-sum space is
not diagonalized by characters of the polynomial monoid, and the
fixed endpoint `F` breaks multiplicative separation; no simpler dual
bound results (the standard all-class large sieve supplies only the
unweighted diagonal, losing `q^{e/2}`).

## Conclusion

Poincare/Verdier inversion preserves the Frobenius eigenvalue absolute
values and the Betti dimension `(2d)^D`; functional equation gives only
root numbers.  Fourier/dual-sieve inversions either recover the same
`d^D` rank or the same one-class incidence norm.  Thus inverting a
standard mechanism does not produce the missing uniform phase
cancellation; a genuinely new trace/two-point estimate is still
required.
