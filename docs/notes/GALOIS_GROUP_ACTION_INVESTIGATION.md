# Galois group action, SGA/Grothendieck, and the remaining gaps

Question investigated: the function-field proof uses Frobenius/Galois action
and cohomology (Stickelberger discriminant character, Deligne purity,
vanishing cycles, six-functor trace formalism). Could the remaining gaps over
Z be approached through Gal(\bar Q/Q) and Galois representations? We separate
what is genuinely group-theoretic from what remains analytic/statistical.

## 1. What Galois action does in the function-field proof

Let F_q be a finite field with q=p^E and let Frob_q generate the procyclic
group Gal(\bar F_q/F_q). For a monic polynomial f in F_q[t], the roots of f
are permuted by Frob_q, and:
- mu(f) (for squarefree f) is the sign of the permutation of roots; via
  Stickelberger this is a quadratic character of the discriminant of f;
- the substitution f=r+s^p makes the derivative independent of s, so the
  Frobenius action on this family reduces to a Dirichlet character in s;
- cohomology of the corresponding sheaf on A^1 carries a pure Frobenius
  action of weight w, and Deligne's Weil bound produces square-root
  q^{d/2} cancellation (SGA/Grothendieck trace formalism and Weil II).

Two special facts are decisive:
1. Frob_q is a single topological generator (up to powers), so "Frobenius
   eigenvalue" has a canonical meaning and purity is a uniform algebraic
   weight bound.
2. The base scheme is of finite type over a finite field, so integral
   cohomology is finite-dimensional and the Lefschetz trace formula applies
   to short character sums.

Neither fact exists over Q.

## 2. Gal(\bar Q/Q): finite abelian quotients and characters

For Z the finitely many characters that appear in Dirichlet L-functions are
the characters of finite abelian quotients
    Gal(Q(zeta_q)/Q) = (Z/qZ)^x.
Thus:
- a Dirichlet character chi mod q is a 1-dimensional Galois representation of
  an abelian quotient of Gal(\bar Q/Q);
- averaging over all moduli q<=Q is an average over finite abelian quotients
  of conductor <=Q;
- the residue a mod q labels an *individual automorphism* sigma_a in
  (Z/qZ)^x, and
      F_q(x,T;a) = sum_{chi1,chi2} conj(chi1(a))chi2(a) K(chi1,chi2)
  is the Fourier transform of the character-pair kernel on that abelian group;
- averaging over a gives the diagonal character sum, while max_a is a maximum
  over all automorphisms in the quotient.

Crucial group-theoretic point: (Z/qZ)^x is abelian, so every conjugacy class
is a singleton. Galois conjugation cannot map a to another residue a' and
average it away. In the FF case the relevant Frobenius cosets could be summed
by Chebotarev/conjugacy; in the cyclotomic abelian quotient there is no such
conjugacy collapse. Consequently:
- diagonal/average bounds correspond to the identity/orthogonality part of
  the Galois group;
- max_a is an l^infinity bound on the Fourier side, not an invariant of the
  representation. Large sieve gives l^2 over a; extracting max_a is the
  OFF-CHAR gap.
This is a representation-theoretic explanation of why "average over
characters" cannot control fixed a.

## 3. Why absolute Galois action does not supply Frobenius purity over Q

The group Gal(\bar Q/Q) has no canonical Frobenius element: for each prime p
there is only a conjugacy class Frob_p, and the choice depends on a prime
above p. This has several consequences.

### 3.1 No finite-field Frobenius weight bound
For a variety over a finite field, every eigenvalue of Frob_q on H^i is an
algebraic number of absolute value q^{i/2} (Deligne). Over Q, an l-adic
Galois representation rho: Gal(\bar Q/Q)->GL_n(Q_l) assigns to each Frob_p a
conjugacy class; the valuations of its eigenvalues at all places are governed
by the Hodge-Tate weights and the Fontaine-Mazur/Langlands conjectures, not by
a single norm bound. For a 1-dimensional character, rho(Frob_p) has absolute
value 1 for p unramified (a cyclotomic character value), so Frobenius traces
are bounded trivially; the analytic difficulty of prime distribution lies in
the *zeros of L(s,rho)*, not in Frobenius eigenvalue size. GRH is precisely
the missing zero-location statement, and pair correlation of zeros is finer
still.

### 3.2 Arithmetic surface vs finite-field curve
SGA and Grothendieck's six functors give a trace formula for schemes of finite
type over a field. The arithmetic surface Spec Z is not of finite type over a
finite field; its closed points have residue fields F_p of varying
characteristic, and there is no base Frobenius endomorphism. One can use
Arakelov intersection theory or the Langlands trace formula, but neither gives
a finite-dimensional cohomology with pure weight bounds for the polynomial
sums in Goldbach/twin problems. The sections x and N-x intersect on an
arithmetic surface, but their intersection multiplicity counts all prime
powers with archimedean weights; extracting exact prime pairs requires
zero-free regions/spectral input, not just an intersection number.

### 3.3 mu is not a finite-dimensional Galois trace
For f in F_q[t], mu(f) is the sign of the Frobenius permutation of the roots
of a *single polynomial*. For integer n, mu(n) is the sign of the multiset of
prime factors of n; it is not the trace of a fixed finite-dimensional Galois
representation evaluated at a single Frobenius element. Equivalently,
1/zeta(s) has an infinite Euler product over all primes, while an Artin
L-function L(s,rho) for a finite-dimensional Galois representation rho has
only finitely many local factors per prime degree; no finite-dimensional
Galois representation has L(s,rho)=1/zeta(s) (or coefficients mu(n)).
Modeling mu through exterior powers of prime symbols (our order-complex /
exterior-homology attempts) produces an infinite-dimensional complex with
unbounded Betti numbers and no Frobenius weight bound. Thus a
Gal(\bar Q/Q)-representation route cannot replace the missing
finite-conductor coprime-restricted Lambda x mu estimate.

### 3.4 Two-point correlations are not traces of individual representations
AC2 and twisted EH_mu concern products of two L-function values or two
multiplicative weights. Expanding in characters expresses single-prime
correlations/zeros through individual Artin L-functions, but pair correlation
involves products chi1*chi2 or shifted n+m=N; this is a second moment over a
family of Galois representations, not a trace of one fixed representation.
Even for GL1 the required statement is Montgomery/KLM pair correlation; for
non-abelian Artin representations it would additionally require GRH and
pair correlation for non-abelian L-functions, far beyond current Langlands
technology.

## 4. Can non-abelian Galois groups help?

There are natural non-abelian Galois representations attached to automorphic
forms (GL2 modularity), Frobenius traces a_p, and Chebotarev distribution of
Frobenius conjugacy classes. They provide:
- square-root bounds for sums of Frobenius traces over primes *averaged over
  primes in a spectral family* (via automorphic L-functions and trace formula);
- equidistribution in conjugacy classes of finite Galois groups (Chebotarev).

But neither controls:
- short additive intervals p+q=N (needs circle/spectral methods, not just
  equidistribution of Frobenius classes);
- mu(n) correlations (mu is not Frobenius trace, as above);
- max_a over abelian cyclotomic automorphisms (abelian group has singleton
  conjugacy classes; non-abelian extensions attached to N could mix residues,
  but Goldbach/twin equations do not impose a splitting condition in such an
  extension, so Chebotarev does not apply).
One can artificially impose Chebotarev conditions on p,q, but that restricts
to subsets of primes rather than proving existence for every N; it cannot
replace the two-point/Mobius cancellation.

## 5. Relation to anabelian geometry and SGA?

Grothendieck's anabelian program and the section conjecture show that Galois
groups encode arithmetic geometry, but they are qualitative/algebraic and say
nothing about analytic cancellation of prime counts or Möbius sums. SGA's
sheaf-theoretic operations work over a base; to use them over Z one needs a
category of sheaves on Spec Z with Frobenius-like trace weights:
- the unramified/ramified lisse sheaves coming from Galois representations
  have cohomology controlled by automorphic L-functions;
- the sheaf whose trace is mu is not lisse of finite rank or finite conductor;
- the sharp cutoff T and growing modulus q require uniformity over families,
  which even for finite-field sheaves is the hard part (seen in our exact
  threshold residual).

Therefore, importing Galois action from SGA/Grothendieck explains the
mechanism of the function-field proof and organizes the abelian character
side over Z, but does not resolve AC2/OFF-CHAR or twisted EH_mu.

## 6. Summary of what Galois theory does and does not give

| Object | Galois/cohomological input | What is missing |
|---|---|---|
| FF mu(f), Lambda(f) sums | Frobenius permutation, discriminant character, Deligne purity on A^1_{F_q} | nothing (FF proof works, modulo exact-threshold boundary constants) |
| Dirichlet characters mod q | 1-dim chars of Gal(Q(zeta_q)/Q), Fourier transform on (Z/q)^x | pair correlation of zeros and max_a over singleton conjugacy classes |
| AC2 / OFF-CHAR | abelian character decomposition; average over a = Galois average | l^infinity/max_a bound and off-diagonal character pairs; no Frobenius purity over Q |
| Twisted EH_mu | mu is not finite-rank Galois trace; exterior model infinite-dimensional | finite-conductor sheaf/purity or a new analytic estimate; growing modulus/shift |
| Goldbach equation p+q=N | arithmetic surface intersection / circle method | Frobenius trace formula over Spec Z with archimedean/zero control |
| Non-abelian Artin/Langlands | Chebotarev/conjugacy average, automorphic trace formula | uniform short additive correlations and Mobius cancellation; GRH/pair correlation for Artin L-functions |

## 7. Possible modest Galois-inspired directions

1. **Group Fourier reformulation of AC2.** Treat F_q(x,T;a) as a function on
   G_q=(Z/qZ)^x. The diagonal average and max_a are the l^1/l^infinity
   extremes of a group Fourier transform. A deterministic bound on max_a would
   follow from a bound on the Fourier l^1 norm (sum over chi1!=chi2 of |K|)
   or from an uncertainty/spectral-gap property of G_q. But G_q is abelian and
   non-expanding; uncertainty principles only reproduce the l^2/phi loss, and
   the required cancellation is exactly OFF-CHAR.
2. **Non-abelian modulus average.** Replacing (Z/q)^x by a non-abelian
   Galois group of an extension K/Q could create conjugacy classes larger than
   one, but the Goldbach/twin equations are not Frobenius splitting conditions
   in K; imposing such conditions changes the problem rather than solving it.
3. **Langlands/Artin formulations.** For AC2 only abelian chars are needed, so
   non-abelian Langlands is unnecessary overhead; for twisted EH_mu no finite
   Galois representation has trace mu.
4. **Exterior/order-complex model.** We have an exact combinatorial model
   whose Euler characteristic gives mu(n) and whose prime suspension satisfies
   D T_p = p T_p D; but it lacks a small-model purity bound and additive
   convolution, matching the obstruction above (unbounded Betti/finite
   conductor vs infinite prime complexity).

## 8. Verdict

The absence of a Frobenius generator, purity, finite-dimensional trace sheaf
for mu, and conjugacy averaging for the abelian cyclotomic quotient is not a
minor technical inconvenience: it is the structural reason the FF proof does
not transfer to Z. Gal(\bar Q/Q) explains the local/character bookkeeping and
the failure of naive averaging, but it does not by itself prove any of the
open analytic inputs. Any genuine advance must either:
- build a new finite-conductor trace/cohomology object over Z with controlled
  weights and additive convolution (currently missing), or
- prove the analytic pair-correlation/OFF-CHAR and twisted EH_mu bounds by
  circle/spectral/large-sieve methods beyond current technology.
