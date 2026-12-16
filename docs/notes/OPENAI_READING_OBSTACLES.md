# Reading OpenAI two-point paper against the four Z obstacles

Source: `refs/openai_two_point/final.txt` (OpenAI, "Ordinary two-point
correlations of multiplicative functions", 24 Sep 2026).  We extract the
techniques analogous to our built correspondence and check what they can
do for obstacles 1-4.

## 1. Independent residue space vs exterior prime homology

Section 2.4/3 compares an integer average with an **independent residue
space**: prime divisibility conditions are replaced by independent random
variables modulo a finite set of primes; the integer average is coupled to
the independent model by a finite-residue comparison using bounded
independence / Boolean circuits (Lemma 3.1).

This is the closest OpenAI analogue of our exterior/prime-symbol model:
- our exterior algebra Lambda^*(V) has e_p symbols with mu(n)=(-1)^{deg};
- OpenAI's independent residue model similarly treats prime residue
  coordinates independently, then compares back to integers.

Difference/obstruction:
- OpenAI's comparison requires t-wise independence with depth
  t ~ L^{C1} at size e^{L^{17}}, forcing A>=1000 (optimistically A>22)
  and L=(log X)^{1/A}.  The product of t moduli is e^{tL}, so for A=1
  (needed for polynomial shift/modulus) it exceeds X; no uniformity for
  growing coefficients is asserted (their Theorem 1.1 explicitly says
  "no uniformity for coefficients growing with X").
- Thus the same bounded-independence comparison cannot give our growing
  modulus/shift (obstacle 3) or an absolute cohomology for mu (obstacle 1).

## 2. Prohibited words / positive paths vs our incidence chains

Sections 4-7 build a divisor graph, center/delete small edge mass, and
count words avoiding prohibited paths; a trace estimate counts surviving
assignments after arithmetic savings (Sections 5-7).  Part II uses
first-visit trees, connected activity, and a conditional cylinder sieve
(Sections 13-16).

Parallel to our object:
- our integer divisor order complex Delta(P_n) has chains d_1|...|d_k
  whose reduced Euler characteristic is mu(n);
- OpenAI's paths/words in the prime-edge graph play the role of chains,
  with sign/parity cancellation through closed-word/trace counts.

However their graph estimate is for **fixed** affine forms and cutoff X;
the word size M=e^{103L}, block averaging M > h e^{100L} enforces the
sub-polynomial shift cap log h < cL.  It does not construct a finite pure
cohomology or a uniform family over growing moduli.

## 3. Spectral transfer / singular-value moment

Section 8.1, Lemma 8.1: for self-adjoint edge operators B_1,...,B_N on a
finite-dimensional Hilbert space (not assumed commuting), a transfer lemma
bounds an averaged matrix element of sum B_i by max{a,b,(B)}.
Section 17.1 averages the singular-value moment
    Tr(M_k M_k^*) = sum Mk(x_j,y_{j-1}) Mk(x_j,y_j)
of a non-self-adjoint directed edge matrix.

Parallel to our:
- S2 = ||B w||^2 = D + Off random-sign / Gram matrix;
- Alpoge--Furman finite compression HS norm ||G||_HS^2;
- our incidence boundary matrix and Hodge Laplacian.

Potential tool: spectral transfer and singular-value moments can bound
operator norms/second moments of edge matrices without commutativity.
But in OpenAI the matrix entries are computable from prime/bilinear
savings; in our incidence complex the analogous matrix entries involve
integer mu/divisor chains with no prime-side formula.  Applying Lemma 8.1
to the exterior prime-suspension operators T_p (or to incidence boundary
matrices) gives local spectral bounds but does not evaluate the
alternating Euler trace or produce a small model.

## 4. Affine/progression restriction (Part III)

Proposition 18.4 permits fixed residue classes modulo each fixed positive
integer l (and fixed affine coefficients a1,a2,b1,b2).  This matches our
obstacle 4 observation: the method handles fixed modulus/character but
not growing modulus k<=N^{theta'} or max_a over residues; the constants
depend on the fixed forms/modulus.

## 5. Conclusion of reading

OpenAI two-point provides:
- independent-residue finite compression (parallel to exterior prime
  symbols),
- path/word trace counts (parallel to incidence chains),
- spectral transfer / singular-value moments (parallel to our S2/HS
  second moment).

It confirms structurally (rather than resolving) obstacles 1,3,4:
- bounded-independence comparison forces sub-polynomial coefficients;
- no growing modulus/shift uniformity;
- no finite pure trace sheaf/cohomology for integer mu.

The most transferable technical lemma is the spectral transfer Lemma 8.1 /
singular-value moment method, which could be tested on the incidence
boundary / prime-suspension matrices, but no route to prime-side
evaluation of the alternating mu trace was found.
