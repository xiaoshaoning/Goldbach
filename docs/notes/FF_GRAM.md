# Function-field analogue of the Gram-matrix top eigenvalue

Answer: **yes, there is one, and in function fields it is a finite algebraic number.**
Two objects must be distinguished: the *square* (Plancherel) Gram matrix, which
diagonalises exactly and whose top eigenvalue is a class mass; and the actual Li-Liu
Gram matrix with the archimedean `(1+s)^{-1}` boundary weight, which does not.

Scripts: `ff_gram.py` (ring + characters), `ff_classmass.py` (square Gram),
`ff_probe.py` (annulus Gram). All numbers below are outputs of those scripts.

## 1. Dictionary

| Z (Li-Liu)                               | F_q[t], modulus F monic, deg F = n            |
|------------------------------------------|-----------------------------------------------|
| even N                                   | F (any monic; "even" has no analogue for odd q)|
| (Z/N)^*                                  | G = (A/F)^*,  |G| = phi(F)                   |
| odd character chi(-1) = -1               | chi in dual(G) with chi(-1) = -1              |
| L(s,chi),  Re s = 1/2 + sigma            | L(u,chi) = sum_f chi(f) u^{deg f}, u = q^{-s}, |u| = q^{-1/2-sigma} |
| GRH(N)                                   | theorem (Weil: all zeros of L(u,chi) lie on |u| = q^{-1/2}) |
| strip sigma in (1/log N, 1/8)            | annulus q^{-5/8} < |u| < q^{-1/2} e^{-1/n}   |
| -L'/L(1/2+s,chi) = sum Lambda(n) chi(n) n^{-1/2-s} | -u L'/L(u,chi) = sum_f Lambda(f) chi(f) u^{deg f} = sum_m b_m(chi) u^m |
| phi(N), Lambda_N = sqrt(S(N) log^3 N / N)| phi(F), Lambda_F = sqrt(S_F(F)) n^{3/2} q^{-n/2} |
| Hardy space of the strip, boundary integral | holomorphic on annulus, boundary circle average |

`b_m(chi) = sum_{deg f = m} Lambda(f) chi(f)` is a power sum of the Frobenius roots:
`L(u,chi) = prod_j (1 - alpha_j u)`, `|alpha_j| = q^{1/2}`, `b_m = sum_j alpha_j^m`.
Verified numerically in `ff_probe.py`: for every case tested (q=3, n=2..6; q=5,
n=2..4), all roots of every L(u,chi) have modulus `q^{-1/2}` to machine precision.

## 2. The square Gram matrix diagonalises: top eigenvalue = largest +-class mass

Let G be any finite abelian group, E the subgroup of characters trivial on -1
(|E| = |G|/2), fix an odd character, so the odd characters are chi_0 alpha, alpha in E.
For a weight `a : G -> C` put

    G_{alpha, beta} = sum_{g in G} a(g) alpha(g) conj(beta(g))     (a group matrix).

**Identity.** The spectrum of G is `{ |E| (a(g) + a(-g)) : g in G/{+-1} }`; eigenvectors are
`alpha -> alpha(g)`.  (Elementary: Fourier transform on E, whose dual is G/{+-1}.)

Checks: exact match of all eigenvalues against the class masses for
N = 7, 8, 11, 12, 15, 24 (random complex a), and for all F_q[t] cases in
`ff_classmass.py` (`eig=classmass:True`, 11/11 cases).

Consequence: the top eigenvalue of this Gram matrix is **not** a spectral unknown. It is

    lambda_max = |E| * max_{g in G/{+-1}} A(g),   A(g) = sum_{f == +-g mod F} a_f,

i.e. the largest +-class mass of the coefficient sequence. Over Z the same identity reads
`lambda_max = |E| * max_{+-g} sum_{n == +-g mod N} a_n` — a Bombieri-Vinogradov-type
quantity, not a spectral one. With the Plancherel weight `a_f = Lambda(f)^2 |f|^{-1-2sigma}`
the FF class masses are computable by prime enumeration
(`a_f = Lambda(f)^2 q^{-(1+2sigma) deg f}`); truncated at deg <= D they are exact
up to a tail ~ sum_{d>D} d q^{-2 sigma d}.

Numbers (`||P_F|| = (2/phi(F)) lambda_max = max class mass`, ratio vs the dictionary
threshold `Lambda_F`; F = first monic irreducible of degree n; tail not included):

| q | n | D | sigma = 1/(n log q): ratio | sigma = 1/8: ratio |
|---|---|----|--------------------------|--------------------|
| 3 | 3 | 9 | 0.376 | 1.535 |
| 3 | 4 | 9 | 0.479 | 0.895 |
| 3 | 5 | 8 | 0.533 | 0.672 |
| 3 | 6 | 7 | 0.729 | 0.786 |
| 5 | 2 | 6 | 0.280 | 1.063 |
| 5 | 3 | 6 | 0.320 | 0.513 |

(sigma = 1/(n log q) is the transported `sigma_N = 1/log N`; the D-truncation is
inhomogeneous across rows, so the upward drift in n is not trustworthy beyond "ratio is
of order 1 and not obviously -> 0".)

## 3. The actual Li-Liu Gram matrix does not diagonalise

In Li-Liu the inner product carries the factor `|1+s|^{-2}`, so the coefficient kernel is
not diagonal in `n`: `K(n,m) ~ (nm)^{-1/2-sigma} e^{-(1+sigma)|log(n/m)|}`, and
`G_{chi,psi} = sum_{n,m} Lambda(n) Lambda(m) chi(n) conj(psi(m)) K(n,m)`. This matrix is
not a group matrix and the identity of §2 does not apply. In function fields the same
weight has no canonical analogue (it is the archimedean place); the natural replacement
is the annulus boundary average, which is diagonal in the degree m:

    G_{chi,psi} = sum_m (r_1^{2m} + r_2^{2m}) b_m(chi) conj(b_m(psi)),
    r_1 = q^{-5/8},  r_2 = q^{-1/2} e^{-1/n}.

`ff_probe.py` results (q = 3; M = 80 terms; effective rank = tr G / lambda_max):

| n | |E| | eff. rank | ||P_F|| | Lambda_F | ratio |
|---|-----|-----------|---------|----------|-------|
| 3 | 13 | 2.45 | 2.90 | 0.642 | 4.52 |
| 4 | 40 | 5.12 | 2.00 | 0.563 | 3.56 |
| 5 | 121 | 6.33 | 2.11 | 0.452 | 4.67 |
| 6 | 364 | 7.29 | 2.27 | 0.343 | 6.63 |
| q=5, n=3 | 62 | 3.55 | 1.39 | 0.393 | 3.53 |
| q=5, n=4 | 312 | 4.69 | 1.53 | 0.270 | 5.67 |

Effective rank is `~ n/2` (`1/(2 sigma_N log q)`), i.e. the **degree direction supplies
only ~n dimensions**, while `|E| = phi(F)/2 ~ q^n/2`. So the faithful annulus Gram matrix
is rank-poor, and the transported bound fails (ratio > 1, growing).

## 4. Reading

- In F_q[t] the Gram-matrix top eigenvalue is an exact finite object; no RH input is
  needed (Weil). In the square (Plancherel) case it equals `|E|` times the largest
  +-class mass — the function-field form of "Gram flatness" is a residue-class
  equidistribution statement, not a spectral one.
- The `(1+s)^{-1}` weight in the actual Li-Liu Gram is what destroys the group-matrix
  diagonalisation. Its FF analogue is degree-graded and carries only ~n effective
  dimensions; so the "large dimension" (flatness room ~ phi(N)/2) that over Z comes from
  the continuous log n frequency has no function-field shadow.
- Therefore: do not look for a function-field proof of the flatness of the *actual*
  Li-Liu Gram; there is no faithful FF analogue of it. What does have a FF analogue is
  the group-matrix part — and there the eigenvalue is explicit (class masses), so its
  size over F_q[t] is a counting problem about primes in +-classes mod F, which is
  provable there (Weil/GRH holds), not a new spectral phenomenon.
