# Attack notes (2): weakenings of EH_Λ(θ>1/2) and the BDHT second-moment barrier

Date 2026-12-15.  Follows Z_ATTACK.md / PLAN_Z_TENSOR.md / TENSOR_IMITATION.md.

We attempt the two open Z-side inputs: (1) EH_Λ(θ) for some θ>1/2; (2) linear forms
in μ.  The outcome: a precise weakened form of (1) that is sufficient for the
Huang–Li transfer, and an exact restatement of what it costs in the classical
second-moment language (a power saving in the off-diagonal of the Barban–
Davenport–Halberstam sum).  Neither is provable with current tools; the
calculation pinpoints the barrier.

## 1. What the transfer actually needs from EH (FF notation)

In the FF transfer (ff_goldbach_note.tex, step (2)), the Cauchy–Schwarz bound is
\[
 E_1 \ \ll\ X^{1/2}\Bigl(\sum_{\deg z\le R}\frac{\tau_3(z)^2}{\ph(z)}\Bigr)^{1/2}
 \Bigl(\sum_{\deg z\le R}\max_{(a,z)=1}|D_z(a)|\Bigr)^{1/2}
\]
with  $R=\theta n+2B_0$ and $D_z(a)=\sum_{\deg x<n,\,x\equiv a(z)}\Lambda(x)-X/\ph(z)$.
The first bracket is $n^{O(1)}$.  Let $V=q^{n(1-\theta)}$.

Observation (single class).  In the actual expansion of $S_1$ the class for modulus
$z=[b^2,d]$ is the fixed class $a\equiv F \pmod z$ (not all $a$).  So the max over $a$
may be replaced by the class of $F$ — but since the theorem must be uniform over all
monic $F$ of degree $n$, and $F\bmod z$ runs over all invertible classes as $F$ varies
(for $\deg z<n$), uniformity in $F$ restores the max.  No weakening is gained.

## 2. Almost-all-moduli EH

For $0<\eps<1/2$, call $\mathrm{EH}(\theta;\eps)$ the statement:
there is $\delta>0$ such that for all large $n$, with $R=\theta n$,
\[
 \sum_{\substack{\deg z\le R\\ z\ \text{good}}}\ \max_{(a,z)=1}|D_z(a)|
   \ \ll\ q^{\,n-n\theta\delta},
 \qquad
 \#\{\text{bad }z:\deg z\le R\}\ \ll\ q^{\,n(1/2-\eps)} .
\]

Lemma 1.  $\mathrm{EH}(\theta;\eps)$ implies the transfer estimate $E_1=o(q^n)$
(i.e. Goldbach follows as before).

Proof.  Write the second bracket as a sum over good and bad moduli.  For a bad
modulus, the Weil bound for Dirichlet L-functions in $\F_q[t]$ gives
$|D_z(a)|\ll (\deg z)\,q^{n/2}\,n^{O(1)}$ (individual character bound; $O(1)$
characters per class).  Hence
\[
 \sum_{\deg z\le R}\max_a|D_z(a)|\ \le\ q^{\,n-n\theta\delta}
   + q^{\,n(1/2-\eps)}\,q^{n/2}\,n^{O(1)}
   \ \ll\ q^{\,n-\eta n}
\]
for some $\eta>0$.  Substituting into $E_1$ gives
$E_1\ll q^{n/2}n^{O(1)}q^{n(1-\eta)/2}=q^{n(1-\eta/2)+O(\log n)}=o(q^n)$.
QED.

So the full max-sum over all moduli is not needed: an exceptional set of
$q^{n/2-\eps n}$ moduli is affordable (each contributes at most $q^{n/2}$).

## 3. The second-moment form and its exact cost

Fix $\theta\in(1/2,1)$ and put $Q=x^\theta$ (Z notation; $x\leftrightarrow q^n$).
The Barban–Davenport–Halberstam (BDHT) theorem is
\[
 \sum_{q\le Q}\sum_{(a,q)=1}\Bigl|\psi(x;q,a)-\frac{x}{\ph(q)}\Bigr|^2
   \ \le\ C\,x\,Q\,\log x + O_A(x^2\log^{-A}x) \qquad (Q\le x).
\]
The "diagonal" part of the left side is
$\sum_{q\le Q}\sum_{n\le x,(n,q)=1}\Lambda(n)^2 \asymp x Q\log x$:
that is, BDHT has exactly the size of the diagonal term, with no saving.

Suppose we had a saving $\gamma>0$, i.e.
\[
 \mathrm{SM}(\theta,\gamma):\quad
 \sum_{q\le Q}\sum_{(a,q)=1}|D(q,a)|^2\ \ll\ x^{1+\theta-\gamma},
\]
and let $V=x^{1-\theta}$.  If a modulus $q$ is bad in the sense of §2
($\max_a|D(q,a)|>V$), then $\sum_a|D(q,a)|^2>V^2$ and hence
\[
 \#\{\text{bad } q\}\ \ll\ \frac{x^{1+\theta-\gamma}}{x^{2-2\theta}}
   \ =\ x^{3\theta-1-\gamma}.
\]
To have $\#\mathrm{bad}\le x^{1/2-\eps}$ we need
\[
 3\theta-1-\gamma\ \le\ \tfrac12-\eps
 \quad\Longleftrightarrow\quad
 \gamma\ \ge\ 3\theta-\tfrac32+\eps
 \quad\Longleftrightarrow\quad
 \gamma\ \ge\ 3(\theta-\tfrac12)+\eps .
\]
For $\theta=\tfrac12+\delta$: need a saving $x^{-(3\delta+\eps)}$ below the diagonal
(BDHT main term) in the second moment.

What GRH gives: $|S(x,\chi)|\ll x^{1/2}\log^2x$, hence
$\sum_a |D(q,a)|^2\asymp \ph(q)^{-1}\sum_\chi|S(x,\chi)|^2\ll x\log^4x$ per modulus;
summing over $x^\theta$ moduli gives $\le x^{1+\theta}\log^4x$: the same order as
the diagonal.  GRH gives no saving.  The "large sieve" of the trivial/Parseval type
gives for each modulus $\asymp x\log x$ summed over $q$: exactly $x^{1+\theta}\log x$.
Hence:

Claim (barrier restatement).  The almost-all-moduli EH needed by the Goldbach
transfer is equivalent (up to $\log$ factors) to a power saving
$x^{-(3\delta+\eps)}$ in the off-diagonal part of the BDHT second moment at level
$Q=x^{1/2+\delta}$; equivalently, to a large-sieve inequality
$\sum_{q\le x^\theta}\max_a|D(q,a)|\ll x^{1-\eta}$.  Both are open: the classical
BDHT theorem has no such saving, and the trivial large sieve/Parseval argument
only recovers $\theta<\tfrac12$.

## 4. Why the off-diagonal does not move (attempt)

Expanding the square:
\[
 \sum_{q\le Q}\sum_{a}\Bigl(\sum_{n\equiv a}\Lambda(n)\Bigr)^2
 = \sum_{q\le Q}\ \sum_{\substack{n,m\le x\\ q\mid(n-m)}}\Lambda(n)\Lambda(m).
\]
Diagonal $n=m$: $\sum_{q\le Q}\sum_{n\le x}\Lambda(n)^2 \asymp x Q\log x$ (the
BDHT main term).  Off-diagonal: $\sum_{0<|h|\le x}\sum_{n\le x}\Lambda(n)\Lambda(n+h)
\#\{q\le Q:q\mid h\}$.  Since $\#\{q\le Q:q\mid h\}=\tau(h;Q)$ can be as large as
$\tau(h)$, bounding this needs cancellation of the additive correlations
$\sum_n\Lambda(n)\Lambda(n+h)$ in average over $h$ — the same difficulty as the
off-diagonal of the Barban–Davenport–Halberstam argument; the classical Vaughan
identity + large sieve evaluates the diagonal but its cross terms are what stop
BV at $\theta<1/2$.  With the mean over $h$ weighted by $\tau(h;Q)$ one can remove
the weight by Cauchy–Schwarz in $\tau$, but the resulting moment
$\sum_h \tau(h)^2\bigl|\sum_n \Lambda(n)\Lambda(n+h)\bigr|$ is a four-prime
correlation, not accessible.  We found no way to save $x^{-(3\delta+\eps)}$.

Remark (fixed-class versions).  The Bombieri–Friedlander–Iwaniec theorem (fixed
residue class, well-factorable weights) reaches $\theta>1/2$ at the price of
(i) dropping the max over $a$ (fixed class), (ii) replacing $|D|$ by weights
factorable in $(q,d)$; our transfer uses all classes and the absolute value, and
the Cauchy–Schwarz weight $\tau_3(z)^2/\ph(z)$ is not of well-factorable shape
in the needed form.  Zhang/Maynard results beyond $1/2$ hold for moduli with
convenient divisors; they do not cover the full sum over $z\le q^{R}$ either.

## 5. Linear forms in μ: what we can say

The Huang–Li route also needs the twisted hypothesis (FF-dEH_μ / dEH_μ^h).  Over
Z the analogous sum is a two-point correlation of the type
\[
 \sum_{k\le x^{\theta'}} \Bigl|
 \sum_{x\le X,\, x\equiv F(k)} \Lambda(x)\,\mu(F-x) - \frac{1}{\ph(k)}\sum_{x\le X}\Lambda(x)\mu(F-x)
 \Bigr|.
\]
The same Cauchy–Schwarz structure applies: the inner discrepancy is bounded
individually via GRH for a fixed k (additive characters, not multiplicative
characters in μ), and the twisted version beyond 1/2 would need cancellation of
$\Lambda\cdot\mu$ correlations.  Two-point correlations of μ with affine-linear
forms are now resolved for fixed affine forms and fixed coefficients (OpenAI
2026; Lichtman 2026), but not with growing shift/modulus, not $\Lambda\times\mu$,
and not with arbitrary log powers; the characteristic-p identity
$\mu(r+s^p)=$ quadratic character of a shift (Sawin–Shusterman Lemma 3.2) has no
Z analogue (no derivation/invariant differential; see Z_ATTACK.md §1–2).  See
LITERATURE_2026.md sec. 5 and OPENAI_THRESHOLD.md for the non-uniformity.
No new reduction found here.

## 6. Conclusion

- Sufficient weakened input: EH_Λ(θ) for all but $x^{1/2-\eps}$ moduli at level
  $x^{1/2+\delta}$, or equivalently a power saving $x^{-(3\delta+\eps)}$ in the
  off-diagonal of the BDHT second moment.
- Cost: exactly the square-root barrier; GRH and BDHT/Parseval leave it untouched.
- Twisted μ input: open two-point correlation; no char-0 imitation of the
  characteristic-p mechanism.
