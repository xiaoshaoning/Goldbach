# Can the tensor-geometry Frobenius candidates be absorbed into our Z cohomology?

We compare the candidates identified in `TENSOR_FROBENIUS_CANDIDATES.md` with
the two Z-side cohomology models already built:

(A) standard/analytic: Alpoge D/Cartier, Weil explicit formula, Alpoge--Furman
    finite compression;
(B) invented incidence/exterior homology: divisor order complex
    Delta(P_n), reduced chi = mu(n), exterior algebra Lambda^*(V) on prime
    symbols e_p, prime suspension
        T_p([m]) = e_p wedge [m] = [pm]   (and 0 if p | m),
    log operator L(e_p)=log p e_p, grading D=q d/dq with D T_p = p T_p D,
    and crosscut rho_s([m]) = m^{-s}.

Question: can the Frobenius candidates be absorbed into (B) (possibly
extended), and what does it buy?

## 1. Fixed-q cyclotomic Frobenius: yes, algebraically

For a fixed modulus q, introduce the character coefficient module
    C_{Z,q} := Lambda^*(V) tensor_Q Q[G_q]^dual,
where G_q = (Z/qZ)^x and Q[G_q]^dual is spanned by Dirichlet characters
chi mod q (or equivalently by residue idempotents e_a).  Define
    T_{p,chi} = chi(p) * T_p            (p unramified mod q).
For squarefree m,
    T_{p,chi}([m] tensor chi) = chi(p) [pm] tensor chi.
Extend the crosscut by
    rho_{s,chi}([m] tensor chi) = chi(m) m^{-s}.
Then:
- rho_{s,chi}([pm]) = chi(p) chi(m) (pm)^{-s}; hence
    rho_{s,chi}( T_{p,chi} U ) = chi(p) p^{-s} rho_{s,chi}(U),
  the local Euler factor / arithmetic Frobenius value at p;
- the global class
    V_chi := prod_p (1 - chi(p) e_p) tensor chi
  maps to
    rho_{s,chi}(V_chi) = prod_p (1 - chi(p)p^{-s}) = 1/L(s,chi);
- the D relation remains D T_{p,chi} = p T_{p,chi} D since chi(p) is scalar;
- residue tag p=a mod q is diagonalized: in the character basis, chi(p)
  is the Frobenius eigenvalue; in the residue basis, it permutes the
  coefficient labels by multiplication by p^{-1} mod q.

Thus the fixed-q cyclotomic Frobenius candidate is **formally absorbed** into
the twisted incidence cohomology C_{Z,q}; it recovers the Euler factor and
the Mellin crosscut for each Dirichlet L-function L(s,chi).  In this sense
the fixed-q arithmetic Frobenius is not missing from our cohomology; it is
the coefficient twist of prime suspension.

What this does not give:
- a small-model theorem: C_{Z,q} still has the infinite exterior factor;
- a uniform bound over q<=x^theta: the direct sum over q needs dimension
  sum phi(q) ~ Q^2 and the compositum cyclotomic degree exp(cQ);
- control of max_a: in the abelian group G_q, each a labels a singleton
  conjugacy class; averaging over characters/diagonal gives the average over
  a, while max_a is an l^infinity condition on the Fourier transform;
- a signed two-point/correlation bound: the crosscut is multiplicative,
  while AC2/twisted EH_mu require additive correlation.

## 2. Local Fermat Frobenius x->x^p mod p: partial absorption by T_p

In characteristic p the local Frobenius map x->x^p acts on coefficients mod p
and creates p-divisibility (Fermat x^p=x mod p).  In Lambda^*(V):
- T_p adds a prime symbol p and gives [pm]=(-1)^{omega(m)}[m] wedge e_p;
- T_p^2=0 because e_p wedge e_p=0, matching that p^2 divides pm and
  mu(pm)=0 is killed;
- D T_p = p T_p D gives the weight p scaling.

So the **bare local Frobenius / prime-adic divisibility** is partially
absorbed as the prime-suspension operator T_p plus grading D.  But it is
only a degree-one creation operator:
- it cannot iterate to create p^k multiplicities (wedge powers vanish),
  whereas the local Fermat/divisibility tensor in the tensor geometry counts
  higher p-adic valuations/multiplicities m;
- it lives on the multiplicative prime-factor side, not on additive intervals
  or congruence classes of n;
- it has no finite-dimensional Frobenius trace/purity bound.

## 3. Adams operations and Dwork/auxiliary q-Frobenius: need a new sector

Adams operations psi^p act on q-series by q^m -> q^{pm}, i.e. m -> pm with
multiplicity, and on roots of unity by zeta -> zeta^p.  In our exterior model:
- psi^p is not T_p: T_p kills p^2 and changes prime support; psi^p raises the
  exponent/additive degree and does not kill non-squarefree m;
- to absorb psi^p one must enlarge Lambda^*(V) to a
  **symmetric/divided-power bicomplex** with symbols for p^k (and
  coefficient Frobenius lifts / p-derivations at the auxiliary prime q);
- the auxiliary q-power/Dwork construction needs membership q^u for variable
  multiplicity u, i.e. arbitrary divided powers at q, together with a
  Dwork splitting function.  No such finite-rank object exists in our
  current model: the exterior sector only sees squarefree parts;
- even after adjoining divided powers, there is no purity/weight bound or
  small Betti compression; the resulting complex is infinite-rank in both
  exterior and symmetric directions.

Thus the Dwork/auxiliary Frobenius and Adams operations are **not absorbed**
by the existing Z cohomology; they require a new divided-power coefficient
ring and a Frobenius lift, neither of which is built.

## 4. Tensor-square Frobenius rho_chi1 tensor rho_chi2^{-1}: algebraic yes, analytic no

The off-diagonal AC2 kernel K(chi1,chi2) suggests the tensor-square
Frobenius with character chi1*chi2^{-1}.  Algebraically, our model can form
    Lambda^*(V) tensor Lambda^*(V)
with T_{p,chi1} tensor T_{p,chi2}, whose crosscut maps to products of two
Dirichlet series/characters.  This absorbs the **character product** side.

But the kernel K(chi1,chi2) is a Hermitian pairing of zero sums, depending on
the two zero sets separately and on the complex phase x^{i(gamma1-gamma2)};
it is not the trace of the product L-function L(s,chi1*chi2^{-1}) alone.
Our cohomology has:
- no diagonal/six-functor convolution giving additive pairing n+(N-n)=N;
- no signed/Hermitian functional on tensor products (exterior homology is
  one-sided/Mellin);
- no finite-conductor trace sheaf for the product zero kernel.
So the tensor-square Frobenius can be represented formally, but the required
analytic two-point bound cannot be absorbed.

## 5. Complex conjugation, Hecke, and the additive line

- Complex conjugation is an involution of the coefficient field/sign
  convention (rho_{s,chi} vs rho_{1-s,bar chi}); it is already implicit in
  the ±gamma symmetrization and gives no new cancellation.
- Hecke operators T_p (GL2 Frobenius) do not act on Lambda^*(V) because
  there is no finite-dimensional automorphic module with trace mu; adjoining
  one would be a new Langlands object, not an absorption into the present
  cohomology.
- The additive equation x+y=N has no nontrivial Frobenius curve; its Mellin
  image is a product of Dirichlet series with **additive**, not Dirichlet,
  convolution.  Our crosscut rho_s is multiplicative and cannot represent
  coefficient of q^N in A(q)M(q).

## 6. Summary table

| Frobenius candidate | Absorbed in current Z cohomology? | Obstruction / needed extension |
|---|---|---|
| fixed-q cyclotomic sigma_a | **Yes, algebraically** via C_{Z,q}=Lambda^* tensor Q[G_q]^dual, T_{p,chi}=chi(p)T_p, rho_{s,chi} | grows with q; no small model; max_a singleton classes; no signed two-point |
| local Fermat x->x^p mod p | **Partially** via T_p (squarefree) and D T_p=p T_p D | nilpotent T_p^2=0 kills higher multiplicities; no trace/purity |
| auxiliary Dwork q-power/Frobenius | **No** | needs divided powers p^k and Frobenius lift/Dwork splitting; infinite rank |
| Adams psi^p | **No** in exterior model | needs symmetric/divided-power bicomplex; psi^p != T_p |
| complex conjugation | **Already present** as parity/±gamma symmetry | fixed real chars; too weak |
| Hecke/GL2 Frobenius | **No** | no finite automorphic module trace mu; Langlands object missing |
| tensor-square rho1 tensor rho2^{-1} | **Algebraically yes** in Lambda^* tensor Lambda^* | no additive convolution/Hermitian two-point functional; one-sided |
| additive line x+y=N | **No** | trivial cohomology; needs power-series/sheaf convolution |

## 7. Concrete construction: the twisted model C_{Z,q}

The cleanest absorption is the fixed-q twisted exterior complex
    C_{Z,q} = Lambda^*(V) tensor Q[G_q]^dual.
It has:
- basis [m] tensor chi (squarefree m, chi mod q);
- degree = omega(m);
- differential? The untwisted exterior model has no small differential; the
  natural contraction is exact on the full algebra and interval truncation
  reproduces mu.  The twist by chi does not create one.
- operators T_{p,chi}=chi(p)T_p, L, D with
  D T_{p,chi}=p T_{p,chi} D and
  rho_{s,chi}(V_chi)=1/L(s,chi).

This is a genuine algebraic receptacle for the fixed-q Frobenius, but it does
not supply:
1. a small-model/Hodge/purity theorem (Betti ranks grow);
2. uniform growing-modulus control or max_a compression;
3. additive convolution for Goldbach/twin or the prime-power/Lambda sector.

## 8. Verdict

- **Partially absorbable:** fixed-q cyclotomic Frobenius is absorbed into the
  twisted exterior/Mellin model C_{Z,q}; local squarefree Fermat/prime
  suspension is absorbed by T_p and D T_p=p T_p D; tensor-square Frobenius
  is algebraically representable.
- **Not absorbable by the current model:** Dwork/auxiliary q-power and Adams
  operations need a divided-power/symmetric sector with a Frobenius lift;
  Hecke/non-abelian Frobenius needs an automorphic module not tied to mu;
  additive convolution and the signed two-point kernel cannot be realized by
  the multiplicative Mellin crosscut.
- Even where absorption succeeds, it is at the level of algebraic bookkeeping;
  the small-model/purity/uniformity and signed two-point estimates remain the
  missing analytic inputs.

## 9. What more the absorbed model gives, and gap scorecard

For fixed q, the twisted exterior model C_{Z,q} gives:
1. an exact twisted Euler-product/crosscut identity
       prod_p (1 - chi(p) e_p)  ->  1/L(s,chi)
   and hence a cohomological bookkeeping model for Dirichlet characters and
   their local Frobenius eigenvalues chi(p)p^{-s};
2. an exact operator formulation of prime-adic Euler factors and the
   Cartier/grading relation D T_{p,chi} = p T_{p,chi} D;
3. a representation of the character-log-derivative objects (L'/L) as the
   logarithmic derivative of the twisted product, so the Li--Liu P_N sum over
   odd characters mod N can be written in this language;
4. a precise algebraic formulation of the obstructions: max_a is an
   l^infinity Fourier coefficient on the abelian group G_q, growing moduli
   require an uncompressed direct sum/product over q, and additive convolutions
   are outside the Mellin/exterior crosscut.

It does NOT give any new analytic estimate:

| Gap | Does C_{Z,q} help? | What is still missing |
|---|---|---|
| FF exact threshold / Lemma BC | No (different characteristic-p/Frobenius mechanism) | coprime-restricted Lambda*mu bound / S2 offdiagonal |
| FF twin threshold | No | SS22 two-form modulus-degree range |
| AC2 / EH_Lambda(theta>1/2) | Only fixed-q algebraic bookkeeping, already implied by Dirichlet character theory/GRH | pair correlation across zeros and characters; max_a/offdiag; uniformity q<=x^theta; growing compositum |
| Twisted EH_mu | No | additive convolution Lambda(n)mu(N-n), not multiplicative/Mellin; signed two-point cancellation; growing modulus/shift |
| Twin Type II T3W | No | weighted LWW QY/operator moment or minor-arc Kloosterman; additive determinant |
| Goldbach growing shift h=N | No | backward/growing shift and additive correlation |
| Li-Liu spectral R/S | No norm bound gained | cancellation between P_N,D_N,K_N; rank/HS analysis; R fails numerically, S implies prime pairs |

Thus the absorbed fixed-q Frobenius closes no existing gap. It supplies a
clean algebraic language (twisted incidence/Mellin cohomology) in which the
abelian character side and its obstructions can be stated, but all missing
inputs are analytic/cohomological rank/purity/additive-convolution statements
that the model does not provide.

## 10. Applying the correspondence to AC2 off-diagonal energy

The AC2 off-diagonal kernel `K_{ij}` and ratio coefficients
`A_s=sum_i K_{i,i+s}` have a natural algebraic interpretation in the
twisted exterior/cyclotomic model
`C_{Z,q}=Lambda^*(V) tensor Q[G_q]^dual`:

- the character index `i` is the character coefficient `chi_i`;
- the ratio index `s` is the tensor-square twist `chi_i^{-1} chi_{i+s}`;
- `K_{ij}` is a Hermitian pairing between the zero-sum factors of `chi_i`
  and `chi_j`, while `C_{Z,q}` supplies the algebraic character product and
  the fixed-q Frobenius twist
  `T_{p,chi_i} tensor T_{p,chi_j}` with character `chi_i^{-1}chi_j`;
- the crosscut `rho_{s,chi}` recovers the Dirichlet Euler product
  `1/L(s,chi)` for each twisted factor;
- the tensor square `Lambda^*(V) tensor Lambda^*(V)` formally represents
  character-pair products `L(s,chi_i)L(s,chi_j)` and their local factors.

What the correspondence captures:
1. the finite abelian Fourier/ratio-character decomposition
   `F_a=sum_s chi_s(a)A_s`;
2. the algebraic character product `chi_i^{-1}chi_j` and fixed-q cyclotomic
   Frobenius;
3. the local Euler-factor bookkeeping `prod_p(1-chi(p)e_p) -> 1/L(s,chi)`.

What it does **not** capture, even after tensor-square extension:
1. **Zero spectral variable / pair correlation.** `C_{Z,q}` is a
   multiplicative exterior/Mellin object with no differential whose
   eigenvalues are the imaginary zero ordinates `gamma`.  The kernel
   `K_{ij}` involves additive phases `e^{iL(gamma-gamma')}` and the
   Lorentzian factor `4/(4+(gamma-gamma')^2)`; these require a spectral
   complex/Frobenius over the zeros, not just Euler factors.
2. **Prime powers / Lambda weights.** The exterior generator `T_p`
   satisfies `T_p^2=0`; it only sees squarefree prime support.  The
   explicit-formula coefficients contain `Lambda(p^k)`/higher valuations,
   requiring the divided-power/symmetric sector noted in Sections 2--3,
   which is not built and has infinite rank.
3. **Subtracted fourth-moment bound.** Even the tensor-square model has no
   Hodge/purity/Weil weight estimate for the product zero kernel; its
   crosscut is one-sided/Mellin, whereas AC2 needs the Hermitian
   off-diagonal Gram energy `||K_off||_F^2`.
4. **Growing conductor and max_a.** `C_{Z,q}` is fixed-q and has dimension
   growing with `phi(q)`; the direct sum over `q<=x^{1-eps}` is uncompressed,
   and `max_a` is an l^infinity Fourier condition not controlled by the
   model.

Consequently, our cohomology/correspondence gives the clean algebraic
identification
`AC2 ratio coefficients = tensor-square twisted exterior traces`
and explains why the fixed-q cyclotomic Frobenius is already absorbed, but
it does **not** supply the missing fourth-moment/zero-pair estimate.  To use
it analytically one would need to add:
- a divided-power symmetric sector for prime powers/Lambda weights;
- a spectral zero complex with Frobenius operator whose eigenvalues are
  `e^{iL gamma}` and whose pair correlation/HD weights are bounded;
- a uniform growing-q compression/small-model theorem.
None of these exists in the current correspondence.
