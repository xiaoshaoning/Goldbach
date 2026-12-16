# Complete correspondence dictionary: FF cohomology <-> Z/Alpoge/OpenAI tools

Status labels:
  [E] exact / constructed and verified or definitional;
  [P] partial / analogous structure built, missing analytic theorem;
  [B] blocked at a precise structural gap;
  [O] open conjecture/input.

We collect all correspondences built so far between:
- the function-field proof / invented incidence cohomology (FF);
- Alpoge's derivative D and theta-lift (ALP-D / ALP-GRH);
- Alpoge--Furman finite compression, Gabor frame, rank-trace (AF);
- OpenAI ERH tensor geometry and two-point LWW/determinant method (OAI);
- the integer incidence/exterior complex and de Rham/Cartier D (Z).

## A. Master table

| FF object / step | Z / tools counterpart | status | note |
|---|---|---|---|
| Base field F_q, q=p^E | Spec Z; local reductions mod p; F_p fibers | [E] | reduction map loses global integer n |
| p-th power Frobenius on F_q[T] | Alpoge local Frobenius/p-divisibility of D^a theta; OpenAI Dwork z^p=z mod p | [P] | divisibility/one-sided, no global Frobenius on Z |
| derivative g -> g' with kernel F_q[T^p] | Alpoge D on CM theta/modular forms; D=q d/dq on q-expansions | [P] | mod p D has pth-power kernel/Cartier; no interval fibre bound |
| discriminant character mu(f)=chi(Disc f) | integer mu = parity of exterior/divisor homology; coefficient of 1/zeta mixed virtual Tate motive | [E]/[P] | no finite-order character identity over Z |
| FF incidence homology C_*(Q) of divisor posets | integer divisor order complex C_*(I); exterior algebra Lambda^*(V) on primes | [E] | reduced chi = mu verified n=2..500 |
| Stickelberger/crosscut map to rank-one sheaf | prime suspension T_p (wedge e_p) / Alpoge D (log operator L) | [P] | T_p gives mu(pn)=-mu(n), sphere suspension |
| Frobenius trace on cohomology | finite compression G of Weil form; trace trG / HS norm ||G||^2 | [P] | trace/HS accessible via prime side; not pointwise mu |
| Deligne purity weight sqrt(q) | GRH/RH purity (Alpoge/OpenAI); Weil form positivity/inertia | [P] | GRH gives single-L weights; no interval pair correlation |
| short character sums over affine boxes | explicit formula prime-side second moment / Montgomery-Vaughan; Farey weighted large sieve | [P] | smooth/window vs sharp box; max_a issue |
| SS Prop4.1 derivative fibre bound | tensor copying/residue labels (OAI) or rank-trace finite compression (AF) | [B] | no char0 pth-power fibre or uniform family bound |
| SS Lemma3.2 character line mu(r+s^p M) | D/Cartier kernel selects p-divisible q^m; Cartier m->m/p | [B] | no parity/character identity for integer mu |
| Averaged inversion energy Bagshaw Thm2.4 | AF HS second moment (Theorem5.7) / Farey weighted large sieve | [P] | random-count sharp in FF; family-uniform missing in Z |
| Rank/small model compression | AF finite compression + Gabor frame + rank-trace inequality | [P] | rank-trace direction lower-bounds rank; Euler trace upper-bound missing |
| SS affine-fibration recursion (w,u) | integer divisor switching/hyperbola; exterior algebra interval truncation | [E]/[B] | exact identities hold; separate bounds lose sqrt |
| Prime/Mobius duality Lambda=-mu*deg or *log | exterior log operator L with L(e_p)=log p; Lambda supported degree-1 locus | [P] | reproduces 1/zeta and prime-power class |
| Additive translation of parameter g | additive integer interval n+m=N; D=q d/dq eigenvalues m | [B] | no Hopf/algebra operation for additive convolution on exterior |
| Euler characteristic cancellation | AF inertia/rank-trace? / OAI tensor excess? | [B] | signs/Euler vs rank remain different |
| Boundary/small degree slices | AF tail o(1) HS; Gevrey taper; OAI low-Q cuts | [P] | no endpoint small-error theorem for mu parity |
| Large-q / exact threshold | Farey weight X<=Q^2 low-modulus; GRH theorem for single sums | [P] | AC2 full range/max_a open |

## B. Detailed components and what is actually built

### B1. Integer incidence/exterior homology (built) [E]
- P_n={d:1<d<n,d|n}; chi~ Delta(P_n)=mu(n), verified n=2..500
  (scripts/z_homology_probe.py, 0 mismatches).
- For squarefree n=p1...pr, Delta(P_n) ~ S^{r-2}; reduced homology
  rank one, identified with e_{p1} wedge ... wedge e_{pr}.
- Global class prod_p(1-e_p) = sum_squarefree mu(m)[m].
- Prime suspension T_p(e_m)=e_p wedge e_m=[pm], mu(pm)=-mu(m); verified
  252 checks in z_homology_probe (0 mismatches).
- L(e_p)=log p; L([m])=log m; exp(sL)[m]=m^s[m]; 1/zeta(s) generating.
- Alpoge D=q d/dq on [m]q^m gives D[m]q^m = m[m]q^m and D T_p=p T_p D.
This is the fullest exact Z parallel to FF incidence cohomology.

### B2. Alpoge derivative / theta lift (partially built) [P]
- D=(1/2pi i)d/dz on CM theta/modular forms; D^a theta(0)/Omega^a has
  inert-prime divisibility; proves RH-type bounds for single L-functions.
- Reduced mod p on q-expansion: D_p kernel F_p[[q^p]], Cartier C.
- Does not encode integer mu parity or a two-insertion Rankin-Selberg
  period; one-sided divisibility vs signed correlations.

### B3. Alpoge--Furman finite compression (built in literature, mapped) [P]
- G = P+Q finite compression of Weil form on modulated test windows.
- Gabor/Poisson identity: sum_k phi(z-k)phi(z'-k)=L^2 phi(z-z') at critical
  density h=2/L (exact frame kernel).
- P>=0 on-line zeros; Q off-line pairs with n_+(Q)<=#off; rank-trace
  inequality (correct direction):
    rank P >= 2 tr P + 4 tr Q - 4b - ||P+Q||_HS^2.
- Prime side: trG from Riemann-von Mangoldt; ||G||_HS^2 from
  Montgomery-Vaughan/second moment; Remark7.2 weighted Farey large sieve
  over moduli q<=Q with weight (1-q/Q)^2, X<=Q^2, constant~1.263.
- Maps to AC2 only partially: diagonal character average; max_a requires
  off-diagonal character pairs; rank-trace is lower bound, AC2 needs upper
  bound on F_q.

### B4. OpenAI tensor geometry / ERH (mapped) [P]/[B]
- Placed tensors, H archimedean functional, J/P local functionals,
  adelic product formula; Frobenius z^p=z mod p / Dwork splitting;
  persistent weighted prime excess => contradiction.
- Captures divisibility/multiplicity and yields GRH (single sums);
  one-sided and fixed-modulus. No bilinear/two-point functional; EH needs
  uniformity over ~N^theta moduli; tensor copying gives multiplicity not
  additive convolution.

### B5. OpenAI two-point determinant/LWW/Hughes (mapped) [P]
- Amplifier reduces shifted sum to bilinear forms; tensor/block method
  bounds moments; fixed affine forms and fixed modulus, saving
  X L^{-1/2+eta} (or L^{-1+eta} for mu x mu).
- Shift/modulus caps: log h < 3(log X)^{1/A}, log l<=O((log X)^{15/A}),
  A>=1000 (optimistic A>22); sub-polynomial only.
- Our Z targets need growing shift h=N (Goldbach) or growing modulus
  k<=N^{theta'} (twin/Goldbach), plus sum over k and max/log saving.

### B6. FF proof components (exact) [E]
- SS Lemma3.2 (mu(r+s^p M)=S chi(w+s)), Prop4.1 derivative fibres,
  Prop4.3/Thm4.5 linear forms, Cor6.1 Lambda x mu.
- Bagshaw averaged EH from bilinear Kloosterman/energy; exact-degree
  product threshold calculation; middle-range obstruction at q gap.
- Invented UABS/slice bound, S2=D+Off; affine fibration exact recursion.

## C. Correspondence gaps and what each needs

1. **Frobenius/purity**: Alpoge/OAI give GRH-level purity for single
   Dirichlet/Dedekind L-functions, not for the extra variable g in
   mu(a+gM) or for pair correlations of zeros. Need a family purity /
   uniform-coefficient theorem.

2. **Derivative/fibre**: Alpoge D mod p gives pth-power kernel/Cartier on
   q-series, but no large-fibre map of the interval variable analogous to
   g->g'. Need a finite-dimensional D-stable family encoding integer n.

3. **Mobius parity**: Exterior homology encodes mu exactly, D/T_p gives
   Frobenius relations, but no weight/purity bound or small model; no
   finite-order character identity mu(n)=chi(data).

4. **Additive convolution**: all Z homologies/tensors are multiplicative or
   additive-graded separately; no differential/Hopf operation couples
   prime factorization of n with additive N-n. This is the core
   parity/two-point barrier (AC2, twisted EH_mu).

5. **Compression/rank**: AF finite compression and rank-trace lower-bounds
   positive rank from HS norm; we need upper bound on quadratic/pair form
   or small model preserving Euler trace. Directions differ.

6. **Moduli averaging/max_a**: AF Remark7.2 gives weighted low-modulus
   second moment for character averages; max_a needs off-diagonal
   chi1!=chi2, and sharp zero-height cutoff T vs smooth/Gevrey windows.

7. **Growing shift/modulus**: LWW/Hughes/OAI block method is fixed-form,
   sub-polynomial shift/modulus; our Z targets need polynomial growing
   shift/modulus and uniform residues.

## D. Engineered synthesis (what would close everything)

A complete correspondence would require a single object X combining:
- an exact D/Cartier differential algebra (Alpoge D on CM/theta and q-series);
- a finite compression with Gabor/Poisson frames (AF) or tensor functional
  (OAI) whose trace and HS norm are computable from primes in AP;
- an additive convolution structure on the integer interval matching
  n+m=N (or n-m=h), alongside the exterior multiplicative homology of mu;
- a small-model/upper HS-bound theorem (not rank lower bound) uniform over
  growing moduli and max_a.

No current construction has all four. Built pieces cover:
- FF side: complete (up to exact q>75353p^2 threshold residual);
- Z incidence/exterior homology, prime suspension, L, D/Cartier: built;
- AF finite compression/Gabor/rank-trace/HS second moment: mapped;
- OAI tensor/two-point: mapped, fixed-form caps.

The remaining correspondence is precisely the missing analytic input:
  AC2 / averaged pair correlation, and twisted EH_mu in growing modulus/shift.
