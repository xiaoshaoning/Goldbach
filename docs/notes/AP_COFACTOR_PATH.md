# Direct AP cofactor path: where the modulus k is actually bounded

We inspect Hughes's Type I proof (universal.tex, Section 3) to see whether the
external congruence mod k can be carried directly without character expansion,
and what modulus range the proof allows.

## 1. AP density is already present in Section 3

In Section 3, Fb(N)=sum_{a h=N, a in A_T} xi(a) gamma(h), and for y<=Q:
  sum_{N<=4 fa x, N==nu (y)} |Fb(N)|
     <= sum_{a in A_T} (4 fa x/(a y)+1) <<_{K0} x/y
(equation (3.1) of the source; implied constants may depend on fa,nu, but for
our reduced problem fa=a2'=1 and nu=h is fixed).

Thus Type I estimates naturally exhibit the 1/y factor for a congruence
modulus y.  In our AP problem, the external progression is N1==a mod k
(equivalently N2=N1+h==b2 mod a2=k).  So if the congruence is kept inside
the Type I/bilinear argument instead of expanded into k characters, the
factor 1/k can in principle cancel the interval-rescaling factor a1=k:
full interval length x1=a1 x=kx multiplied by density 1/k gives x=N/k.

## 2. The range restriction: y <= ff^{1/10} << exp(c L^kappa)

However the Type I lemma requires the modulus/conductor cutoff
  R0 <= ff^{1/10},
where ff=e^{w1} is the band-start parameter and
  C_flat log L <= w1 <= L^kappa,  0 < kappa < 1/10 (in the standard start,
  w1=L^kappa, ff=exp(L^kappa)).
Therefore the congruence modulus that can be handled by this AP large-sieve
lemma is at most
  y <= ff^{1/10} <= exp(L^kappa/10) = N^{o(1)}  (sub-polynomial in N),
far below our target k <= N^{theta'} (polynomial k=exp(theta' log N)).
Indeed polynomial k would require L^kappa >= log k ~ log N, impossible since
kappa<1.

The obstruction is the large-sieve conductor range: Lemma 3.1 bounds
  sum_{y<=Q} (1/phi(y)) sum_{cond chi in (R,2R]} |S(chi)|
      << x L^3 (R^{-1}+ff^{-1/2}),
so the main conductor/error control demands R0<=ff^{1/10}; for y~k
polynomial one has R0~ff^{1/10} << k, leaving conductor range >R0 to the
crude bound.

## 3. What this means

- The character-expansion factor a2=k is removable in principle for
  moduli k <= exp(c L^kappa) (sub-polynomial), if the congruence is carried
  through the Type I/Type II/moment proof; then the interval-rescaling
  factor a1=k is canceled by the 1/k AP density.
- For polynomial k <= N^{theta'}, this route fails already at Type I:
  the permissible modulus is only sub-polynomial in N because ff is at most
  exp(L^kappa) with kappa<1/10.
- To reach polynomial k one would need to increase the band-start/parameter
  range w1 to ~log N (i.e. kappa=1), which is forbidden by the moment/band
  hierarchy in Hughes (kappa<min(kappa0,eta/4) etc.).  That is the sharp
  structural reason for the growing-modulus wall.

Thus option 1 yields a precise diagnosis:
- congruence expansion cost can be reduced (3^{omega(k)} or direct AP Type I
  for sub-polynomial k);
- the residual obstruction is the sub-polynomial limit ff^{1/10}
  = exp(c(log N)^kappa) for moduli handled by the large-sieve/bilinear
  engine, far below N^{theta'}.
