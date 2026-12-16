# Brute-force check of function-field Goldbach + exception list (F_3, F_5)

Script: inline Python (this file records the output).  Setup: for monic F in F_q[t],
deg F = n, count representations F = f + g with f, g monic irreducible, deg g = n,
deg f < n ("any lower") or deg f = n-1 ("Bender's convention").

Results (q = 3, n = 2..8; q = 5, n = 2..5):

  q=3:
    n=2: 0 exceptions
    n=3: 2 exceptions
         t^3 + 2t + 1 ;  t^3 + 2t + 2
    n=4: 3 exceptions
         t^4 + 2t^2 + 2 ;  t^4 + t^3 + 2t^2 + 2t + 2 ;  t^4 + 2t^3 + 2t^2 + t + 2
    n=5: 3 exceptions
         t^5 + 2t + 2 ;  t^5 + t^4 + t^3 + 2t^2 + t + 2 ;  t^5 + 2t^4 + t^3 + t^2 + t + 2
    n=6: 1 exception
         t^6 + t^4 + t^3 + t^2 + 2t + 2
    n=7, 8: 0 exceptions
  q=5, n=2..5: 0 exceptions

With the stricter convention deg f = n-1 (Bender's): exceptions count
n=3: 8, n=4: 6, n=5: 12, n=6: 1, else 0.

Cross-check: matches the abstract of the preprint "Goldbach's problem for cubic and
quartic polynomials over finite fields" (Zenodo 24619942, 2026-11-28): "every monic cubic
... except for eight explicit polynomials over F_3. Allowing the second summand to be
linear or quadratic leaves exactly two exceptions, also over F_3. ... quartic ... except
for six ... and allowing a summand of any lower degree leaves three. ... exhaustive data
in degrees 5-8 over small fields again find exceptions only over F_3."

Status consequence: the quoted function-field Goldbach conjecture (Bender's
Conjecture 1.2 = Effinger's 1.20, verbatim "for every monic F of degree n >= 2") cannot
be literally true for small q: there are 9 exceptions over F_3 in degrees 3..6.
Any statement must add "apart from a finite explicit list" (all over F_3 in low degree).
