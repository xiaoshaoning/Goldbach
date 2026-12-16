#!/usr/bin/env python3
"""Finite check: the D=d-1 high slice has vanishing sign-local-system trace.

Translation of the variable identifies the monic degree-d polynomial
space M_d with C x U_{d-1} (fixing c_{d-1}), and the sign Kummer local
system is trivial along the translation factor.  Since the full space
with sign local system is acyclic (observed by the braid/Orlik-Solomon
probe), U_{d-1} has zero cohomology; in particular the finite-field trace
S_{d-1}(Q)=sum_{h monic deg d-1} mu(Q-h) should vanish.

This script checks S_{d-1}=0 for small q,d over F_q[t].
"""
import itertools
import sympy as sp


def trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def main():
    x = sp.symbols('x')
    for p, d in [(3, 3), (3, 4), (5, 3)]:
        Q = [0] * (d + 1)
        Q[d] = 1
        D = d - 1
        total = sp.Integer(0)
        for lows in itertools.product(range(p), repeat=D):
            h = list(lows) + [1]
            f = [(Q[i] - (h[i] if i < len(h) else 0)) % p
                 for i in range(d + 1)]
            f = trim(f)
            poly = sp.Poly(sum(int(c) * x**i for i, c in enumerate(f)),
                           x, modulus=p)
            fl = poly.factor_list()[1]
            mu = (-1)**len(fl) if all(m == 1 for _, m in fl) else 0
            total += mu
        print(f"p={p}, d={d}, D=d-1={D}: S_D={total}")
        assert total == 0
    print("ALL HIGH-SLICE VANISHING CHECKS PASSED (FINITE)")


if __name__ == "__main__":
    main()
