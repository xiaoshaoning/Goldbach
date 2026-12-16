#!/usr/bin/env python3
"""Finite nonabelian Parseval/Plancherel probe for the Heisenberg group.

Models H_p = F_p^3 with cocycle multiplication
  (x,y,z)(x',y',z')=(x+x',y+y',z+z'+x y').
Irreps:
  - p^2 one-dimensional reps rho_{a,b}(x,y,z)=w^{a x+b y};
  - p irreps of dimension p for central character k!=0 on functions on F_p:
      (pi_k(x,y,z) f)(t)=w^{k(z+t y)} f(t+x).
Verifies nonabelian Fourier Parseval for random f on H_p (p=3).
Also prints representation dimensions; diagnostic for nonabelian
Toeplitz/Plancherel approach.
"""
import cmath
import random
import numpy as np


def main():
    p = 3
    w = cmath.exp(2j * cmath.pi / p)
    elems = [(x, y, z) for x in range(p) for y in range(p) for z in range(p)]
    random.seed(1)
    f = {g: complex(random.random(), random.random()) for g in elems}
    lhs = sum(abs(v) ** 2 for v in f.values())

    # 1D reps
    total = 0.0
    for a in range(p):
        for b in range(p):
            val = sum(f[(x, y, z)] * (w ** ((a * x + b * y) % p))
                      for x, y, z in elems)
            total += 1 * abs(val) ** 2
    # p-dimensional reps for k=1..p-1
    for k in range(1, p):
        # pi_k(x,y,z) matrix: action on f(t): w^{k(z+t y)} f(t+x)
        # matrix rows t_out, cols t_in: M[t+x, t] += w^{k(z+t y)}
        for g in elems:
            # accumulate Fhat = sum_g f(g) pi_k(g)
            pass
        # compute Fhat directly
        Fhat = np.zeros((p, p), dtype=complex)
        for (x, y, z), fv in f.items():
            M = np.zeros((p, p), dtype=complex)
            for t in range(p):
                M[(t + x) % p, t] += w ** ((k * (z + t * y)) % p)
            Fhat += fv * M
        total += p * float(np.sum(np.abs(Fhat) ** 2))
    rhs = total / len(elems)
    print(f"Heisenberg H_{p}: |G|={len(elems)}, lhs={lhs:.8f}, rhs={rhs:.8f}")
    print(f"difference={abs(lhs-rhs):.2e}")
    assert abs(lhs - rhs) < 1e-8
    print("NONABELIAN HEISENBERG PARSEVAL VERIFIED")


if __name__ == "__main__":
    main()
