#!/usr/bin/env python3
"""Shared t-adic/Witt scalar-line computation helper."""

import numpy as np

from smallff import SmallField


def compute_B(p, maxdeg, L):
    """Return (B array indexed by U_L, scale=p^((d-L)/2) is per-d not here).

    The returned array B is indexed by coefficients c1..c_{L-1} of
    u = 1 + c1 t + ... + c_{L-1} t^{L-1}; B(u) = sum_{s in F_p^x}
    a_d(s u) with a_d using all monic degree-d polynomials (d determined
    by caller? Here maxdeg is used per degree; we return a function or
    list per d).  Because scale depends on d, return list of arrays for d.
    """
    sf = SmallField(p, maxdeg)
    sizeU = p ** (L - 1)

    def u_index(coeffs):
        idx = 0
        for j in range(L - 1, 0, -1):
            idx = idx * p + coeffs[j]
        return idx

    arrays = {}
    for d in range(L, maxdeg + 1):
        B = np.zeros(sizeU, dtype=float)
        for idx, f in enumerate(sf.polys[d]):
            if f[0] == 0:
                continue
            mu = sf.mu[d][idx]
            if mu == 0:
                continue
            c = f[0]
            invc = pow(c, p - 2, p)
            coeffs = [((f[j] if j < len(f) else 0) * invc) % p
                      for j in range(L)]
            assert coeffs[0] == 1
            B[u_index(coeffs)] += mu
        arrays[d] = B
    return arrays
