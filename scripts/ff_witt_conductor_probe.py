#!/usr/bin/env python3
"""Finite conductor-stratification probe for the t-adic/Witt layer.

For fixed p, conductor length L, degree d, compute
    a_d(r) = sum_{g monic deg d, g == r mod t^L} mu(g)
and the scalar-line function on the principal-unit group
    U_L = 1 + t F_p[t]/t^L:
    B(u) = sum_{s in F_p^x} a_d(s u)   (u represented by coefficients mod t^L).
Then the contribution of characters of U_L trivial on
    K_L = 1 + t^{L-1} F_p
is the K_L-coset average of B; the residual is the exact-conductor-L layer.
Finite diagnostic only; tests conductor localization/cancellation.
"""
import numpy as np

from smallff import SmallField


def residue_tuple(f, L, p):
    return tuple((f[i] if i < len(f) else 0) % p for i in range(L))


def inv_mod(a, p):
    return pow(a, p - 2, p)


def main():
    for p, maxdeg, Ls in [(3, 7, (2, 3, 4)), (5, 4, (2, 3))]:
        sf = SmallField(p, maxdeg)
        print(f"\n=== p={p}, maxdeg={maxdeg}, conductors={Ls} ===")
        for L in Ls:
            if L > maxdeg:
                continue
            sizeU = p ** (L - 1)
            # index U element by coefficients c1..c_{L-1} (constant 1)
            def u_index(coeffs):
                idx = 0
                for j in range(L - 1, 0, -1):
                    idx = idx * p + coeffs[j]
                return idx
            for d in range(L, maxdeg + 1):
                B = np.zeros(sizeU, dtype=float)
                scale = p ** ((d - L) / 2.0)
                for idx, f in enumerate(sf.polys[d]):
                    # v_t=0 only (constant nonzero); mu from table
                    if f[0] == 0:
                        continue
                    c = f[0]
                    mu = sf.mu[d][idx]
                    if mu == 0:
                        continue
                    r = residue_tuple(f, L, p)
                    # normalize residue by scalar c to unit with constant 1
                    invc = inv_mod(c, p)
                    coeffs = [(r[j] * invc) % p for j in range(L)]
                    assert coeffs[0] == 1
                    B[u_index(coeffs)] += mu
                # K_L = elements 1 + a t^{L-1}
                K_offsets = []
                for a in range(p):
                    c = [0] * L
                    c[0] = 1
                    c[L - 1] = a % p
                    K_offsets.append(tuple(c))
                def mul_U(u, k):
                    # u,k coefficient tuples length L with const1; polynomial mult mod t^L
                    out = [0] * L
                    for i in range(L):
                        for j in range(L - i):
                            out[i + j] = (out[i + j] + u[i] * k[j]) % p
                    return tuple(out)
                Bcos = np.zeros(sizeU, dtype=float)
                for uidx in range(sizeU):
                    # recover tuple for uidx
                    tmp = uidx
                    coeffs = [0] * L
                    coeffs[0] = 1
                    for j in range(1, L):
                        coeffs[j] = tmp % p
                        tmp //= p
                    # Wait u_index packed coeffs[L-1]...coeffs[1]; this decoding matches
                    u = tuple(coeffs)
                    s = 0.0
                    for k in K_offsets:
                        s += B[u_index(mul_U(u, k))]
                    Bcos[uidx] = s / p
                residual = B - Bcos
                rmsB = np.sqrt(np.mean(B * B))
                rmsLow = np.sqrt(np.mean(Bcos * Bcos))
                rmsHigh = np.sqrt(np.mean(residual * residual))
                maxB = float(np.max(np.abs(B)))
                print(f" L={L} d={d}: maxB/scale={maxB/scale:.3f}, "
                      f"rms(B)/scale={rmsB/scale:.3f}, "
                      f"rms(trivK)/scale={rmsLow/scale:.3f}, "
                      f"rms(conductor L)/scale={rmsHigh/scale:.3f}, "
                      f"rms(condL)/rmsB={rmsHigh/(rmsB if rmsB else 1):.3f}")


if __name__ == "__main__":
    main()
