#!/usr/bin/env python3
"""Finite conductor-stratification probe for the t-adic/Witt layer."""
import numpy as np

from ff_witt_utils import compute_B


def main():
    for p, maxdeg, Ls in [(3, 7, (2, 3, 4)), (5, 4, (2, 3))]:
        print(f"\n=== p={p}, maxdeg={maxdeg}, conductors={Ls} ===")
        for L in Ls:
            if L > maxdeg:
                continue
            arrays = compute_B(p, maxdeg, L)
            sizeU = p ** (L - 1)
            for d in range(L, maxdeg + 1):
                B = arrays[d]
                scale = p ** ((d - L) / 2.0)
                # K_L-coset average over 1 + a t^{L-1}
                K_offsets = []
                for a in range(p):
                    c = [0] * L
                    c[0] = 1
                    c[L - 1] = a % p
                    K_offsets.append(tuple(c))

                def mul_U(u, k):
                    out = [0] * L
                    for i in range(L):
                        for j in range(L - i):
                            out[i + j] = (out[i + j] + u[i] * k[j]) % p
                    return tuple(out)

                def u_index(coeffs):
                    idx = 0
                    for j in range(L - 1, 0, -1):
                        idx = idx * p + coeffs[j]
                    return idx

                Bcos = np.zeros(sizeU, dtype=float)
                for uidx in range(sizeU):
                    tmp = uidx
                    coeffs = [0] * L
                    coeffs[0] = 1
                    for j in range(1, L):
                        coeffs[j] = tmp % p
                        tmp //= p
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
