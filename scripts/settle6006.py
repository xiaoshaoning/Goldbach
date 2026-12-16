"""Settle the N=6006 finite-model ratio with an accurate K-tail (E1) and finer grids.

Usage: python scripts/settle6006.py [N] [T] [dt] [PRIMELIMIT]
"""
import sys
import math
import numpy as np
import a1_ops as A
from gram_z import singular_series


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 6006
    T = float(sys.argv[2]) if len(sys.argv) > 2 else 16.0
    dt = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0 / 16.0
    PL = int(sys.argv[4]) if len(sys.argv) > 4 else 500000
    print(f"N={N} T={T} dt={dt} PL={PL}", flush=True)

    A_P, A_D, A_K, A_T = A.build(N, T=T, dt=dt, PL=PL, accurate_tail=True)
    Lam = math.sqrt(singular_series(N) * math.log(N) ** 3 / N)
    evP = np.linalg.eigvalsh((A_P + A_P.conj().T) / 2)
    evT = np.linalg.eigvalsh((A_T + A_T.conj().T) / 2)
    print(f"||P||={evP.max():.4f}")
    print(f"||T||={np.abs(evT).max():.5f}  Lambda_N={Lam:.5f}  ratio={np.abs(evT).max()/Lam:.5f}")


if __name__ == "__main__":
    main()
