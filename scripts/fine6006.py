"""Fine-grid check of ||T_N||/Lambda_N at N=6006 (Hypothesis R marginal case).

Uses a1_ops.build (Nystrom on the two boundary lines); default T=20, dt=0.125.
Run: python scripts/fine6006.py [N] [T] [dt]
"""
import sys
import math
import numpy as np
import a1_ops as A
from gram_z import singular_series


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 6006
    T = float(sys.argv[2]) if len(sys.argv) > 2 else 20.0
    dt = float(sys.argv[3]) if len(sys.argv) > 3 else 0.125
    A_P, A_D, A_K, A_T = A.build(N, T=T, dt=dt, accurate_tail=False)
    Lam = math.sqrt(singular_series(N) * math.log(N) ** 3 / N)
    print(f"N={N} T={T} dt={dt}")
    for name, M in (("P", A_P), ("D", A_D), ("K", A_K), ("T", A_T)):
        ev = np.linalg.eigvalsh((M + M.conj().T) / 2)
        print(f"{name:3s}: min={ev[0].real:.4f} max={ev[-1].real:.4f} tr={ev.sum().real:.3f} "
              f"|max|={np.abs(ev).max():.4f}")
    evT = np.linalg.eigvalsh((A_T + A_T.conj().T) / 2)
    print(f"||T||={np.abs(evT).max():.5f}  Lambda_N={Lam:.5f}  ratio={np.abs(evT).max()/Lam:.5f}")


if __name__ == "__main__":
    main()
