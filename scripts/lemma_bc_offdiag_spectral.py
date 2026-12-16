"""Spectral and random-sign diagnostics for the S2 off-diagonal problem.

For active items x (w(x)=Lambda(x)mu(F-x) nonzero), build the incidence
matrix B_{k,x}=1_{k | F-x} for squarefree k in M_e coprime to F.  Then
    S2 = ||B w||^2,   D = sum_x w(x)^2 K_e(x,x),
and S2 = D + Off.  Reports:
  - S2/D and comparison with a random-sign null model for w;
  - singular-mode participation ratio and top-mode share of S2;
  - whether a polynomial ratio S2 <= n^C D is plausible on small data.
Evidence only; finite n cannot prove an asymptotic estimate.
"""
import random
import sys

import numpy as np

sys.path.insert(0, '.')
from smallff import SmallField
import lemma_bc_offdiag_probe as OD

THETA_PRIME = 0.478


def diagnostics(field, F, e, trials=200, rng=None):
    ks, items = OD.mask_list(field, F, e)
    active = [(x, y, w, mask) for x, y, w, mask in items if w and mask]
    m = len(ks)
    if not active or m == 0:
        return None
    nact = len(active)
    B = np.zeros((m, nact), dtype=float)
    for j, (x, y, w, mask) in enumerate(active):
        for i in range(m):
            if (mask >> i) & 1:
                B[i, j] = 1.0
    w = np.array([it[2] for it in active], dtype=float)
    diag_counts = np.array([it[3].bit_count() for it in active], dtype=float)
    D = float(np.sum(w * w * diag_counts))
    Bw = B @ w
    S2 = float(Bw @ Bw)
    rng = rng or random.Random(1234)
    # random independent signs on the same active support
    null = []
    for _ in range(trials):
        signs = np.array([rng.choice((-1, 1)) for _ in range(nact)])
        v = B @ (w * signs)
        null.append(float(v @ v))
    null = np.array(null)
    # spectral modes of B
    U, s, Vt = np.linalg.svd(B, full_matrices=False)
    proj = Vt @ w
    contrib = (s * s) * (proj * proj)
    total = float(np.sum(contrib))
    pr = total * total / float(np.sum(contrib * contrib)) if total else 0.0
    top_share = float(np.max(contrib) / total) if total else 0.0
    eff_rank = (np.sum(s ** 2) ** 2 /
                np.sum(s ** 4)) if np.any(s) else 0.0
    return {
        'nk': m, 'nact': nact, 'S2': S2, 'D': D, 'ratio': S2 / D if D else float('inf'),
        'null_mean': float(np.mean(null)), 'null_std': float(np.std(null)),
        'null_ratio': S2 / float(np.mean(null)) if np.mean(null) else float('inf'),
        'z': (S2 - float(np.mean(null))) / float(np.std(null)) if np.std(null) else 0.0,
        'pr': pr, 'top': top_share, 'eff_rank': eff_rank, 'rank': len(s),
    }


def run_prime(p, nmax, nsample=2):
    rng = random.Random(5000 + p)
    field = SmallField(p, nmax)
    print(f"\nF_{p}[t] S2/D, random-sign null, and spectral diagnostics:")
    print(f"{'n':>2} {'e':>2} {'#k':>3} {'#act':>5} {'S2/D':>7} "
          f"{'S2/null':>8} {'z':>7} {'PR':>6} {'top':>6} {'effR':>6}")
    max_ratio = 0.0
    max_info = None
    for n in range(3, nmax + 1):
        e = max(1, int(THETA_PRIME * n))
        Fs = [[0] * n + [1]]
        if nsample > 1:
            Fs.append([rng.randrange(p) for _ in range(n - 1)] + [1])
        for F in Fs:
            d = diagnostics(field, F, e, rng=rng)
            if d is None:
                continue
            max_ratio = max(max_ratio, d['ratio'])
            if d['ratio'] == max_ratio:
                max_info = (n, e, F)
            print(f"{n:2d} {e:2d} {d['nk']:3d} {d['nact']:5d} "
                  f"{d['ratio']:7.3f} {d['null_ratio']:8.3f} "
                  f"{d['z']:7.2f} {d['pr']:6.2f} {d['top']:6.3f} "
                  f"{d['eff_rank']:6.2f}")
    print(f"  max S2/D = {max_ratio:.3f} at (n,e,F)={max_info}")


if __name__ == "__main__":
    run_prime(3, 7)
    run_prime(5, 6)
