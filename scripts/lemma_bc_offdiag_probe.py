"""Probe the off-diagonal cancellation in S2 = sum_{deg k=e} W(k)^2.

Part A: per-modulus off_k = W(k)^2 - sum_{x:k|F-x} w(x)^2, split by mu(k).
Part B: unordered pair decomposition weighted by the number of common
degree-e squarefree moduli, grouped by deg gcd(F-x1,F-x2) (small n).
Evidence only.
"""
import sys

sys.path.insert(0, '.')
import ff_gram as fg
from smallff import SmallField
import ff_aoki_check as A
import lemma_bc_second_moment as SM

THETA_PRIME = 0.478


def mask_list(field, F, e):
    ks = A.squarefree_moduli(field, F, range(e, e + 1))
    items = []
    for x, y, w in SM.endpoint_weight_list(field, F):
        mask = 0
        for idx, k in enumerate(ks):
            if fg.pmod(y, k, field.p) == [0]:
                mask |= 1 << idx
        items.append((x, y, w, mask))
    return ks, items


def part_a(p, nmax):
    field = SmallField(p, nmax)
    print(f"\nF_{p}[t] per-modulus off_k split by mu(k):")
    print(f"{'n':>2} {'e':>2} {'#k':>4} {'sum_off':>9} "
          f"{'#neg':>5} {'off(mu=+1)':>11} {'off(mu=-1)':>11}")
    for n in range(3, nmax + 1):
        e = max(1, int(THETA_PRIME * n))
        F = [0] * n + [1]
        ks, items = mask_list(field, F, e)
        m = len(ks)
        W = [0] * m
        diag = [0] * m
        for x, y, w, mask in items:
            for idx in range(m):
                if mask >> idx & 1:
                    W[idx] += w
                    diag[idx] += w * w
        offs = [W[i] * W[i] - diag[i] for i in range(m)]
        plus = sum(o for i, o in enumerate(offs)
                   if field.mu[e][field.encode(ks[i])] == 1)
        minus = sum(o for i, o in enumerate(offs)
                    if field.mu[e][field.encode(ks[i])] == -1)
        print(f"{n:2d} {e:2d} {m:4d} {sum(offs):9d} "
              f"{sum(1 for o in offs if o < 0):5d} {plus:11d} {minus:11d}")


def part_b(p, nmax):
    field = SmallField(p, nmax)
    print(f"\nF_{p}[t] pair off-diagonal grouped by deg gcd(y1,y2):")
    print(f"{'n':>2} {'e':>2} {'deg gcd':>8} {'pairs':>7} "
          f"{'contrib':>9} {'cumulative':>11}")
    for n in range(3, nmax + 1):
        e = max(1, int(THETA_PRIME * n))
        F = [0] * n + [1]
        ks, items = mask_list(field, F, e)
        # keep items with nonzero mask and w
        active = [it for it in items if it[3] and it[2]]
        by_r = {}
        for i in range(len(active)):
            xi, yi, wi, mi = active[i]
            for j in range(i + 1, len(active)):
                xj, yj, wj, mj = active[j]
                common = mi & mj
                if not common:
                    continue
                cnt = common.bit_count()
                contrib = 2 * wi * wj * cnt
                g = field.gcd(yi, yj)
                r = len(g) - 1
                c, npr = by_r.get(r, (0, 0))
                by_r[r] = (c + contrib, npr + 1)
        cum = 0
        for r in sorted(by_r):
            c, npr = by_r[r]
            cum += c
            print(f"{n:2d} {e:2d} {r:8d} {npr:7d} {c:9d} {cum:11d}")


if __name__ == "__main__":
    part_a(3, 7)
    part_a(5, 6)
    part_b(3, 6)
    part_b(5, 5)
