"""Universality check for the FF boundary second moment across q and F.

For p=3 (n<=8) and p=5 (n<=7), compares F=t^n, F=t^n+1 and random monic F
of degree n, reporting the normalized boundary second moment B/q^n and
uncentered part U/q^n at e=floor(n/2).  Evidence only (no proof).
"""
import random
import sys

sys.path.insert(0, '.')
from smallff import SmallField
import ff_aoki_check as A


def random_monic(p, n, rng):
    return [rng.randrange(p) for _ in range(n)] + [1]


def run_prime(p, nmax, nsample=3):
    rng = random.Random(1000 + p)
    field = SmallField(p, nmax)
    print(f"\nF_{p}[t]: normalized B/q^n and U/q^n (e=floor(n/2))")
    print(f"{'n':>2} {'e':>2} {'#k range':>11} {'B/q^n base':>11} "
          f"{'B/q^n rand':>15} {'U/q^n base':>11} {'U/q^n rand':>15}")
    for n in range(2, nmax + 1):
        e = n // 2
        polys = [[0] * n + [1], [1] + [0] * (n - 1) + [1]]
        polys += [random_monic(p, n, rng) for _ in range(nsample)]
        rows = [A.boundary_stats(field, F) for F in polys]
        base, rest = rows[0], rows[1:]
        b_rest = [st.B / p ** n for st in rest]
        u_rest = [st.U / p ** n for st in rest]
        ks = [st.n_k for st in rows]
        print(f"{n:2d} {e:2d} {min(ks):4d}-{max(ks):<5d} "
              f"{base.B/p**n:11.4f} "
              f"{min(b_rest):6.4f}-{max(b_rest):<8.4f} "
              f"{base.U/p**n:11.4f} "
              f"{min(u_rest):6.4f}-{max(u_rest):<8.4f}")


if __name__ == "__main__":
    run_prime(3, 8)
    run_prime(5, 7)
