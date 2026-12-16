"""Verify the affine-fibration/divisor-cutoff identity for D >= d/2.

For Q monic degree d, D=d-L with s<=D, each divisor pair with
Q-h=gw, deg w=s, deg g=d-s is parameterized by w in M_s and
u in {deg u < D-s}; the top coefficients of g are solved uniquely from w.
Identity:
  S(Q)=sum_{h in M_D} mu(Q-h)
      = -sum_{s=1}^{d-D-1} sum_{w in M_s} sum_{deg u<D-s}
            mu(g0(w)+u).
Evidence/identity check only.
"""
import itertools
import sys

sys.path.insert(0, '.')
from smallff import SmallField


def solve_g0(field, p, Q, d, D, s, w):
    r = d - s
    g = [0] * (r + 1)
    g[r] = 1
    for k in range(d - 1, D - 1, -1):
        target = ((Q[k] if k < len(Q) else 0) - (1 if k == D else 0)) % p
        total = 0
        for j in range(0, min(s, k) + 1):
            idx = k - j
            if idx == k - s:
                continue
            if 0 <= idx <= r:
                total = (total + w[j] * g[idx]) % p
        g[k - s] = (target - total) % p
    return g


def identity_check(field, p, Q, d, D):
    S = sum(field.mu[d][field.encode(field.sub(Q, h))]
            for h in field.polys[D])
    rhs = 0
    for s in range(1, d - D):
        r = d - s
        free = D - s
        if free < 0:
            continue
        for w in field.polys[s]:
            g0 = solve_g0(field, p, Q, d, D, s, w)
            for tail in itertools.product(range(p), repeat=free):
                g = g0[:]
                for i, val in enumerate(tail):
                    g[i] = val
                rhs -= field.mu[r][field.encode(g)]
    return S == rhs, S, rhs


def main():
    print("Affine-fibration divisor-cutoff identity checks:")
    for p, maxd in [(3, 6), (5, 4)]:
        field = SmallField(p, maxd)
        checks = bad = 0
        for d in range(3, maxd + 1):
            for D in range((d + 1) // 2, d):  # D >= d/2
                for Q in field.polys[d]:
                    ok, S, rhs = identity_check(field, p, Q, d, D)
                    checks += 1
                    if not ok:
                        bad += 1
                        if bad <= 3:
                            print(f"  MISMATCH p={p} d={d} D={D} Q={Q} "
                                  f"S={S} rhs={rhs}")
        print(f"  p={p} checks={checks} mismatches={bad}")


if __name__ == "__main__":
    main()
