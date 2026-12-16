"""Finite probes of U_L=(1+t F_p[t]/t^L)^x transforms.

Part A: group order/filtration/invariant statistics of U_L and log test.
Part B: exact scalar-line reciprocal identity for the affine-box mu sum:
  sum_{h in M_D, f(0)!=0} mu(f) = sum_{s in F_p^*} a_d(s R),
where f=Q-h, d=deg Q, D=d-L+1 and R=(1,f_{d-1},...,f_D) fixed.
Evidence only.
"""
import random
import sys

sys.path.insert(0, '.')
from smallff import SmallField


def pmul_trunc(a, b, p, L):
    out = [0] * L
    for i in range(L):
        if a[i]:
            for j in range(L - i):
                if b[j]:
                    out[i + j] = (out[i + j] + a[i] * b[j]) % p
    return tuple(out)


def ppow(a, e, p, L):
    res = (1,) + (0,) * (L - 1)
    base = a
    while e:
        if e & 1:
            res = pmul_trunc(res, base, p, L)
        base = pmul_trunc(base, base, p, L)
        e >>= 1
    return res


def unit_group_stats(p, L):
    ident = (1,) + (0,) * (L - 1)
    elems = []
    # principal units: constant 1, other L-1 coeffs arbitrary
    from itertools import product
    for tail in product(range(p), repeat=L - 1):
        elems.append((1,) + tail)
    order_dist = {}
    for u in elems:
        # order is a p-power; find smallest k with u^(p^k)=1
        k = 0
        v = u
        while v != ident:
            v = ppow(v, p, p, L)
            k += 1
            if k > L + 2:
                break
        order_dist[k] = order_dist.get(k, 0) + 1
    # filtration U_k={u==1 mod t^k}, k=1..L (U_1=U, U_L={1})
    filt = []
    for k in range(1, L + 1):
        cnt = sum(1 for u in elems if all(c == 0 for c in u[1:k]))
        filt.append(cnt)
    return len(elems), order_dist, filt


def log_trunc(u, p, L):
    # log(1+x)=sum_{n=1}^{L-1} (-1)^(n+1) x^n/n if n not 0 mod p
    x = list(u)
    x[0] = (x[0] - 1) % p
    res = [0] * L
    powx = [1] + [0] * (L - 1)
    for n in range(1, L):
        powx = pmul_trunc(powx, tuple(x), p, L)
        if n % p == 0:
            return None
        coef = (1 if n % 2 == 1 else -1) * pow(n, -1, p) % p
        for i in range(L):
            res[i] = (res[i] + coef * powx[i]) % p
    return tuple(res)


def log_test(p, L):
    from itertools import product
    elems = [(1,) + tail for tail in product(range(p), repeat=L - 1)]
    ok = bad = None_log = 0
    for u in elems[:min(len(elems), 50)]:
        lu = log_trunc(u, p, L)
        if lu is None:
            None_log += 1
            continue
        for v in elems[:min(len(elems), 30)]:
            lv = log_trunc(v, p, L)
            if lv is None:
                continue
            luv = log_trunc(pmul_trunc(u, v, p, L), p, L)
            if luv == tuple((lu[i] + lv[i]) % p for i in range(L)):
                ok += 1
            else:
                bad += 1
    return ok, bad


def scalar_line_check(p, d, L, rng):
    # D = d-L+1; choose random monic Q degree d
    D = d - L + 1
    if D < 1:
        return None
    field = SmallField(p, max(d, L))
    Q = [rng.randrange(p) for _ in range(d)] + [1]
    # fixed high coefficients f_D..f_{d-1} of f=Q-h: f_D=Q_D-1, f_k=Q_k for k>D
    hs = field.polys[D]
    left_nonzero = 0
    left_zero = 0
    for h in hs:
        f = field.sub(Q, h)
        mu_f = field.mu[d][field.encode(f)]
        if f[0] != 0:
            left_nonzero += mu_f
        else:
            left_zero += mu_f
    # reciprocal residue R mod t^L: R_0=1, R_k=f_{d-k} fixed high coeffs
    # take any h to get fixed high coefficients (e.g. t^D)
    h0 = [0] * D + [1]
    f0 = field.sub(Q, h0)
    R = [1] + [f0[d - k] for k in range(1, L)]
    # compute a_d(r) for all unit residues mod t^L by enumerating monic deg d
    sums = {}
    for g in field.polys[d]:
        if g[0] == 0:
            continue
        r = tuple(g[:L])
        sums[r] = sums.get(r, 0) + field.mu[d][field.encode(g)]
    line_sum = 0
    for s in range(1, p):
        r = tuple((s * c) % p for c in R)
        line_sum += sums.get(r, 0)
    return left_nonzero, line_sum, left_zero


def main():
    print("Principal-unit group U_L probes:")
    for p, Ls in [(3, range(2, 6)), (5, range(2, 4))]:
        for L in Ls:
            size, dist, filt = unit_group_stats(p, L)
            lres = log_test(p, L)
            print(f"  p={p} L={L} |U|={size} order_p-exp dist={dist} "
                  f"filtration={filt} log(ok,bad)={lres}")
    print("\nScalar-line reciprocal identity checks (nonzero f(0) part):")
    rng = random.Random(13000)
    for p, d, Ls in [(3, 5, [2, 3, 4]), (5, 4, [2, 3])]:
        for L in Ls:
            res = scalar_line_check(p, d, L, rng)
            if res is None:
                continue
            left, line, zero = res
            print(f"  p={p} d={d} L={L}: left_nonzero={left} "
                  f"line_sum={line} zero_part={zero} match={left == line}")


if __name__ == "__main__":
    main()
