"""Scaling and decomposition diagnostics for the Lemma BC restricted sum.

For p=3 (n<=8) and p=5 (n<=7), samples several monic F and all squarefree
moduli k coprime to F with 1 <= deg k <= floor(0.478 n).  Reports:
  - rms/max of the restricted sum W(k)=T_F(k)*mu(k) and unrestricted A(k),
    normalized by q^d (d=n-e), and effective exponent
    c_eff = 1 - log_q(rms)/d;
  - slice and prime-power decomposition for a largest-|W| modulus at the
    boundary degree.
Evidence/diagnostics only; finite small n cannot prove an asymptotic bound.
"""
import math
import random
import sys

sys.path.insert(0, '.')
import ff_gram as fg
from smallff import SmallField
import ff_aoki_check as A
import lemma_bc_probe as P

THETA_PRIME = 0.478


def sample_endpoints(p, n, count, rng):
    Fs = [[0] * n + [1]]
    if count > 1:
        Fs.append([1] + [0] * (n - 1) + [1])
    while len(Fs) < count:
        Fs.append([rng.randrange(p) for _ in range(n)] + [1])
    return Fs[:count]


def summarize(values):
    nvals = len(values)
    if not nvals:
        return None
    mean = sum(values) / nvals
    rms = math.sqrt(sum(v * v for v in values) / nvals)
    maxabs = max(abs(v) for v in values)
    return nvals, mean, rms, maxabs


def scaling_table(p, nmax, nsample=3):
    rng = random.Random(2000 + p)
    field = SmallField(p, nmax)
    print(f"\nF_{p}[t] restricted W(k)=T_F(k)mu(k) vs unrestricted A(k):")
    print(f"{'n':>2} {'e':>2} {'d':>2} {'#F':>3} {'#k':>4} "
          f"{'rmsW/q^d':>10} {'maxW/q^d':>10} {'c_effW':>8} "
          f"{'rmsA/q^d':>10} {'c_effA':>8}")
    for n in range(2, nmax + 1):
        emax = int(THETA_PRIME * n)
        if emax < 1:
            continue
        Fs = sample_endpoints(p, n, nsample, rng)
        endpoints = [(F, A.endpoint_data(field, F)) for F in Fs]
        for e in range(1, emax + 1):
            d = n - e
            Ws = []
            As = []
            nk = 0
            for F, ep in endpoints:
                ks = A.squarefree_moduli(field, F, range(e, e + 1))
                nk = len(ks)
                for k in ks:
                    T = A.residue_sum(ep, k)
                    mu_k = field.mu[e][field.encode(k)]
                    Ws.append(T * mu_k)
                    As.append(P.A_sum(field, F, k))
            sw = summarize(Ws)
            sa = summarize(As)
            if sw is None or sw[2] == 0:
                continue
            _, _, rmsW, maxW = sw
            _, _, rmsA, _ = sa
            logq = math.log(p)
            cW = 1.0 - math.log(rmsW) / (d * logq)
            cA = 1.0 - math.log(rmsA) / (d * logq)
            print(f"{n:2d} {e:2d} {d:2d} {len(Fs):3d} {nk:4d} "
                  f"{rmsW / p ** d:10.3e} {maxW / p ** d:10.3e} {cW:8.3f} "
                  f"{rmsA / p ** d:10.3e} {cA:8.3f}")


def decomposition_row(p, n, F, ep, field):
    e = int(THETA_PRIME * n)
    ks = A.squarefree_moduli(field, F, range(e, e + 1))
    if not ks:
        return
    best = max(ks, key=lambda k: abs(A.residue_sum(ep, k)))
    e = len(best) - 1
    n = len(F) - 1
    T = A.residue_sum(ep, best)
    mu_k = field.mu[e][field.encode(best)]
    W = T * mu_k
    rows = P.slice_sums(field, F, best)
    max_slice = max((abs(S) / p ** D for D, S in rows), default=0.0)
    irr = fg.monic_irreducibles(p, n)
    primes = P.factors_of(field, best, irr)
    terms = P.multi_series(field, F, best, primes)
    sum_series = sum(v for _, _, v in terms)
    total_abs = sum(abs(v) for _, _, v in terms)
    tail_abs = sum(abs(v) for deg, _, v in terms if deg > n // 2)
    print(f"  p={p} n={n} F={F} k={best} deg k={e} mu(k)={mu_k} "
          f"W={W} slices={[(D, S) for D, S in rows]} "
          f"max|S_D|/q^D={max_slice:.3f}")
    print(f"    primes={len(primes)} series_sum={sum_series} "
          f"terms={len(terms)} sum_abs={total_abs} "
          f"tail_abs(deg>n/2)={tail_abs}")


def decomposition(p, nmax):
    rng = random.Random(3000 + p)
    field = SmallField(p, nmax)
    n = nmax
    Fs = sample_endpoints(p, n, 2, rng)
    print(f"\ndecomposition at boundary degree (p={p}, n={n}):")
    for F in Fs:
        ep = A.endpoint_data(field, F)
        decomposition_row(p, n, F, ep, field)


if __name__ == "__main__":
    scaling_table(3, 8)
    scaling_table(5, 7)
    decomposition(3, 8)
    decomposition(5, 7)
