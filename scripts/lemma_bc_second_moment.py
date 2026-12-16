"""Diagonal/off-diagonal decomposition of the restricted second moment.

For squarefree k coprime to F, let
    W(k) = T_F(k) mu(k)
         = mu(k) sum_{x monic deg<n, x==F(k)} Lambda(x) mu(F-x).
Then
    S2(F,e) = sum_{deg k=e} W(k)^2
            = sum_{x1,x2} w(x1) w(x2) #{k in K_e : k | F-x1, k | F-x2},
with w(x)=Lambda(x)mu(F-x).  The diagonal x1=x2 contribution is
    diag = sum_x w(x)^2 #{k in K_e : k | F-x}.
The script compares S2 (direct sum over k), diag and off=S2-diag for p=3,5
and several F, at the boundary degree e=floor(0.478 n).  Evidence only.
"""
import random
import sys

sys.path.insert(0, '.')
import ff_gram as fg
from smallff import SmallField
import ff_aoki_check as A

THETA_PRIME = 0.478


def endpoint_weight_list(field, F):
    """Return [(x, y=F-x, w=Lambda(x)mu(y))] for monic x deg<n."""
    n = len(F) - 1
    mu_n = field.mu[n]
    out = []
    for d in range(n):
        lam_d = field.lam[d]
        for idx, x in enumerate(field.polys[d]):
            lam = lam_d[idx]
            if not lam:
                continue
            y = field.sub(F, x)
            mu_y = mu_n[field.encode(y)]
            if mu_y:
                out.append((x, y, lam * mu_y))
    return out


def second_moment_decomp(field, F, e):
    ks = A.squarefree_moduli(field, F, range(e, e + 1))
    ep = A.endpoint_data(field, F)
    Ws = []
    for k in ks:
        mu_k = field.mu[e][field.encode(k)]
        Ws.append(A.residue_sum(ep, k) * mu_k)
    S2 = sum(w * w for w in Ws)
    diag = 0
    for x, y, w in endpoint_weight_list(field, F):
        cnt = sum(1 for k in ks if fg.pmod(y, k, field.p) == [0])
        diag += w * w * cnt
    return len(ks), S2, diag, S2 - diag


def run_prime(p, nmax, count=2):
    rng = random.Random(4000 + p)
    field = SmallField(p, nmax)
    print(f"\nF_{p}[t] second-moment diagonal/off-diagonal decomposition:")
    print(f"{'n':>2} {'e':>2} {'#k':>4} {'S2/q^n':>10} {'diag/q^n':>10} "
          f"{'off/q^n':>10} {'off/diag':>9}")
    for n in range(3, nmax + 1):
        e = max(1, int(THETA_PRIME * n))
        Fs = [[0] * n + [1]]
        if count > 1:
            Fs.append([rng.randrange(p) for _ in range(n - 1)] + [1])
        rows = [second_moment_decomp(field, F, e) for F in Fs]
        for nk, S2, diag, off in rows:
            qn = p ** n
            ratio = off / diag if diag else float('nan')
            print(f"{n:2d} {e:2d} {nk:4d} {S2/qn:10.3f} {diag/qn:10.3f} "
                  f"{off/qn:10.3f} {ratio:9.2f}")


if __name__ == "__main__":
    run_prime(3, 8)
    run_prime(5, 7)
