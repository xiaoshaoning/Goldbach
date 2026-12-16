"""Check affine / reciprocal symmetry claims in the UABS proof architecture.

For small F_p[t], tests covariance of S_D(k):
  - translation f(t) -> f(t+c), k(t) -> k(t+c): always expected;
  - scaling f(t) -> lambda^{-deg f} f(lambda t), k likewise: expected only
    when lambda^{d-D}=1 (fixed slice D, d=deg Q);
  - reciprocal maps are checked for mu preservation on nonzero-constant
    polynomials, but not a clean slice symmetry.
"""
import random
import sys

sys.path.insert(0, '.')
from smallff import SmallField
import ff_aoki_check as A
import lemma_bc_probe as P

THETA_PRIME = 0.478


def padd(a, b, p):
    n = max(len(a), len(b))
    return trim([((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p
                 for i in range(n)])


def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def translate(f, c, p):
    res = [0]
    for a in reversed(f):
        # res = res*(t+c) + a
        res = padd(pmul(res, [c % p, 1], p), [a % p], p)
    return trim(res)


def pmul(a, b, p):
    c = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    c[i + j] = (c[i + j] + ai * bj) % p
    return trim(c)


def scale_monic(f, lam, p):
    m = len(f) - 1
    inv = pow(lam, -1, p)
    out = [f[i] * pow(lam, i, p) * pow(inv, m, p) % p for i in range(m + 1)]
    return trim(out)


def slice_map(field, F, k):
    rows = P.slice_sums(field, F, k)
    return {D: S for D, S in rows}


def test_prime(p, nmax):
    rng = random.Random(11000 + p)
    field = SmallField(p, nmax)
    trans_ok = trans_bad = 0
    scale_ok = scale_bad = 0
    scale_coincide = 0
    scale_fail_examples = []
    for n in range(4, nmax + 1):
        e = max(1, int(THETA_PRIME * n) - 1) if int(THETA_PRIME * n) > 1 else 1
        F = [rng.randrange(p) for _ in range(n)] + [1]
        ks = A.squarefree_moduli(field, F, range(e, e + 1))
        if not ks:
            continue
        k = ks[0]
        base = slice_map(field, F, k)
        # translations
        for c in range(1, p):
            Ft, kt = translate(F, c, p), translate(k, c, p)
            if len(Ft) - 1 != n or len(kt) - 1 != len(k) - 1:
                continue
            sm = slice_map(field, Ft, kt)
            if sm == base:
                trans_ok += 1
            else:
                trans_bad += 1
        # scalings
        d = n - (len(k) - 1)
        for lam in range(2, p):
            Dtest = max(0, d // 2)
            Fs, ks_ = scale_monic(F, lam, p), scale_monic(k, lam, p)
            sm = slice_map(field, Fs, ks_)
            cond = pow(lam, d - Dtest, p) == 1
            got = sm.get(Dtest) == base.get(Dtest)
            if cond:
                if got:
                    scale_ok += 1
                else:
                    scale_bad += 1
                    if len(scale_fail_examples) < 3:
                        scale_fail_examples.append((n, len(k) - 1, Dtest, lam, cond, got))
            elif got:
                scale_coincide += 1
    print(f"F_{p}[t]: translation ok={trans_ok} bad={trans_bad}; "
          f"scaling cond-true ok={scale_ok} bad={scale_bad}; "
          f"cond-false coincidental equalities={scale_coincide}")
    if scale_fail_examples:
        print("  scale failures:", scale_fail_examples)
    # reciprocity mu-preservation check on nonzero-constant monic f
    recip_ok = recip_bad = zero_const = 0
    for d in range(2, nmax + 1):
        for f in field.polys[d]:
            if f[0] == 0:
                zero_const += 1
                continue
            inv = pow(f[0], -1, p)
            # t^d f(1/t)/f(0)
            rec = [0] * (d + 1)
            for i in range(d + 1):
                rec[d - i] = f[i] * inv % p
            rec = trim(rec)
            if len(rec) - 1 != d:
                continue
            mu_f = field.mu[d][field.encode(f)]
            mu_r = field.mu[d][field.encode(rec)]
            if mu_f == mu_r:
                recip_ok += 1
            else:
                recip_bad += 1
    # zero-constant cases: squarefree only allows v_t=0 or 1
    z_ok = z_bad_mult = 0
    v1_ok = v1_bad = 0
    for d in range(2, nmax + 1):
        for f in field.polys[d]:
            if f[0] != 0:
                continue
            mu_f = field.mu[d][field.encode(f)]
            if f[1] == 0:
                if mu_f == 0:
                    z_ok += 1
                else:
                    z_bad_mult += 1
            else:
                # f = t*g, g monic degree d-1; mu(f) = -mu(g)
                g = f[1:]
                mu_g = field.mu[d - 1][field.encode(g)]
                if mu_f == -mu_g:
                    v1_ok += 1
                else:
                    v1_bad += 1
    print(f"  reciprocal mu check: ok={recip_ok} bad={recip_bad} "
          f"v_t>=2 zero={z_ok} bad={z_bad_mult}; "
          f"v_t=1 ok={v1_ok} bad={v1_bad} (total zero-const={zero_const})")


if __name__ == "__main__":
    test_prime(3, 7)
    test_prime(5, 6)
