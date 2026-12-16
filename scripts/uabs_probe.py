"""Exhaustive/sampled diagnostics for the invented UABS bound.

Checks |S_D(k)| <= C p^(D/2) for slices S_D(k)=sum_{h in M_D}
Lambda(a+kh)mu(k(Q-h)), and the derived W, S2, linear-sum ratios.
Items:
 1. exhaustive over all monic F (small p,n) and all squarefree k
 2. larger randomized sampling
 3. weakened inequalities (poly allowance, S2, linear sum)
 4. worst-case structural classification by D/d and prime factors
Evidence only; finite cases cannot prove asymptotic uniformity.
"""
import random
import sys

sys.path.insert(0, '.')
import ff_gram as fg
from smallff import SmallField
import ff_aoki_check as A
import lemma_bc_probe as P

THETA_PRIME = 0.478


def slice_rows(field, F, k):
    return P.slice_sums(field, F, k)


def W_and_T(field, F, k, ep=None):
    ep = ep or A.endpoint_data(field, F)
    T = A.residue_sum(ep, k)
    mu_k = field.mu[len(k) - 1][field.encode(k)]
    return T * mu_k, T


def primes_count(p, k):
    if len(k) == 1:
        return 0
    irr = fg.monic_irreducibles(p, len(k) - 1)
    x = list(k)
    cnt = 0
    for irrpoly in irr:
        while fg.pmod(x, irrpoly, p) == [0]:
            cnt += 1
            x, _ = fg.pdivmod(x, irrpoly, p)
        if len(x) == 1:
            break
    return cnt


def record_slice_stats(p, F, k, rows, stats, structural, struct_pc, pc):
    d = len(F) - 1 - (len(k) - 1)
    e = len(k) - 1
    for D, S in rows:
        scale = p ** (D / 2.0)
        ratio = abs(S) / scale
        if ratio > stats['max_slice']:
            stats['max_slice'] = ratio
            stats['worst_slice'] = (p, len(F) - 1, e, D, d, F, k, S,
                                     primes_count(p, k))
        # polynomial allowance checks
        stats['max_poly1'] = max(stats['max_poly1'], ratio / max(1, D))
        stats['max_poly2'] = max(stats['max_poly2'], ratio / max(1, D) ** 2)
        bin_idx = min(3, int(4 * D / d)) if d else 0
        structural[bin_idx] = max(structural[bin_idx], ratio)
        struct_pc[min(3, pc)] = max(struct_pc[min(3, pc)], ratio)


def exhaustive(p, nmax):
    field = SmallField(p, nmax)
    stats = {'max_slice': 0.0, 'max_W': 0.0, 'max_S2qn': 0.0,
             'max_lin': 0.0, 'max_poly1': 0.0, 'max_poly2': 0.0,
             'worst_slice': None, 'worst_W': None}
    structural = [0.0] * 4
    struct_pc = [0.0] * 4
    total_F = total_pairs = total_slices = 0
    for n in range(3, nmax + 1):
        emax = max(1, int(THETA_PRIME * n))
        for F in field.polys[n]:
            total_F += 1
            ep = A.endpoint_data(field, F)
            for e in range(1, emax + 1):
                ks = A.squarefree_moduli(field, F, range(e, e + 1))
                Ws = []
                S2 = 0
                for k in ks:
                    total_pairs += 1
                    W, T = W_and_T(field, F, k, ep)
                    Ws.append(W)
                    S2 += W * W
                    d = n - e
                    wr = abs(W) / (p ** (d / 2.0))
                    if wr > stats['max_W']:
                        stats['max_W'] = wr
                        stats['worst_W'] = (p, n, e, F, k, W)
                    pc = primes_count(p, k)
                    rows = slice_rows(field, F, k)
                    total_slices += len(rows)
                    record_slice_stats(p, F, k, rows, stats, structural, struct_pc, pc)
                if ks:
                    lin = sum(abs(w) for w in Ws) / (p ** ((n + e) / 2.0))
                    stats['max_lin'] = max(stats['max_lin'], lin)
                    stats['max_S2qn'] = max(stats['max_S2qn'], S2 / (p ** n))
    return stats, structural, struct_pc, (total_F, total_pairs, total_slices)


def sampled(p, nmax, samples=2):
    rng = random.Random(14000 + p)
    field = SmallField(p, nmax)
    stats = {'max_slice': 0.0, 'max_W': 0.0, 'max_S2qn': 0.0,
             'max_lin': 0.0, 'max_poly1': 0.0, 'max_poly2': 0.0,
             'worst_slice': None, 'worst_W': None}
    structural = [0.0] * 4
    struct_pc = [0.0] * 4
    count_slices = 0
    for n in range(max(3, nmax - 1), nmax + 1):
        Fs = [[0] * n + [1]]
        while len(Fs) < samples:
            Fs.append([rng.randrange(p) for _ in range(n - 1)] + [1])
        emax = max(1, int(THETA_PRIME * n))
        for F in Fs:
            ep = A.endpoint_data(field, F)
            for e in range(1, emax + 1):
                # sample up to 8 moduli per degree e
                ks = A.squarefree_moduli(field, F, range(e, e + 1))
                rng.shuffle(ks)
                ks = ks[:8]
                Ws = []
                S2 = 0
                for k in ks:
                    W, T = W_and_T(field, F, k, ep)
                    Ws.append(W)
                    S2 += W * W
                    d = n - e
                    wr = abs(W) / (p ** (d / 2.0))
                    if wr > stats['max_W']:
                        stats['max_W'] = wr
                        stats['worst_W'] = (p, n, e, F, k, W)
                    pc = primes_count(p, k)
                    rows = slice_rows(field, F, k)
                    count_slices += len(rows)
                    record_slice_stats(p, F, k, rows, stats, structural, struct_pc, pc)
                if ks:
                    lin = sum(abs(w) for w in Ws) / (p ** ((n + e) / 2.0))
                    stats['max_lin'] = max(stats['max_lin'], lin)
                    stats['max_S2qn'] = max(stats['max_S2qn'], S2 / (p ** n))
    return stats, structural, struct_pc, count_slices


def main():
    print("Exhaustive UABS search:")
    allstats = []
    all_struct = [0.0] * 4
    all_pc = [0.0] * 4
    for p, nmax in [(3, 6), (5, 4), (7, 3)]:
        st, struct, spc, cnt = exhaustive(p, nmax)
        allstats.append((p, nmax, st, cnt))
        all_struct = [max(a, b) for a, b in zip(all_struct, struct)]
        all_pc = [max(a, b) for a, b in zip(all_pc, spc)]
        print(f"  p={p} n<= {nmax}: F={cnt[0]} pairs={cnt[1]} slices={cnt[2]} "
              f"maxS={st['max_slice']:.3f} maxW={st['max_W']:.3f} "
              f"maxS2/q^n={st['max_S2qn']:.3f} maxlin={st['max_lin']:.3f} "
              f"poly1={st['max_poly1']:.3f} poly2={st['max_poly2']:.3f}")
        print(f"    worst slice={st['worst_slice']}")
        print(f"    worst W={st['worst_W']}")

    print("\nLarger randomized sampling:")
    for p, nmax in [(3, 9), (5, 7), (7, 5)]:
        st, struct, spc, cnt = sampled(p, nmax, samples=2)
        all_struct = [max(a, b) for a, b in zip(all_struct, struct)]
        all_pc = [max(a, b) for a, b in zip(all_pc, spc)]
        print(f"  p={p} n={nmax-1},{nmax}: slices={cnt} "
              f"maxS={st['max_slice']:.3f} maxW={st['max_W']:.3f} "
              f"maxS2/q^n={st['max_S2qn']:.3f} maxlin={st['max_lin']:.3f} "
              f"poly1={st['max_poly1']:.3f} poly2={st['max_poly2']:.3f}")
        print(f"    worst slice={st['worst_slice']}")

    print("\nStructural classification of slice ratios by D/d bins "
          "[0,.25),[.25,.5),[.5,.75),[.75,1]:")
    labels = ["[0,.25)", "[.25,.5)", "[.5,.75)", "[.75,1]"]
    for lab, val in zip(labels, all_struct):
        print(f"  D/d {lab}: max |S_D|/p^(D/2) = {val:.3f}")
    print("  by omega(k) categories [0,1,2,>=3]:")
    for idx, val in enumerate(all_pc):
        print(f"    omega={idx if idx<3 else '>=3'}: max ratio={val:.3f}")

    print("\nWeak inequality maxima across all finite data:")
    all_st = [x[2] for x in allstats]
    print(f"  constant C (|S_D|<=C p^(D/2)): "
          f"{max(s['max_slice'] for s in all_st):.3f}")
    print(f"  polynomial D^1 allowance: "
          f"{max(s['max_poly1'] for s in all_st):.3f}")
    print(f"  polynomial D^2 allowance: "
          f"{max(s['max_poly2'] for s in all_st):.3f}")
    print(f"  S2/q^n max: {max(s['max_S2qn'] for s in all_st):.3f}")
    print(f"  linear sum / q^((n+e)/2) max: "
          f"{max(s['max_lin'] for s in all_st):.3f}")


if __name__ == "__main__":
    main()
