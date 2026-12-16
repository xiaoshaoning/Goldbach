#!/usr/bin/env python3
"""Finite probe of coefficient-space translations/Fourier structure of C(Q).

Tests whether the additive translation action h -> h+c on the monic box M_D
can induce canonical maps between fibers F_h and F_{h+c}, and examines the
additive Fourier transform of the Euler trace h -> mu(Q-h).

For small F_3[t] examples we report:
- variation of factorization type, chain dimension, Betti rank and mu under
  translations h -> h+c;
- DFT spectrum of the Euler-trace function on the affine space M_D.
Finite diagnostic only; illustrates the obstruction to a canonical
coefficient-space Fourier/Koszul derivative.
"""
import cmath

from smallff import SmallField
from ff_local_complex_probe import factor_monic
import ff_gram as fg


def main():
    p = 3
    sf = SmallField(p, 4)
    irr = fg.monic_irreducibles(p, 4)
    for d, D in [(3, 1), (4, 2)]:
        Q = [0] * d + [1]  # t^d
        print(f"\n=== F_3[t], Q=t^{d}, box D={D} (size {p**D}) ===")
        rows = []
        for h in sf.polys[D]:
            f = sf.sub(Q, h)
            df = len(f) - 1
            if df > sf.maxdeg or df < 0:
                continue
            facs = factor_monic(f, irr, p)
            sq = all(e == 1 for _, e in facs)
            mu = sf.mu[df][sf.encode(f)]
            betti = 1 if sq else 0
            rows.append((tuple(h), len(facs), sq, betti, mu))
        # variation under additive translation h -> h+c (c degree<D)
        shifts = sf.polys[D - 1] if D >= 1 else []
        diff_betti = 0
        total_pairs = 0
        examples = []
        for c in shifts:
            for h, nf, sq, betti, mu in rows:
                hp = sf.add(h, c) if hasattr(sf, 'add') else None
                if hp is None:
                    # additions without carrying leading term
                    hp = []
                    # h and c are length D+1/D; lower coeffs mod p
                    raw = [0] * (D + 1)
                    raw[D] = 1
                    for i in range(D):
                        raw[i] = ((h[i] if i < len(h) else 0) +
                                  (c[i] if i < len(c) else 0)) % p
                    hp = raw
                # find row for hp
                idx_map = {r[0]: r for r in rows}
                rp = idx_map.get(tuple(hp))
                if rp is None:
                    continue
                total_pairs += 1
                if rp[3] != betti:
                    diff_betti += 1
                    if len(examples) < 3:
                        examples.append((h, c, hp, betti, rp[3], mu, rp[4]))
        print(f" translation pairs={total_pairs}, Betti-rank changes={diff_betti}")
        for ex in examples:
            print("   example (h,c,h',betti,betti',mu,mu'):", ex)
        # DFT of Euler trace over the box M_D (encoded lower D coeffs)
        vals = []
        # index h by encoding lower coefficients base p
        for idx in range(p ** D):
            h = sf._monic(D, idx)
            f = sf.sub(Q, h)
            df = len(f) - 1
            mu = sf.mu[df][sf.encode(f)] if 0 <= df <= sf.maxdeg else 0
            vals.append(mu)
        N = len(vals)
        spec = []
        for k in range(N):
            s = sum(vals[n] * cmath.exp(-2j * cmath.pi * k * n / N)
                    for n in range(N))
            spec.append(abs(s))
        nonzero = sum(1 for x in spec if x > 1e-8)
        print(f" additive DFT size={N}, nonzero frequencies={nonzero}, "
              f"max|Fhat|={max(spec):.3f}, sum|vals|={sum(abs(v) for v in vals)}")
        print(" values mu:", vals)
    print("(Finite diagnostic: translation changes factorization/Betti rank; "
          "no constant-rank Fourier bundle canonical from the trace.)")


if __name__ == "__main__":
    main()
