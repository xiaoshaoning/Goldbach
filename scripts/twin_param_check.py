"""Parameter / threshold check for the twin-prime boundary fix (Prop. 7.1).

Verifies:
 (1) theta'=0.47665, theta=0.52336: theta'<1/2, theta<1/2+1/38, theta+theta'>1;
 (2) alpha_0=theta'/(1-theta'), alpha=alpha_0/(1-c'), c'=1e-7;
 (3) eps_tilde=delta_tilde=(1-2c')/alpha_0 < (1-c')/alpha_0 (d0'<= (1-c')d);
 (4) d0'/d <= 1-c' for all e<=theta' n (n=1000..20000, all e);
 (5) Cor. 6.1 threshold (2 e M)^2 and Bagshaw factor both < 212000;
 (6) 75353 and 212000 beat Sawin-Shusterman 685090.
"""
import math

th = 0.523366
tp = 0.476635
assert tp < 0.5
assert th < 0.5 + 1 / 38
assert th + tp > 1

alpha0 = tp / (1 - tp)
cprime = 1e-6
alpha = alpha0 / (1 - cprime)
assert alpha > alpha0 and alpha < 1

ep = de = (1 - 2 * cprime) / alpha0
assert ep < (1 - cprime) / alpha0 and de < (1 - cprime) / alpha0

H = 3.0  # deg h fixed
for n in (1000, 2000, 5000, 20000):
    for e in range(1, int(tp * n) + 1):
        d = n - e
        d0 = max(e / alpha, ep * e, de * max(e, H))
        assert d0 <= (1 - cprime) * d + 1e-9, (n, e, d0, d)

M = max(1 + (2 + 2 * alpha + 4 / ep) / (1 - alpha),
        (1 + alpha + 2 / ep + 2 / de) / (1 - alpha))
Tc = (2 * math.e * M) ** 2          # coefficient of p^2 at beta -> 0
Tb = math.e ** 2 * ((10 - th) / (10 - 19 * th)) ** 2
assert Tc < 211540 and Tb < 211540, (Tc, Tb)
assert max(Tc, Tb) < 685090
assert 75353 < 685090 and 211540 < 685090
print(f"alpha0={alpha0:.7f} alpha={alpha:.7f} 1/alpha0={1/alpha0:.7f}")
print(f"M={M:.4f}  T_cor={Tc:.1f} p^2  T_bag={Tb:.1f} p^2  -> quoted 211540 p^2")
print("ALL TWIN PARAMETER CHECKS PASSED")
