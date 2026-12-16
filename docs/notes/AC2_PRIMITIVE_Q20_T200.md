# Primitive-conductor cached AC2 scans: Q<=20,T<=100 and T<=200

New script `scripts/ac2_primitive_probe.py`:
- generates all characters mod q<=Qmax, reduces each to its unique primitive
  inducing character (critical-line zeros unchanged; omitted Euler factors
  have zeros on Re(s)=0);
- caches zeros once per primitive conductor; uses real/conjugate symmetry
  and multiprocessing (`--workers`);
- evaluates sharp, Fejer `(1-|g|/T)_+`, and Gauss `exp(-(g/T)^2)` windows.

## Larger Q: q<=20, T<=100

q=2..20 has 127 total characters but only 80 unique primitive characters.
Run Tmax=100, Tcuts 25/50/100, logx=10/100, workers=12: ~2 min.

Sharp window sums:
- logx=10: sum_max/(Q^2*T) = 0.3890 (T=25), 0.4091 (T=50), 0.4059 (T=100);
- logx=100: 0.4266, 0.4454, 0.4307.

At T=100:
- largest max/(phi*T) = 1.4905 (q=19, logx=10) and 1.5212 (q=7, logx=100);
- largest max/avg ~1.43; all q<=20 <=1.53;
- largest sharp off-diagonal ratio offF2/(T^2 log^2(qT)) is 0.09095
  (q=19, logx=10) and 0.14514 (q=19, logx=100); q=17 gives 0.0803/0.1058
  and q=13 gives 0.0399/0.0570, while composites mostly <=0.03.
  For Fejer/Gauss the corresponding maxima at T=100 are much lower
  (about 0.019/0.043 at q=19, logx=10).

Off-diagonal ratio decreases with T at individual moduli, e.g. q=19
logx=10: 0.633 (T=25), 0.244 (T=50), 0.091 (T=100).

## Larger T: q<=11, T<=200

q=2..11 has 41 chars, 26 primitive chars. Run Tmax=200, Tcuts
25/50/100/200, workers=12: ~1.8 min.

Sharp q-summary:
- logx=10: sum_max/(Q^2*T) = 0.3031, 0.3531, 0.4102, 0.3972 for T=25,50,100,200;
- logx=100: 0.3470, 0.3596, 0.3974, 0.4132.

At q=11 (sharp, logx=10):
- T=100: max/avg=1.311, max/(phiT)=1.324, offdiag ratio=0.0247;
- T=200: max/avg=1.186, max/(phiT)=1.248, offdiag ratio=0.0117.
At q=7: offdiag 0.0144 -> 0.00494; q=9: 0.0125 -> 0.00452.

## Sharp vs smoothed windows at T=25 (q<=20 run)

Example q=19, T=25, logx=10:
| window | max/avg | max/(phiT) | offdiag ratio |
|---|---:|---:|---:|
| sharp | 1.759 | 1.790 | 0.633 |
| Fejer | 2.033 | 0.555 | 0.059 |
| Gauss | 1.806 | 1.064 | 0.198 |

logx=100 similar.  Smoothing strongly reduces absolute max and
off-diagonal energy (boundary/sharp-cutoff component), but max/avg at T=25
stays ~1.8-2.2 under all windows: the short-height excursion is not only a
sharp-cutoff artifact.  At T=100 sharp max/avg drops to ~1.2-1.43.

q-summary at T=100, logx=10:
- sharp sum_max/(Q^2T)=0.4059;
- Fejer=0.1253 (weights average ~1/2);
- Gauss=0.2336 (weights average ~0.6);
normalized shape in q remains similar.

## Caveats

- Finite numerical diagnostic only; zeros assumed/found on Re(s)=1/2.
- zeros very close to Tmax can be missed when scanning stops at Tmax
  (observed q=5 zero at 99.838 missed with Tmax=100 but found with 200);
  T=25/50 in the Q=20 run have margin, and T=100 in the T=200 run does.
- Gauss window at T=Tmax uses truncated zero list (tail beyond Tmax
  omitted); use T < Tmax for clean Gauss comparisons.
- Still far from uniform q<=x^{1-eps}; no proof.
