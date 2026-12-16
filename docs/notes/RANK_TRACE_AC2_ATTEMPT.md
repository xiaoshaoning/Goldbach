# Rank-trace inequality: corrected direction and implications for AC2 / incidence complex

Correction to RANK_TRACE_MIMIC.md: Alpoge--Furman Lemma 3.2 is
    rank P >= 2 tr P + 4 tr Q - 4b - ||P+Q||_HS^2
for Hermitian P >= 0, Q with n_+(Q) <= b.
It is a LOWER bound on the rank of the positive part, obtained from the
lower bound
    ||P+Q||_HS^2 >= 2 tr P - rank P + 4 tr Q - 4b
(using (p_i-n_i)^2 >= 2p_i-1-4n_i and q_j^2 >= 4q_j-4).
(For P=t I_r, Q=0 it reads r >= r(2t-t^2), which is always true (RHS<=r).)
In Alpoge--Furman, it gives a lower bound on the number of simple on-line
zeros from trace and the prime-side HS second moment.

## What this means for our targets

(1) AC2 needs an UPPER bound on the pair-correlation functional F_q, which
    is a zero-side quadratic/HS quantity.  The rank-trace inequality goes
    in the opposite direction: it lower-bounds rank P from an upper bound
    on the HS norm.  To turn it into an upper bound on HS norm one would
    need a lower bound on rank P (number of distinct positive/on-line
    zeros) that is not known (under GRH multiplicities are uncontrolled;
    simplicity is the object of Alpoge--Furman, not a known input).
    Thus the rank-trace lemma does not directly give AC2.

(2) Incidence/exterior complex: its positive-rank part is already huge
    (one class per squarefree integer), so a lower bound on rank from
    trace/HS norm is not the missing small-model statement.  We need a
    small upper bound/compression preserving the alternating Euler trace,
    which is not what Lemma 3.2 supplies.

(3) What the paper's mechanism does supply:
    - the finite-compression idea: replace an infinite/indefinite Weil form
      by a finite d x d matrix G whose trace/HS norm are accessible from
      prime-side second moments;
    - the inertia decomposition G=P+Q with n_+(Q) <= #off-line pairs;
    - the use of HS norm/second moment to extract rank information.
    For AC2 a potential (not yet achieved) analogue would be a finite
    compression of the AP Weil form whose HS norm is exactly a smoothed
    pair-correlation functional; proving an upper bound on that HS norm
    would still require a prime-side second-moment estimate uniform in
    q and a (the missing averaged large-sieve/EH input).

## Status

Corrected the inequality direction in notes; no direct route to AC2 or the
incidence small model from rank-trace alone.  The compression/second-moment
paradigm remains an idea source, but the desired direction (upper bound on
quadratic form/pair correlation) is opposite to Lemma 3.2.
