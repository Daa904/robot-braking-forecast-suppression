# Reproducing Section IV-D and Section V-B

For manuscript v2.6 use [v1.3.1](https://github.com/Daa904/robot-braking-forecast-suppression/releases/tag/v1.3.1). Run these commands from the extracted repository root with assertions enabled.

~~~sh
python -B -X utf8 revision26/verify.py
python -B -X utf8 revision26/verify.py --figure
python -B -X utf8 revision26/verify.py --all
~~~

The first command needs only the Python standard library. It checks Table I, stored results, the two roots, the event sets and threshold equalities. The other two commands use [NumPy](../requirements.txt). The `--figure` option rebuilds the Fig. 2 certificate. The `--all` option also checks the general Bernstein test and the sixth decision. Each run first calls the [unchanged v2.5 verifier](../revision25/verify.py), which prints its original version. The final line for this release should read `PASS manuscript v2.6 / replication package v1.3.1`. No command launches Webots.

## Which guarantee applies across C?

The parameter `a` sets the lower end of the persistence range `[a, 0.95]`. At `a = 0.70`, Theorem 2 covers both R and L. Across C the upper bound uses R with weights `(2, 3, 2)/7` on H2, H3 and H. The proof leaves L's performance at other values of `a` open. The [interval calculation](../revision25/README.md#fig-2-and-the-interval-c-calculation) explains the matching lower bound.

At `p = 0.05` the 3% cap gives `1 − 0.03/p = 2/5`. Substituting `α = a` into (7) gives `r₂(a) = (20a² − 2a + 1)/19`. The [stored certificate](../replication/core/实验结果/随机分区36/certificate.json) identifies C as `[u2, v1)`.

| Boundary | Risk at equality | Polynomial with root a | Approximate a |
| --- | --- | --- | ---: |
| u2, included | p(1 − a²) = 0.03 | 5a² − 2 | 0.632455532 |
| v1, excluded | p(1 − a r₂(a)) = 0.03 | 100a³ − 10a² + 5a − 38 | 0.735135912 |

Both products increase strictly on the parameter range. The checker evaluates the risks at the two rational bounds around each root. The decimal values are for display. The right root belongs to the next interval D.

## Why do the two counts differ?

At one fixed state every retained slot has a single time `z_l`. Ordering omissions by `z_i + τ` makes the sets of retained slots with `z_l ≤ z_i + τ` nested. Section IV-D counts 9,366 distinct events. The more general enumeration in Section V-B assigns guards freely. Its 30,011 assignments yield 18,306 distinct unions of erasure words. The checker uses the [same event encoding](../revision25/events.py) to verify that the first family is a proper subset of the second. Every word in any one evaluation still uses the same state.

## Clearance and strict inequalities

For one erasure word, let `s` be the event time with retained packets and `m` the minimum arrival-adjusted time of the successfully delivered omissions, or infinity if there are none. The full schedule gives `min(s, m)`. The gap exceeds `τ` precisely when some delivered omission has `z_i + τ < s`.

Equation (1) makes this equivalent to both `c > z_i + τ` and loss of every retained slot with `z_l ≤ z_i + τ`. Here `c = min(r_c, h_x(P))`. Only when `r_c ≥ h_x(P)` can the clearance term be dropped from that minimum without changing its value. The [archived replay](../revision24/replay.py) already uses this minimum and a strict comparison.

For example, with times in milliseconds, take `h_x(P) = 100`, `z_i = 70` and `τ = 20`. If only the omission is delivered, clearance at 90 gives a gap of 20 and passes. Clearance at 91 gives a gap of 21 and fails. A retained delivery at 90 restores a pass in the latter case. These are deterministic checks of (1) and (10), with no changes to the simulations.
