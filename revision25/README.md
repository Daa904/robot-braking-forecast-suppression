# Checking the proof and comparisons in manuscript v2.5

Run from the root of an extracted copy of [v1.3.0](https://github.com/Daa904/robot-braking-forecast-suppression/releases/tag/v1.3.0). Use Python 3.13.7 with assertions enabled. These checks work offline and do not start Webots or generate new simulation batches. Each command includes the checks above it.

~~~sh
python -B -X utf8 revision25/verify.py
python -B -X utf8 revision25/verify.py --figure
python -B -X utf8 revision25/verify.py --all
~~~

| Option | What is recomputed | Requirements |
| --- | --- | --- |
| Default | Table I, calibration and batch summaries, the nested-event sign test and the consistency of the stored Fig. 2 records | Python standard library |
| `--figure` | All eight Fig. 2 bands, equality at their endpoints, the lower witnesses and upper searches, plus an alternative enumeration | [NumPy 2.5.4](../requirements.txt) |
| `--all` | The general guard unions in (10), their Bernstein signs and the minimal failures for the sixth decision | Same as `--figure` |

The final line should read `PASS manuscript v2.5 / replication package v1.3.0`. The [v2.4 guide](../revision24/README.md) covers full numerical replay, units and evidence provenance. The analysis uses the same policies, simulation records and channel assumptions as v2.4.

## Table I at the design point

The default command runs the [decision-string verifier](../revision24/verify_table.py) through [revision24/verify.py](../revision24/verify.py). It compares the entire histogram with the [prefix recursion](../revision24/results/six-cert.json). For just the histogram run

~~~sh
python -B -X utf8 revision24/verify_table.py revision24/results/six-cert.json
~~~

The 720 target orders yield 1,087,545 descriptions and 18,515 merged records. With at least four active slots and a two-send comparator, 12,395 pairs survive the necessary tests at `a = 0.70`. Grouping by `h = 0, 2, 3` gives 10,002, 1,864 and 529 pairs. Within each pair the three maxima for H2, H3 and H can come from different histories. Every admissible history remains in the search. Relaxing joint realizability and taking separate maxima with nonnegative weights both preserve the direction of the upper bound. The two weighted maxima equal 24 in all three rows. The two paths in Fig. 1 supply the lower bound.

## Fig. 2 and the interval C calculation

Open the [certificate](../replication/core/实验结果/随机分区36/certificate.json), [independent checks](../replication/core/实验结果/随机分区36/independent.json) and [source digests](../replication/core/实验结果/随机分区36/hashes.json). In the JSON, `boundaries` gives exact polynomials and isolating intervals. `bands` contains the path weights, comparator schedules, per-branch mixture weights and counts of unresolved cases. Decimal endpoints below are for orientation only.

| Band | Exact endpoint symbols | Approximate left edge | Optimal randomized count ratio |
| --- | --- | ---: | ---: |
| A | [u1, v0) | 0.400000000 | 21/13 |
| B | [v0, u2) | 0.532579605 | 8/5 |
| C | [u2, v1) | 0.632455532 | 12/7 |
| D | [v1, u3) | 0.735135912 | 5/3 |
| E | [u3, v2) | 0.736806300 | 22/15 |
| F | [v2, v3) | 0.792971251 | 19/13 |
| G | [v3, v4) | 0.793690440 | 16/11 |
| H | [v4, u4) | 0.794572824 | 10/7 |

The right edge u4 is about 0.795270729. The varied parameter is the lower endpoint `a` of the allowed persistence interval `[a, 0.95]`. At `p = 0.05` the C endpoints solve `a² = 2/5` and `a r₂(a) = 2/5`. The C proof uses R with weights 2, 3 and 2 for H2, H3 and H, divided by seven. It does not extend the claim for L at 0.70 to the entire band.

1. **Lower bound.** The length-three upward prefix and the two full paths have minima 1, 2 and 2. Weight them by 4, 3 and 2. Every common decision tree pays at least 24 against a weighted minimum of 14. Averaging over private draws preserves this inequality. See [lower.py](../replication/core/src/revision18/lower.py).
2. **Short counts.** Zero requires silence. For minimum one, let the sole comparator send be at `l`, no later than the first active slot `g`. It must guard all later active omissions `O`, and `g` is at least as strong. Under the common-witness assumption the comparator pays risk at least `p − q({l} ∪ O) ≥ p − q({g} ∪ O)`. The last quantity bounds the risk with `g` alone. Hence H sends once and each extra branch adds at most one, giving at most 12/7. With minimum three, a branch sending all six would need at least five compulsory sends even with every earlier packet present. Thus its count is at most five. For minimum four or more, use six.
3. **Two comparator sends.** In `bands[2].checks[0].stages` the C search starts with 23,260 projected records. After testing the comparator masks, 25,493 pairs need a count bound. These are band-wide candidates. Table I uses different projections and a single design point. Of these pairs, 139 need full strength matrices, yielding 2,961 cases. Only 57 reach the state-order test. The [search](../replication/core/src/revision18/verify.py) keeps both actions when undecided, requires equal greedy decisions at identical histories and rechecks witnesses whenever an accepted skip removes possible states. Different forced sends may have different witnesses. No unresolved case remains above `2X + 3Y + 2Z = 24`. Dividing by seven and by two gives `24/14 = 12/7`.

[proof.py](../replication/core/src/revision18/proof.py) compares its regenerated certificate byte for byte. [audit.py](../replication/core/src/revision18/audit.py) checks ranks, direct maxima on erasure words, exact probability evaluations and causal reserve decisions. The search subdivides A at 0.455 and E at the root `r₄(a) = 2/5`. B has an extra three-send test. The auxiliary cuts do not change the reported ratios.

## Two different event counts

**9,366 events in Section IV-D.** At one fixed state the sets of retained packets protecting individual omissions are nested. Sorting realized advances and recording strict gaps gives 129,548 relations. The [archive](../replication/core/src/revision18/domain.py) maps these to violation events over the 64 erasure words. [events.py](events.py) independently assigns slot roles and enumerates guard chains. The `--figure` check compares the actual event sets, including the empty event.

An empty guard set fails for 4,683 events. Two common guards suffice for another 1,437 cases including the empty event, since `p(α − α⁵) ≤ 0.04 × 5^(−1/4) < 0.03`. For the remaining 3,246 events each contributing word contains an erasure and a success. Holding α fixed, an initial loss or an entry into loss contributes at least `1/p` to the log derivative. Initial success costs at most `1/(1−p)`. At most four success-to-success transitions cost at most `1/(1−p)²` each. The sum stays positive for `0.02 ≤ p ≤ 0.05 ≤ α`.

At `p = 1/20` set `t = (α−p)/(1−α)`. Multiply each word mass by `20⁶(1+t)⁵`. Start with 1 for a loss or 19 for a success. At each transition multiply by the same factor for the new state, adding `20t` to that factor if the state repeats. Sum over the event and subtract 3% of the total. Ignoring zeros, all 3,246 coefficient lists change sign exactly once from positive to negative in ascending powers. Descartes' rule and the endpoint signs give one positive root. A pass at the left endpoint persists through the band. This concerns feasibility only. Risk can have an interior maximum.

[law.py](../replication/core/src/revision18/law.py) checks signs at each included left edge and immediately below the excluded right edge. A skip certified on the left stays feasible. A comparator failing just below the right edge fails throughout. If a conservative guard union passes on the left, each actual event it contains passes there. Persistence applies to those nested events without requiring the enclosing union to be monotone.

**18,306 unions in Section V-B.** Allowing unrestricted guards in (10) gives 30,011 assignments. Of the distinct unions, 13,230 fail at (0.05, 0.70). The remaining 5,076 each contribute 42 coefficients on the fixed rectangle. The `--all` check uses [exact word polynomials](../replication/core/legacy/word_algebra.py) to test all 213,192 signs and finds none positive. A [separate minimality test](../replication/core/src/revision18/check_finite.py) identifies 756 minimal failing assignments. The general rectangle and the band calculation have different domains.

## The additional F and L comparison

F was added retrospectively. The 65,536 calibration approaches determine its single mixing probability of 71/173. The [main replay](../revision24/results/fixed-history.json) and [additional check](../revision24/results/fixed-fresh.json) use 64 and 32 batches of 8,192 approaches, with distinct seeds. Table II reports only the main replay.

| Population | Rule | Sends per 1,000 | Expected delays over 20 ms per 1,000 |
| --- | --- | ---: | ---: |
| Main | F | 922.735 | 1.34567 |
| Main | L | 922.853 | 1.34583 |
| Additional | F | 917.315 | 1.35737 |
| Additional | L | 917.406 | 1.35805 |

F has slightly lower means in both populations. The comparison is exploratory. L has the smaller worst-case expected count ratio, 12/7 versus 2280/1211. Both ratios assume a fixed input before private randomization. First-event timing alone cannot establish collision avoidance.

Code and documentation use [MIT](../LICENSE). The archived data use [CC BY 4.0](../DATA-LICENSE.md).
