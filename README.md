# Prefix Optimality and Tight Competitive Ratios for Forecast Suppression over Erasure Channels

**Zhijie Da · Mingxuan Li · Xutong Zeng**  
College of Elite Engineers, Hunan University

**Manuscript v2.9 · Replication package v1.3.1**

A forecast that hardly changes the current braking plan can still protect a later omission. This repository tests when a sender without acknowledgments can skip that forecast. We compare the first braking or clearance event with full transmission on the same erasure sequence.

[Download v1.3.1](https://github.com/Daa904/robot-braking-forecast-suppression/archive/refs/tags/v1.3.1.zip) · [Interval C and clearance](revision26/README.md) · [Proof and comparison guide](revision25/README.md) · [Simulation guide](revision24/README.md) · [Citation](CITATION.cff) · [Data license](DATA-LICENSE.md)

## Manuscript v2.9

Use the same v1.3.1 inputs and commands for v2.9 and v2.8. The 3% corner test covers **six-slot violation events of the form (10)**. Every such event requires at least one omitted forecast to be delivered. For comparison, losing the first three forecasts has probability pα², which rises from 2.45% to 4.5125% as persistence increases from 70% to 95% at 5% marginal loss. This event includes the all-erased sequence and falls outside (10).

The [matched comparison](#matched-comparison) separates delays from inputs above the risk cap. The [count check](#greedy-counts-by-prefix-minimum) counts all full inputs attaining an expected ratio of 12/7.

### Manuscript v2.8

The [v1.3.1 archive](https://github.com/Daa904/robot-braking-forecast-suppression/releases/tag/v1.3.1) carries the title of manuscript v2.6, *Causal Forecast Suppression for Robot Braking over Erasure Channels*. The revised v2.6 and v2.7 manuscripts differ only in title. Version 2.8 uses the same simulations, channel laws and three tables. It clarifies the comparator and group assumptions and breaks down the original transmission counts by prefix minimum.

| What to check | What the check does |
| --- | --- |
| Table I, Fig. 2 and the six-slot risk test | `python -B -X utf8 revision26/verify.py --all` recomputes the enumeration, interval certificate and threshold checks. |
| Table II and Fig. 3 | `python -B -X utf8 revision23/verify.py --all --jobs 2` regenerates the 64 main batches and reanalyzes stored Webots traces. `python -B -X utf8 revision24/verify.py --all --jobs 2` also checks F, including calibration and the separate 32 batches. |
| Table III and actuator timing | The checks use archived desktop timing results and actuator records. New hardware timings and new physics runs require separate [measurement and replay steps](revision23/README.md). |
| Fig. 4 and Proposition 3 | In [41-summary.csv](replication/core/data/41-summary.csv), select `fresh`, 1,024 robots. Use `same` for the incremental comparison and `unlim` for the counterfactual. From `replication/core/src`, run `python -B -X utf8 -m revision18.joint_limit` for the omission limits. Use the range results for the whole channel rectangle. |

The [post hoc breakdown](#greedy-counts-by-prefix-minimum) below uses only files in the tagged archive. No new input is drawn for this comparison.

## Check Table I and Fig. 2

Extract the release to a short path. Run from the repository root with **Python 3.13.7**, UTF-8 and assertions enabled. These commands use the standard library.

~~~sh
python -B -X utf8 revision26/verify.py
python -B -X utf8 revision23/verify.py --summary-only
~~~

The first command recomputes Table I, verifies the F and L means, checks the stored Fig. 2 records and tests the 3,246 event polynomials with a single guard. It then checks the risk equations at both ends of interval C, the inclusion of 9,366 events in the larger family of 18,306 and the strict clearance threshold in (10). The last line reads `PASS manuscript v2.6 / replication package v1.3.1`. The second command checks the underlying paired data and intervals.

With [NumPy 2.5.4](requirements.txt), the following commands also rebuild the [Fig. 2 certificate](replication/core/实验结果/随机分区36/certificate.json). The last command includes all earlier checks in the same script and checks the 213,192 Bernstein coefficients from Section V-B.

~~~sh
python -B -X utf8 revision26/verify.py --figure
python -B -X utf8 revision26/verify.py --all
~~~

The [step-by-step interval C example](revision25/README.md#fig-2-and-the-interval-c-calculation) explains how 25,493 record–comparator pairs reduce to 57 cases that need state tests. The 12,395 pairs in Table I arise from a different calculation at the fixed design point.

## Matched comparison

The main replay compares the same 524,288 simulated approaches at 5% loss and 70% persistence.

| Rule | Sends per 1,000 | Expected delays over 20 ms per 1,000 | Inputs above the 3% cap | Worst-case expected count ratio |
| --- | ---: | ---: | ---: | ---: |
| All rises | 1245.714 | 0 | 0 | — |
| D70, calibrated threshold | 923.361 | 48.58332 | 26,509 | — |
| H, greedy | 920.975 | 1.35130 | 0 | 2 |
| R, fixed mixture | 925.265 | 1.33759 | 0 | 12/7 |
| F, calibrated fixed mixture | 922.735 | 1.34567 | 0 | 2280/1211 |
| L, prefix-dependent mixture | 922.853 | 1.34583 | 0 | 12/7 |

The last column uses the six-slot assumptions and a fixed input chosen before the private draw. Each random branch meets the cap. The count guarantee is in expectation, and an individual branch can cost more. Dashes indicate no competitive claim.

H incurred the lowest average cost here. L paid **0.204%** more than H while lowering the worst-case expected ratio by **14.29%**. F and L had equal expected counts on the separate calibration set. On the main replay F used slightly fewer sends and had slightly lower mean risk. L has the stronger worst-case ratio. The [additional 32 batches](revision24/results/fixed-fresh.json) cover 262,144 approaches with separate seeds. They show the same direction for both means and are excluded from Table II. These exploratory differences do not establish statistical superiority.

## Greedy counts by prefix minimum

Here M is the minimum for the full six-slot prefix. H missed M on 420 of 181,991 inputs with positive M. On the 420 misses L saved 156/7 expected transmissions in total. Elsewhere it added 7,051/7. The net difference is 985 extra transmissions. These groups are retrospective. The sender cannot use membership to choose its action.

L attained the expected ratio 12/7 on **29** full inputs with positive M. The three on which H used twice M had M = 2. For each, the seven equally likely labels cost 2, 2, 4, 4, 4, 4 and 4 transmissions. Dividing the mean of 24/7 by 2 gives 12/7. On the other 26, M = 1 and H sent once.

<details>
<summary>Recompute the breakdown from the v1.3.1 files</summary>

With NumPy installed, run the following Python code from the archive root. It only regenerates the original schedules and prints counts. The signed differences are in units of one seventh of a transmission.

~~~python
import sys
from pathlib import Path
from collections import Counter
from fractions import Fraction

import numpy as np

sys.path.insert(0, str(Path("revision23").resolve()))
from common import sim, old, rep, seed

misses = Counter()
totals = Counter()
tight = Counter()
double_ids = []
for i in range(64):
    visible, _ = sim.generate(seed(i))
    table, _ = rep.schedules(visible, old.entries(visible), True)
    _, _, H, H2, H3, labels, *mins = table.T
    m = mins[-1].astype(np.int64)
    h, x, y = (old.POP[b].astype(np.int64) for b in (H, H2, H3))
    # Seven equiprobable labels. Use signed integers before subtraction.
    cost7 = 2*x + labels*y + (5-labels)*h
    assert np.all((m <= h) & (h <= 2*m))
    assert np.all((7*m <= cost7) & (cost7 <= 12*m))
    doubles = (m > 0) & (h == 2*m)
    at_bound = (m > 0) & (cost7 == 12*m)
    tight.update((int(m[j]), int(h[j])) for j in np.flatnonzero(at_bound))
    for j in np.flatnonzero(doubles):
        assert m[j] == 2 and h[j] == 4 and cost7[j] == 24
        assert (int(x[j]), int(y[j]), int(labels[j])) == (2, 4, 0)
        double_ids.append((i, int(j)))
    extra = cost7 - 7*h
    missed = h > m
    misses.update(map(int, m[missed]))
    totals.update(inputs=m.size, positive=int((m > 0).sum()),
                  double=int(doubles.sum()),
                  on_misses=int(extra[missed].sum()),
                  elsewhere=int(extra[~missed].sum()))

assert tight == {(1, 1): 26, (2, 4): 3}
assert double_ids == [(11, 5005), (18, 8181), (60, 4627)]
print("Tight cases by (M, H):", tight)
print("H = 2M, M > 0 (zero-based batch, index):", double_ids)
assert misses == {2: 203, 3: 217}
assert totals == dict(inputs=524288, positive=181991, double=3,
                      on_misses=-156, elsewhere=7051)
print(misses, totals)
print("Net additional sends by L:",
      Fraction(totals["on_misses"] + totals["elsewhere"], 7))
~~~

</details>

## Replay the simulations

Use [NumPy 2.5.4](requirements.txt) in an isolated Python environment. These numerical checks run offline and do not start a simulator. Reduce the worker count on smaller machines.

~~~sh
python -m pip install -r requirements.txt
python -B -X utf8 revision24/verify.py --all --jobs 2
python -B -X utf8 revision23/verify.py --all --jobs 2
python -B -X utf8 replication/verify-all.py --all --jobs 2
~~~

## Find a calculation

| Manuscript result | Code and records |
| --- | --- |
| Section III and horizon sensitivity | [Spacing calculation](revision23/horizon.py) · [4, 6, 7 and 8 slots](revision23/results/tables/horizon.csv) |
| Section IV, Table I | [Complete decision strings](revision24/verify_table.py) · [Histogram](revision24/results/six-cert.json) · [Earlier branch analysis](replication/core/src/revision18/manual.py) |
| Section IV, Figs. 1 and 2 | [Two paths](revision23/witnesses.py) · [Channel bands](replication/core/src/revision18/proof.py) |
| Section V-A, support | [Exact bounded-error example](revision24/bounded.py) · [Target range](revision24/results/numbers.json) |
| Section V-B, common state | [Finite test](replication/core/src/revision18/finite.py) · [Independent check](replication/core/src/revision18/check_finite.py) |
| Section V-C, Table II | [Original baselines](revision23/results/tables/baseline.csv) · [Calibration](revision24/results/fixed-dev.json) · [F and its controls](revision24/results/fixed-history.json) |
| Section V-C, Table III | [Measured timing](revision23/results/runtime.json) · [Box audit](revision23/results/tables/boxstress.csv) |
| Section V-D, tails and actuation | [Conditional delays](revision24/results/numbers.json) · [5 ms grid](revision23/actuator/tables/delays.csv) · [1 ms sweep](revision23/phase/tables/delays.csv) |
| Section V-E, group cap | [Joint limit](replication/core/src/revision18/joint_limit.py) · [Admission comparisons](replication/core/data/41-summary.csv) · [Joint witness assumptions](replication/core/实验结果/车组上限42/方案.md) |

The [original archive guide](replication/00-START.md) also covers [word disagreement](replication/curve/breakpoints.csv) and [extremal couplings](replication/range/data/summary.csv). The one-bit experiment is retained as an archived extension. See [matched totals](replication/fresh/absolute.csv), [paired intervals](replication/fresh/intervals.csv) with `robots=1024` and `law=ind`, and [bit flips](revision23/results/bit/bit-sweep.csv).

## Scope and provenance

The guarantee applies to first-event timing. It supplies neither a collision-safety certificate nor a hardware deadline. Large groups are numerical simulations. The [Webots instructions](revision23/README.md#replay-the-two-webots-experiments) cover earlier fixed-onset runs. Version 1.3.1 clarifies the proof and adds exact checks. The simulation data are unchanged.

[revision26](revision26/) extends [v1.3.0 for manuscript v2.5](https://github.com/Daa904/robot-braking-forecast-suppression/releases/tag/v1.3.0). All files under [revision25](revision25/), [revision24](revision24/), [revision23](revision23/) and [replication](replication/) are unchanged. The latter holds the 1,581 files from [v1.0.0](https://github.com/Daa904/robot-braking-forecast-suppression/releases/tag/v1.0.0). Older labels refer to their original studies. Some experiment plans are in Chinese.

## Reuse

Cite the [versioned release](https://github.com/Daa904/robot-braking-forecast-suppression/releases/tag/v1.3.1). Code and documentation use [MIT](LICENSE). Simulation data and stored measurements use [CC BY 4.0](DATA-LICENSE.md).
