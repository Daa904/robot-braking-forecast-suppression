# Causal Forecast Suppression for Robot Braking over Erasure Channels

**Zhijie Da · Mingxuan Li · Xutong Zeng**  
College of Elite Engineers, Hunan University

**Manuscript v2.6 · Replication package v1.3.1**

A forecast that hardly changes the current braking plan can still protect a later omission. This repository tests when a sender without acknowledgments can skip that forecast. We compare the first braking or clearance event with full transmission on the same erasure sequence.

[Download v1.3.1](https://github.com/Daa904/robot-braking-forecast-suppression/archive/refs/tags/v1.3.1.zip) · [Interval C and clearance](revision26/README.md) · [Proof and comparison guide](revision25/README.md) · [Simulation guide](revision24/README.md) · [Citation](CITATION.cff) · [Data license](DATA-LICENSE.md)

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
| Section V-E, group cap | [Joint limit](replication/core/src/revision18/joint_limit.py) · [Matched totals](replication/fresh/absolute.csv) · [Paired intervals](replication/fresh/intervals.csv) · [Bit flips](revision23/results/bit/bit-sweep.csv) |

The [original archive guide](replication/00-START.md) also covers further results on [word disagreement](replication/curve/breakpoints.csv) and [extremal couplings](replication/range/data/summary.csv). For the one-bit comparison in the article select `robots=1024` and `law=ind` in the paired intervals.

## Scope and provenance

The guarantee applies to first-event timing. It supplies neither a collision-safety certificate nor a hardware deadline. Large groups are numerical simulations. The [Webots instructions](revision23/README.md#replay-the-two-webots-experiments) cover earlier fixed-onset runs. Version 1.3.1 clarifies the proof and adds exact checks. The simulation data are unchanged.

[revision26](revision26/) extends [v1.3.0 for manuscript v2.5](https://github.com/Daa904/robot-braking-forecast-suppression/releases/tag/v1.3.0). All files under [revision25](revision25/), [revision24](revision24/), [revision23](revision23/) and [replication](replication/) are unchanged. The latter holds the 1,581 files from [v1.0.0](https://github.com/Daa904/robot-braking-forecast-suppression/releases/tag/v1.0.0). Older labels refer to their original studies. Some experiment plans are in Chinese.

## Reuse

Cite the [versioned release](https://github.com/Daa904/robot-braking-forecast-suppression/releases/tag/v1.3.1). Code and documentation use [MIT](LICENSE). Simulation data and stored measurements use [CC BY 4.0](DATA-LICENSE.md).
