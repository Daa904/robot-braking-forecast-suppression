# Causal Forecast Suppression for Robot Braking over Erasure Channels

**Zhijie Da · Mingxuan Li · Xutong Zeng**  
Hunan University

A robot approaching a shared crossing must decide which forecasts to transmit before it knows which packets will arrive. Omitting a forecast saves a transmission now but can remove a fallback for a later braking decision. This repository contains the finite checks, simulation code and recorded outcomes used to study that trade-off.

[Download v1.0.0](https://github.com/Daa904/robot-braking-forecast-suppression/archive/refs/tags/v1.0.0.zip) · [Citation](CITATION.cff) · [Data license](DATA-LICENSE.md)

## Reproduce a result

Extract the ZIP into a short path or clone the tagged version. Run these commands from the repository root with **Python 3.13.7**, UTF-8 and assertions enabled. The first command needs only the standard library.

~~~sh
python -B -X utf8 replication/verify-all.py --range-only
~~~

This verifies 1,580 file digests, decompresses 256 blocks and recomputes 315 one-sided limits. Look for `PASS 315 limits` and a zero exit code. The [summary table](replication/range/data/summary.csv) reports risk differences in percentage points. For the 1,024-robot Quota-S versus Quota-C comparison, the minimum lower limit over 32 fixed-parameter bands is 0.00174682 percentage points, about **17.5 fewer violations per million groups**. When the marginal law may vary by input, the upper limit is **−0.01918 percentage points**. The sign can therefore reverse.

## Replay the simulations

For the sample replay, install NumPy in a clean Python environment. The checks run offline once NumPy is available.

~~~sh
python -m pip install -r requirements.txt
python -B -X utf8 replication/verify-all.py --jobs 3
~~~

The default run checks the archived results and regenerates selected batches. To rerun all batches covered by the package, use the longer command below. Reduce the worker count on small machines. Keep the original filenames and line endings, and avoid Python's `-O` flag. Floating-point replay was tested on x86-64.

~~~sh
python -B -X utf8 replication/verify-all.py --all --jobs 3
~~~

## Find a calculation

| Manuscript result | Source and records |
| --- | --- |
| Section IV, six-slot count ratio and Table I | [Randomized certificate](replication/core/src/revision17/random_certificate.py) · [Branch checks](replication/core/src/revision18/manual.py) |
| Section V-B, common-state feasibility | [Finite test](replication/core/src/revision18/finite.py) · [Independent check](replication/core/src/revision18/check_finite.py) |
| Section V-C, transmission cost | [Batch aggregates](replication/core/data/35-aggregate.csv) · [Baseline experiments](replication/core/legacy/README.md) |
| Section V-D, execution times | [Webots event records](replication/core/data/) · [Scope of replay](replication/core/README.md) |
| Section V-E, group cap and dependence | [Joint limit](replication/core/src/revision18/joint_limit.py) · [Disagreement thresholds](replication/curve/breakpoints.csv) |
| Section V-E, timing bit | [Matched totals](replication/fresh/absolute.csv) · [Paired intervals](replication/fresh/intervals.csv) · [Bit experiment](replication/signal/bit_value.py) |
| Section V-E, extremal couplings | [Paired masks](replication/paired/paired_dependence.py) · [Band audit](replication/range/audit_range.py) · [Data dictionary](replication/00-START.md) |

For the timing comparison, select `robots=1024` and `law=ind` in the paired intervals. Base and Tie-C each sent 997,749 forecasts over 2,048 groups at matched charges. Mean risk fell from 1.204% to 1.093%. Risk rose in 21 groups. The intervals use 1,024 paired batches. The separate 32-band calculation above uses new batches and a different comparator.

## Scope and provenance

The bound concerns the first irreversible action under the stated channel model. It does not establish collision avoidance. The large groups are numerical simulations. The Webots checks reweight recorded events without launching Webots. Full worlds and raw trajectories are outside this release.

This is the first public release for manuscript revision 2.1. The 1,581 files under [replication](replication/) preserve the original computational package byte for byte. Its [v2.0 index](replication/00-START.md), earlier version labels and study numbers refer to nested research archives. Historical S-numbers in those notes identify derivations. The commands above run without any external supplement. Some original experiment plans are in Chinese.

## Reuse

Cite the [versioned release](https://github.com/Daa904/robot-braking-forecast-suppression/releases/tag/v1.0.0). Code and documentation are under [MIT](LICENSE). The archived data are under [CC BY 4.0](DATA-LICENSE.md).
