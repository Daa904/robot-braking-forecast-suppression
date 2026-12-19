# Causal Forecast Suppression for Robot Braking over Erasure Channels

**Zhijie Da · Mingxuan Li · Xutong Zeng**  
College of Elite Engineers, Hunan University

**Manuscript v2.3 · Replication package v1.1.0**

A robot can skip a braking forecast that barely changes its current plan, yet need several later messages because that forecast can no longer serve as a backup. Which forecasts can it omit before it knows what will arrive? The code here compares the first brake or clearance event with full transmission on the same erasure sequence.

[Download v1.1.0](https://github.com/Daa904/robot-braking-forecast-suppression/archive/refs/tags/v1.1.0.zip) · [Reproduction guide](revision23/README.md) · [Citation](CITATION.cff) · [Data license](DATA-LICENSE.md)

## Start with the paired comparison

Extract the ZIP into a short path or clone the tagged version. Run these commands from the repository root with **Python 3.13.7**, UTF-8 and assertions enabled. Both checks below need only the standard library.

~~~sh
python -B -X utf8 revision23/verify.py --summary-only
python -B -X utf8 replication/verify-all.py --range-only
~~~

The first check verifies the new files and recomputes the paired intervals from [64 batches](revision23/results/tables/differences.csv). Under the six-slot assumptions, randomization lowers the optimal worst-case expected count ratio from 2 to 12/7. On 524,288 approaches, L sent **1.879 more forecasts per 1,000** than H and avoided **5.46 expected violations per million**. Individual branches can cost more than the expected ratio.

The second checks the original file digests and recomputes 315 one-sided limits. See the [band results](replication/range/data/summary.csv) for the separate group study. The benefit of Quota-C over shuffled marks can reverse when the marginal erasure law varies with the input.

## Replay the simulations

For the sample replay, install NumPy in a clean Python environment. The checks run offline once NumPy is available.

~~~sh
python -m pip install -r requirements.txt
python -B -X utf8 revision23/verify.py
python -B -X utf8 replication/verify-all.py --jobs 3
~~~

The default checks use archived records and regenerate selected batches. For a complete numerical replay of the included studies, run both commands below. Reduce the worker count on small machines. Preserve filenames and line endings. Floating-point replay was tested on x86-64.

~~~sh
python -B -X utf8 revision23/verify.py --all --jobs 3
python -B -X utf8 replication/verify-all.py --all --jobs 3
~~~

## Find a calculation

| Manuscript result | Source and records |
| --- | --- |
| Section III and horizon sensitivity | [Spacing calculation](revision23/horizon.py) · [4, 6, 7 and 8 slots](revision23/results/tables/horizon.csv) |
| Section IV, six-slot count ratio and Table I | [Randomized certificate](replication/core/src/revision17/random_certificate.py) · [Branch checks](replication/core/src/revision18/manual.py) |
| Section IV, Figs. 1 and 2 | [Two paths](revision23/witnesses.py) · [Channel bands](replication/core/src/revision18/proof.py) |
| Section V-B, common-state feasibility | [Finite test](replication/core/src/revision18/finite.py) · [Independent check](replication/core/src/revision18/check_finite.py) |
| Section V-C, Tables II and III | [Baseline comparison](revision23/results/tables/baseline.csv) · [Timing summary](revision23/results/runtime.json) · [Box audit](revision23/results/tables/boxstress.csv) |
| Section V-D, fixed-policy tails and actuator response | [Delay table](revision23/results/tables/tails.csv) · [5 ms grid](revision23/actuator/tables/delays.csv) · [1 ms sweep](revision23/phase/tables/delays.csv) |
| Section V-E, group cap and dependence | [Joint limit](replication/core/src/revision18/joint_limit.py) · [Disagreement thresholds](replication/curve/breakpoints.csv) |
| Section V-E, timing bit | [Matched totals](replication/fresh/absolute.csv) · [Paired intervals](replication/fresh/intervals.csv) · [Bit flips](revision23/results/bit/bit-sweep.csv) |
| Section V-E, extremal couplings | [Paired masks](replication/paired/paired_dependence.py) · [Band audit](replication/range/audit_range.py) · [Data dictionary](replication/00-START.md) |

For the timing comparison, select `robots=1024` and `law=ind` in the paired intervals. Base and Tie-C each sent 997,749 forecasts over 2,048 groups at matched charges. Mean risk fell from 1.204% to 1.093%. Risk rose in 21 groups. The intervals use 1,024 paired batches. The separate 32-band calculation above uses new batches and a different comparator.

## Scope and provenance

The guarantee concerns the first irreversible event under the stated channel model. It does not establish collision avoidance or a hardware deadline. Large groups are numerical simulations. The [Webots instructions](revision23/README.md#replay-the-two-webots-experiments) cover 14 new fixed-onset runs with 210 simulated trajectories. The earlier network studies use recorded event tables. The offline checks above require no simulator.

The [revision 2.3 extension](revision23/) reuses the original histories for matched comparisons. The 1,581 files under [replication](replication/) are unchanged from [v1.0.0](https://github.com/Daa904/robot-braking-forecast-suppression/releases/tag/v1.0.0). Earlier version labels and study identifiers inside that archive describe its historical scope. Some experiment plans are in Chinese. No separate manuscript supplement is needed to run these checks.

## Reuse

Cite the [versioned release](https://github.com/Daa904/robot-braking-forecast-suppression/releases/tag/v1.1.0). Code and documentation are under [MIT](LICENSE). The archived data are under [CC BY 4.0](DATA-LICENSE.md).
