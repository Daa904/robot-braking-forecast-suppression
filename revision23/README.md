# Reproduce manuscript v2.3

This directory extends the unmodified [original archive](../replication/) with a horizon calculation, matched comparisons, latency measurements, signal errors and Webots actuator replays. The scripts use sibling files under `replication/`. Keep the two directories together. Run commands from the **repository root**, with assertions enabled.

## Choose a check

| Command | Scope |
| --- | --- |
| `python -B -X utf8 revision23/verify.py --summary-only` | Integrity and published summary values, including the paired intervals. Standard library only. |
| `python -B -X utf8 revision23/verify.py` | Also enumerate short horizons, reconstruct the two paths, remeasure all recorded actuator traces and regenerate one 8,192-approach batch. |
| `python -B -X utf8 revision23/verify.py --all --jobs 3` | Also refit the change trigger, replay 64 traffic batches, regenerate the risk, delay, mismatch and box tables, and replay all 1,024 bit batches. |
| `python -B -X utf8 replication/verify-all.py --all --jobs 3` | Separately rerun the studies covered by the original archive, including the six-slot certificates and group tests. |

Look for `PASS verification complete` in the first three commands. Add `--output new-folder` to retain intermediate files in a new folder outside `revision23`. Without that argument the checker uses a temporary directory. No command above launches Webots or makes network requests. The numerical checks use Python 3.13.7 and NumPy 2.5.4 on x86-64. Exact comparisons include float serialization, so versions matter. Use `--jobs 1` on small machines.

## From a claim to the data

| Result | Reproduction path |
| --- | --- |
| Section III, (7a) and horizon limits | [horizon.py](horizon.py) builds word probabilities from transition matrices, independently checks gap formulas on 390 combinations and brackets the rectangle maxima by rationals. [Horizon table](results/tables/horizon.csv) |
| Section IV, Fig. 1 | [witnesses.py](witnesses.py) recalculates minimum counts and individual branch costs. The upward path has counts H=4, H2=5, H3=2 for a minimum of two. Only the **expected** count obeys the ratio 12/7. |
| Section IV, Fig. 2 | [Lower paths](../replication/core/src/revision18/lower.py) and [upper certificates](../replication/core/src/revision18/proof.py). Run the archived proof suite from `replication/core` with `python -B -X utf8 verify.py --proofs`. |
| Section V-C, Table II | [Baseline comparison](results/tables/baseline.csv), [64 paired differences](results/tables/differences.csv), [frozen rate fit](results/calibration.json), [channel changes](results/tables/mismatch.csv) and [post hoc box check](results/tables/boxstress.csv) |
| Section V-C, Table III | [Single-path sender](latency.py) and [measured summary](results/runtime.json). Times are observations on one machine. No private computer logs are needed. |
| Section V-D, Fig. 3 | [Tails](results/tables/tails.csv), [speed and distance strata](results/tables/strata.csv), [witnesses](results/tables/witnesses.json), [5 ms results](actuator/tables/delays.csv) and [1 ms results](phase/tables/delays.csv) |
| Section V-E, final-request bit | [Group records](results/bit/bit-groups.csv), [flip probabilities](results/bit/bit-sweep.csv), [count recursion](noise.py) and [original paired intervals](../replication/fresh/intervals.csv) |

To redraw Fig. 3 with optional Matplotlib and Arial, run `python -B -X utf8 revision23/figure3.py revision23/results/tables revision23/phase/tables new-figures`. Rendering depends on the local font and Matplotlib version. The figure is not needed for numeric verification.

### Units and comparison sets

- [PROTOCOL.md](PROTOCOL.md) defines the matched comparisons. They reuse A35 histories. A39's historical rows are the same inputs, so do not add their sample sizes. The separate solver check used fresh A39 draws. The 64 evaluation seeds start at 12100000139, the eight fitting seeds at 22700000819, both with stride 200003. The study is retrospective.
- Each traffic input has six potential deliveries. A set bit in an erasure word means loss. Bit 0 is the first slot. Simulated risks integrate all 64 words at fixed realized geometry, time and clearance. The box audit instead asks whether there exists a common hidden state violating the cap at a truncation. A sample with no exceedances cannot certify that test.
- In `baseline.csv`, Dfit is D70 in the paper. Both change rules send the first rise. Later transmissions require a strict change from the last transmitted midpoint plan or a strict timeout. The fit minimizes count discrepancy with L on development traffic. The control is an adaptation. It has no box guarantee.
- `over` and `worst_branch_over` count inputs exceeding 3% after seed averaging and after maximizing over positive-weight branches, respectively. `matches` and `max_ratio` exclude zero minima. `sent7` divides by seven for expected total sends. Divide `risk7` by seven and the word denominator 260642000000 for the expected violation count. A rule can send on a zero-minimum input or violate the risk constraint, so a sampled count ratio alone does not imply competitiveness.
- Tail rates use strict thresholds without redesign. Weighted quantiles use the left inverse. Switches mean the reference brakes but the policy reaches clearance first, with ties assigned to clearance. The slow and far stratum uses speed below 1.45 m/s and distance at least 8 m. Witness batch and row numbers are zero based. See [STRESS.md](STRESS.md) for the distinct prefix test and clipping example.
- Group comparisons reuse A59, with 1,024 seeds starting at 17300000533 and stride 200003. Each batch has two groups of 512 links. Divide `bill` by `200 * 380**5` for a probability charge. In [bit-sweep.csv](results/bit/bit-sweep.csv), `mean_10` averages over all independent 10% flips of active marks. `replay_10` uses a single paired set of uniforms. The shuffle is conditional on activity and charge. These are sensitivity checks on the recorded groups. See [SENSITIVITY.md](SENSITIVITY.md).

### Repeat the latency measurement

~~~sh
python -B -X utf8 revision23/latency.py my-timing/run.json 64
python -B -X utf8 revision23/latency.py memory
~~~

Use a fresh prefix. The first command produces a summary and three local timing arrays. The second uses a separate process to trace table allocation. Setup includes the box and calendar. Each timed call sees one new target. Branch labels are drawn before timing. Ordinary means active without joint elimination. Inactive slots are included in the all-slot P99. Compare mask hashes, not wall-clock values. A 1 ms enqueue reserve is a design assumption. Queueing, radio service and scheduling guarantees are outside the timer.

## Replay the two Webots experiments

Verification above uses the original simulated commands and rigid-body trajectories. For a new dynamics run on Windows, use an installed Webots R2027a with no other running instance. Supply its executable path, a new output folder and the same Python environment. The launcher creates independent copies of the worlds and writes a local controller interpreter path in the new folder only.

~~~powershell
python -B -X utf8 revision23/rerun_webots.py "path\to\webots.exe" replay-output
~~~

Use `--select actuator` or `--select phase` to run one study. Add `--pilot` for one zero-offset block per selected world. A complete run comprises 14 worlds with 15 vehicles each. Each five-triple world includes full transmission A, greedy H and coasting controls in isolated lanes. These are **fixed-onset actuator replays**. The earlier Webots 33 and 34 network experiments are represented by their recorded events, not by a new radio simulation.

[Actuator plan](actuator/PLAN.md) defines the 5 ms grid and time-preserving scaling. The [phase sweep](phase/PLAN.md) tests all 35 integer offsets with a 1 ms physics step. A phase directory denotes the first offset of its five consecutive offsets. Command and speed events are distinct. Empty drop fields indicate that a comparison is unavailable, including clearance without braking. Body speed thresholds are 0.5%, 1% and 2% below the pre-event mean. Rigid-body integration can differ across platforms.

After gzip decompression, `body.gz` stores little-endian float64 values in (tick, lane, component) order. Components are vx, vy, vz, x, y, z in SI units. Each `command-NN.gz` contains the forward speed request in m/s for one lane. A run contains 1,600 or 6,500 ticks, respectively. The first second is run-in. Input and trace hashes are checked before extracting events. Only simulation records are included. The [software license](../LICENSE) and [data license](../DATA-LICENSE.md) apply to their respective files.
