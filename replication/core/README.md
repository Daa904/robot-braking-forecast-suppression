# Robot braking under erasures, offline replication, v1.8

Unzip with UTF-8 names. Use Python 3.13 with NumPy 2.5.4 and assertions enabled. No network, simulator, external solver, installation script or file from the development workspace is required.

* `python -B -X utf8 verify.py` checks the archive, finite proofs and one batch per new numerical study, plus the legacy smoke test.
* `python -B -X utf8 verify.py --proofs` adds the exact rational and phase certificates.
* `python -B -X utf8 verify.py --all --jobs 2` runs both levels plus every listed numerical batch. Lower the worker count on a small machine.
* `python -B -X utf8 replicate.py --all --studies 53 54` reruns a subset, without first checking archive integrity.

The comparison is deliberately asymmetric. All decisions must be determined by permitted inputs before any physical response is scored. The oracle uses extra future information only to minimize counts in hindsight. Erasure words are integrated, not sampled. A control-horizon guarantee concerns an irreversible first command. It does not certify collision avoidance.

## What to inspect

The legacy folder reproduces the v1.7 code and data without modifications. Its A30, A32 and A33 results cover the baselines and retuned alternatives. See legacy/README.md for scope. The study numbers below match the supplements and research archive.

* A34, A36 and A37 give the six-slot ratio, continuous persistence bands and a separate short upper-bound check. A39 implements the exact common-state prefix test. A42 gives group omission ceilings. A43, A45 and A53 include independent checks of charge accounting, reservation and final-slot ordering.
* A35 and A39 each use 64 batches of 8,192 approaches. The second pass compares each schedule digest, every prefix count certificate and all six-bit word totals or risk numerators. Historical A39 rows reuse A35. Do not pool them as new observations.
* A41 uses 64 independent new batches, each with 32 groups. Each base group supplies nested sets of 128, 256 and 512 pairs. Both the constrained-admission and unlimited reference are checked. Private draws, balanced labels, common words and independent words have different probability laws.
* A53 checks the Last prefix with seven terminal variants, per group, on 2,048 groups of 512 pairs. A54 checks the same seven variants in all eleven settings, including hidden measurements and changes in forecasting, traffic and nominal timing. A54 conditions share inputs. In either study the rule, baseline and controls have identical transmission counts for each group, but may debit different amounts of the cap. The Base and Tie rules have exactly the same debit.
* A55, A56 and A57 certify the agreement thresholds and the full integer frontier on [0.0195, 0.0205]. The right endpoints in ranges.csv belong to the higher omission count. The agreement model specifies disagreement anywhere in the entire group, with no conditional independence assumption.
* estimates.py checks all 224 paired or batch-level intervals for A35, A41, A53 and A54 (including 24 additional comparisons for the Reserve and Window prefixes from stored A53 data). With --all the percentile checks also resample the batches. A time step larger than 20 ms and the first delay strictly exceeding 20 ms are different events. For Webots 33 and 34 the shipped event tables give 5,120 link-word records and 54 risk entries. The checks recompute their weights without running Webots.
* The small CSVs contain supporting aggregates, including development and negative results. Additional protocols and raw Webots trajectories, full chain propagation, earlier protocols, auxiliary studies A38, A40, A43–52 and the complete controller trajectories are not all regenerated here. The package is a computational companion, not the entire research project.

Every included file other than the checksum list itself is hashed. The inner hashes protect against accidental changes, not malicious modification. Use the manifest outside the zip for provenance. For floating-point reproduction use the stated versions on an x86-64 machine. Differences in elementary functions, random-number streams or tie handling can change a digest.

The raw simulation resets its stream before state measurement, and the comparison code reconstructs each calendar from its seed. The selector and finite certificates are copied verbatim. The traffic extension, admission order, action replay and terminal quota selection are separate checks. This is a second program by the same research process, not an external replication.
