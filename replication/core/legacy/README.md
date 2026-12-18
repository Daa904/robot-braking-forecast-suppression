# Causal Forecast Suppression for Robot Braking over Erasure Channels

This local replication package accompanies the six-page English paper v1.7, the English technical supplement v1.7.1 and the Chinese exposition v1.7.1. It contains executable checks and aggregate simulation data. No license, publication or peer-review status is implied.

## Running the checks

Extract all files into one directory, change to that directory and run the commands with assertions enabled. Tested with Python 3.13.7. The first command uses the standard library alone. The other commands require NumPy, tested with 2.5.4. No network, hardware, word processor or simulator is used.

```text
python -B -S verify.py
python -B rerun.py --quick
python -B rerun.py --all
```

The short numerical check evaluates the first and last batches in each validation. A full run is sequential and can take several minutes. To limit a full run to one study append `--study 30`, `--study 32` or `--study 33`. Outputs go to the console. No file outside this folder is required. Run `python -B -S demo.py` for the opening example, the six-slot counterexample and all 30,011 possible guard assignments. Deleting or modifying a listed file will break the hash check. The manifest guards against accidental changes and is not a signed attestation.

## What to compare

| ID | Evidence | Independent inputs | First seed |
|---|---|---:|---:|
| 30 | Fixed rules and pathwise minimum, Tables I and II | 524288 | 11300000081 |
| 32 | Calibration sample, fixed cutoffs included | 131072 | 11500000093 |
| 32 | Frozen comparison and test-mean interpolation, Table S1 | 524288 | 11600000101 |
| 33 | Frozen policies and continuous mean-risk comparison, Table S2 | 1048576 | 11800000117 |

Each batch contains 8192 approaches, with seed increments of 200003. Eight approaches share a reserved calendar, jitter trace and a clearance server. Each has a stationary six-bit word. Bit zero represents the first opportunity. A one means an erasure. The reference sees the same potential deliveries and sends every target above the initial target. Each approach is integrated over its 64 words. Paired intervals use independent batches. Interpolation uses 50000 common resamples seeded at 11700000103 with a three-comparison adjustment.

The nominal channel has marginal erasure probability 0.05 and persistence 0.70. The design domain spans 0.02 to 0.05 and 0.70 to 0.95, respectively. The event is a delay in the first action strictly above 20 ms. Geometry is checked with integers and rational intervals. The simulation outcome comparison uses a 1 ns numerical margin. One event count is not one new physical trial.

G uses rank two. C rechecks the joint bound using older guards. J uses the critical slot. F also uses later timely guards and E checks a common hidden state. Fixed-score augmentations select at most one extra packet. A candidate must be a previously omitted rise at the current slot and the original rule must have sent earlier. The optional score uses the eight corners and the center, 45 ms additional delay and late clearance. A fee is tested by comparing the integer score with a strict greater-than sign. The score denominator is nine times 260642000000. In the validation files Oref, Flean and Elean denote mixtures selected at development targets 1.000, 0.985 and 0.985 violations per 1000, respectively. Oref mixes two J policies. F8 and E8 instead use a last-slot cutoff of 0.008. Mixture weights are exact fractions in `data/policies.json`.

## Files and scope

- `demo.py`, `certificate.py` and `word_algebra.py` use exact arithmetic. The unrestricted guard enumeration has 18306 distinct events. The additional nested-event certificate checks 3246 unions. The two counts are for different sets. The word polynomial identities use a 7 by 6 grid.
- `verify.py` reconstructs the fixed and calibrated intervals, the interpolation estimates, the 120 word-integrated mean pairs, the Bernstein signs and the 86 adjusted t intervals from aggregate data. It inverts the Student distribution by an integer-power cosine integral. It also checks selected counts from the concurrent and sequential robot tables. `data/33-words.csv` gives one integer violation count for each word and deterministic strategy branch per batch. Rows have 64 dependent counts. `data/30-independent.json` records sent counts, totals in integer probability units for the twelve laws in `rerun.py`, the largest delay in seconds and per-batch minimum counts.
- `scene.py` reimplements the stochastic generator. `trigger.py` uses scalar causal rules and a direct enumeration of corrected words for the optional score. `geometry.py`, `strips.py` and the rational bisection in `trigger.py` reuse kernels from the study. The replay is an independent implementation of several components and shares the core geometry. The minimum search is offline and cannot change the transmitted masks.
- `rerun.py` regenerates 256 validation batches from scratch in full mode. It checks the path minima, peak risks, frozen validation rules and counts for every word on the last 128 batches. The published cutoffs are inputs. Fitting the development menu, selecting alternative paths by algebraic root isolation, reproducing the long chains and running Webots require separate local research records. The included tables summarize those cases. None of these processes estimates real radio energy or establishes real-world safety.

The 128-robot sequential row uses 3167/65536 or 4.832% for a shift anywhere over 100 ms. The six-page paper gives the 256-, 512- and 1024-robot values. The 1024-robot simultaneous case has 512 disjoint pairs. The sequential case is one ordered chain. The six-slot horizon does not increase with the number of robots.
