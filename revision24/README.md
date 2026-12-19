# Reproducing manuscript v2.4

This directory adds the six-slot count certificate, the bounded-error example and a fixed randomized control to the [original simulator](../replication/core/) and [v2.3 measurements](../revision23/). The earlier directories are byte-for-byte unchanged. All paths below start at the repository root.

## Run offline

Use Python 3.13.7 with assertions enabled. The first command needs only the standard library. It checks the file manifest, recomputes Table I, tests the bounded-error example, and checks the stored batches against Table II and the earlier records.

~~~sh
python -B -X utf8 revision24/verify.py
~~~

For a full numerical replay of this extension, use NumPy 2.5.4 as specified in [requirements.txt](../requirements.txt). The second command below independently repeats the historical intervals and bootstrap. Neither command launches Webots, uses a network connection or writes experiment results.

~~~sh
python -B -X utf8 revision24/verify.py --all --jobs 2
python -B -X utf8 replication/core/estimates.py --all
~~~

The replay regenerates 104 batches. On a machine with limited memory, use `--jobs 1`. Keep the directory structure and archived line endings. Floating-point replay was tested on x86-64.

## Table I and the support assumption

[verify_table.py](verify_table.py) needs no other files when run directly. It enumerates cutoff ranks recursively, tests whole decision strings, then compares their maximum counts with [the histogram](results/six-cert.json) when called through `verify.py`. This provides a second implementation of a forward set recursion. No policy observes the future rank order. The enumeration deliberately keeps both actions where the implications do not decide the action. Its triples are upper bounds and need not describe physically realizable approaches.

| H3 labels in L | Record–comparator pairs | Maximum H count | Maximum seven times R | Maximum seven times L |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 10,002 | 4 | 24 | 24 |
| 2 | 1,864 | 4 | 24 | 24 |
| 3 | 529 | 4 | 24 | 24 |

The 12,395 pairs cover two comparator sends and at least four active slots. [The two-path construction](../revision23/witnesses.py) gives the matching lower bound. [bounded.py](bounded.py) uses exact fractions to show how a hard 1 ms error limit can force future backups. It uses independent 5% loss and a 0.0025 cap. The 32,768 corner cases check the example. The continuous argument uses the motion and timing inequalities in the script. A hard error limit is an assumption of this example, not a measured property of a robot.

## A budget-matched randomized control

The comparison is retrospective. Earlier H, H2, H3, R and L replay summaries were known. We fixed the rule for choosing the mixing probability before calculating the development branch totals and generating the additional batches. No validation outcomes enter that probability. The three sets all use the same traffic generator, slot spacing, state boxes and channel conventions. All seeds are the base plus 200003 times the zero-based batch index. Each batch contains 8,192 approaches.

| Set | Base seed | Batches | Purpose |
| --- | ---: | ---: | --- |
| [Calibration](results/fixed-dev.json) | 22700000819 | 8 | Same separate inputs as the D70 fit |
| [Main replay](results/fixed-history.json) | 12100000139 | 64 | Original inputs used in Table II |
| [Additional check](results/fixed-fresh.json) | 29100000637 | 32 | Separate seeds, excluded from Table II |

F draws R with probability `q` and H otherwise, before seeing the input. With expected calibration totals `C`, set `q = (C_L - C_H)/(C_R - C_H)` clipped to [0, 1], using zero for a zero denominator. H, H2 and H3 cost 60,285, 60,669 and 60,721 sends. R and L cost 424071/7 and 422847/7. Thus `q = 71/173`, equivalent to weights 142, 213 and 856 over 1,211 for H2, H3 and H. The two-path bound forces at least these H2 and H3 shares to attain a ratio of 2280/1211. Since both extra branches cost more than H on calibration data, no mixture with fixed probabilities among those three branches attains a smaller ratio at that calibration budget.

The match is exact only in calibration. On the main replay F used 922.735 sends and incurred 1.34567 expected violations per 1,000 approaches. L used 922.853 and incurred 1.34583. The advantage of L is the smaller worst-case expected ratio, 12/7 versus 2280/1211. The 32 additional batches also gave slightly lower averages for F. We claim no statistical superiority from these exploratory differences. The ratios hold for fixed inputs and private draws. Risk feasibility applies to each branch.

## Records and units

- [Historical batches](results/fixed-history-rows.json) and [additional batches](results/fixed-fresh-rows.json) store sufficient statistics for A, H, H2, H3, R, F and L. `masks` is the SHA-256 of the row-major unsigned-byte schedule table for that seed. In calibration, `L7` and `R7` are seven times expected sends.
- In the evaluation files divide `sent` and `zero_sends` by `cost_unit` (1,211). Divide `mass` by `risk_unit` (1,211 × 260642000000) to obtain the expected number of strict delays over 20 ms. Divide `peak` and `branch_peak` by that same unit for the maximum seed-averaged risk and worst reachable branch risk. `over` and `branch_over` count inputs above 3%. Rates are per 1,000 approaches or percentages as labeled.
- Divide `max_ratio_60` by 60 times the cost unit. This common denominator covers all positive minima from one to six. `matches` counts approaches with positive minimum and expected count equal to that minimum. Zero-minimum behavior is checked separately.
- In each summary, `delta` uses L minus comparator for sends, and comparator minus L for expected violations avoided. The two rates use different scales. [numbers.json](results/numbers.json) reports the unrounded comparisons, paired batch resampling, largest target and tail fractions conditional on delay above 20 ms.
- [replay.py](replay.py) uses the archived generator and causal selector. It reconstructs the first event for each subset of successful transmissions, integrates all 64 stationary Markov words at loss 0.05 and persistence 0.70, and checks every batch including the per-input comparison counts.

The [earlier timing and actuator records](../revision23/README.md) retain their original scope. F has no new processor benchmark or Webots experiment. This extension supplies no collision-safety or hard real-time certificate. Code and documentation use [MIT](../LICENSE), and data use [CC BY 4.0](../DATA-LICENSE.md).
