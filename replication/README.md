# v1.9. Group capacity, matched charges and information limits

Extract the entire archive first. From its top folder, use these commands.

    python -B -X utf8 verify.py
    python -B -X utf8 verify.py --fresh-only --all --jobs 3
    python -B -X utf8 verify.py --all --jobs 3

The first checks the files, exact group capacity, all paired limits and representative seeds.
The second adds every A59 seed without the earlier full simulations.
The third checks all covered studies end to end. Use Python 3.13.7 and NumPy 2.5.4.
To calculate the A59 intervals without NumPy, run only python -B -X utf8 fresh/bounded_means.py.
For the standard-library-only group proof, run curve/capacity.py and curve/audit_capacity.py.

The fresh directory includes the A59 plan and pilot note (Chinese), its hashes and batch data.
Its 1,024 batches are independent under the generator assumption. A batch contains two
nested groups at each of three sizes, evaluated under two joint word laws. Scores are
paired by group. Positive differences in fresh/intervals.csv favor the second policy.
Fractions in means.csv are percentage-point differences, exactly as computed from the stored
binary64 probabilities. The file bounded_means.py uses integer powers for outward rounding.
independent.py replays 7 variants, checks decisions and charges, integrates word outcomes
and inverts the limits using 72-digit arithmetic. The derivation is in Supplement S29.
The archive contains no full Webots worlds or trajectories. Use the event records for
the selected Webots timing comparisons. This is a computational check by the same project.

See core/README.md for experiments, seeds, coverage, dependencies and limitations.
The core directory preserves the earlier archive contents without alteration.
Curve files cover Section S28. For each capacity in curve/breakpoints.csv the rows
are ordered by increasing allowed disagreement. The previous right boundary is
excluded. The first row includes zero. Each row includes its own right boundary.
upper_lo and upper_hi enclose that exact boundary as fractions of probability.
upper_pct is for display only. 'late' rows are rational boundaries or the domain end.
The lower-case k and h are quotient and remainder in the first descent.
In the late rows k denotes the number of third-round omissions.

These are derived bounds under a full-word assumption. They are not radio measurements.
Webots results are recalculated from event records, without running the physics simulator.
No external peer validation or venue clearance is implied.

Section S30 uses the same two Webots scenarios as S27. For the one-bit
information bound, run the standard-library test in the archive root.

    python -B -X utf8 signal/bit_value.py --pairs core/data/webots34/pairs.csv

It checks 64 analytic placements using the same fixed slot calendar and
compares two placements with the 3,072 recorded pair rows. The other
62 are analytical constructions. All cases have one remaining choice.
The 41-point error grid illustrates the continuous proof in signal/proof.md.
The files in signal/ document that comparison only. They do not estimate
the prevalence of wrong marks in traffic. The full root command runs this
test automatically. Hashes for the entire archive are in SHA256.json.
