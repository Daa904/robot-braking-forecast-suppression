# v2.0. Read this first

Extract all files. Use a short empty directory. For Python 3.13.7 with assertions enabled.

    python -B -X utf8 verify-all.py --range-only
    python -B -X utf8 verify-all.py
    python -B -X utf8 verify-all.py --all --jobs 6

The first uses only the standard library. It checks the archive and recomputes all
315 one-sided limits from paired event lists. The second also needs NumPy 2.5.4,
regenerates selected inputs and runs the previous smoke tests. The third starts with
the full new range study, then checks A61 and the full unchanged v1.9 companion.
Use fewer workers on smaller machines. No network service or simulator is started.

The root README.md and verify.py belong to the earlier, nested v1.9-all package.
The new index is this file. Details of earlier replication coverage are in README.md.
The program and simulations are by the same project. A second implementation is a
consistency test, not independent peer review or radio hardware evidence.

## Paired channel calculations in Supplement S31

paired/paired_dependence.py reuses the 1,024 batches in fresh/ and observes the event
masks without altering scheduling. For each group, X, Y and C in paired/data/groups.csv
are lists of local 64-word event masks in hexadecimal separated by dots. X occurs only
under the reference policy, Y only under the alternative and C under both. Event
membership is per member. The score is reference risk minus alternative risk.
Integer lower and upper columns share the denominator in paired/data/certificate.json.
The two policies face one and the same conditional joint law. Different comparisons
can have different extremal laws. No new traffic enters S31.

## New batches and fixed channel range in Supplement S32

range/rebuild.py uses the portable traffic and scheduling functions to rebuild
32,768 fresh paired batches. It verifies source fingerprints, admissions, all seven
decision hashes, charges, counts and events evaluated on every six-bit word.
range/audit_range.py independently integrates the word law with rational numbers.
Its imports are all standard library modules. It never invokes the simulator.
The batch root is 20000000339+200003*i with 0<=i<32768. The 256 zlib-compressed
JSON blocks store 128 batches apiece. Decompress a block with zlib.decompress.
Its fields are the manifest digest, block number and batch list. Each batch stores
the seed, source digest and the nested sizes 256, 512, 1024 in order. Each size
stores the admission digest, decision digest and two groups. Each group stores
count, Base fee, Quota fee and the three lists of triplets (X,Y,C) in manifest
comparison order. In these blocks each entry is the five-bit guard set, not the
hexadecimal event mask in paired/. The event is that every guard is erased and
slot six succeeds. Repetition of a guard code represents distinct members.

In range/data/endpoints.csv indices 0 to 31 denote the 32 closed dependence bands,
32 the design point, 33 a test for harm at high persistence and 34 a test for harm
when either of two marginal laws can be chosen by input. For indices 33 and 34
the sign is reversed for the one-sided test. Columns in summary.csv revert to
the original sign. Negative upper limits indicate a possible harmful coupling.
Means are computed from scores rounded down to 1e-9 before aggregation.
The nine summaries and 315 limits form a single simultaneous family. Coverage
requires the specified conditional batch means. The limits say nothing about
real radio effects or incidence in unmodeled traffic.

Both local protocols are in Chinese. The accompanying English technical supplement
contains the definitions, proof, experimental units, inference and scope.
