"""Exact six-slot checks. Bit i denotes loss at slot i + 1 in a word."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb


def events():
    """Enumerate (10) by role and guard inclusion, without sorting advances."""
    lost = [sum(1 << w for w in range(64) if w & g == g) for g in range(64)]
    unions, nested = set(), {}
    assignments = 0
    # 0 irrelevant, 1 retained, 2 omitted and effective at the fixed state
    for roles in product(range(3), repeat=6):
        retained = sum(1 << i for i, role in enumerate(roles) if role == 1)
        omitted = [1 << i for i, role in enumerate(roles) if role == 2]
        choices = [m for m in range(64) if m & retained == m]
        for guards in product(choices, repeat=len(omitted)):
            assignments += 1
            union = 0
            for bit, guard in zip(omitted, guards, strict=True):
                union |= lost[guard] & ~lost[bit]
            assert union >> 63 == 0
            unions.add(union)
            chain = sorted(guards, key=int.bit_count)
            if all(g & h == g for g, h in zip(chain, chain[1:])):
                size = chain[0].bit_count() if chain else 6
                if chain:
                    assert union & ~lost[chain[0]] == 0
                # The minimum erasure count in the event is the smallest guard size.
                assert nested.setdefault(union, size) == size
    assert (assignments, len(unions), len(nested)) == (30011, 18306, 9366)
    return unions, nested


def transformed_columns():
    """Coefficients of 20**6 (1+t)**5 times each six-bit word probability."""
    words = []
    for w in range(64):
        old = w & 1
        row = [1 if old else 19]
        for j in range(1, 6):
            new = (w >> j) & 1
            c = 1 if new else 19
            b = 20 if old == new else 0
            row = [c*x + b*y for x, y in zip(row + [0], [0] + row, strict=True)]
            old = new
        # Six distinct rational evaluations identify the polynomial of degree at most five.
        p = F(1, 20)
        for t in range(6):
            alpha = (p + t) / (1 + t)
            q = p * (1 - alpha) / (1 - p)
            mass = p if w & 1 else 1 - p
            for j in range(1, 6):
                loss = alpha if w & (1 << (j - 1)) else q
                mass *= loss if w & (1 << j) else 1 - loss
            assert sum(v*t**k for k, v in enumerate(row)) == 20**6 * (1+t)**5 * mass
        words.append(row)
    columns = list(zip(*words, strict=True))
    assert [sum(c) for c in columns] == [20**6 * comb(5, k) for k in range(6)]
    return columns


def signs(nested):
    """Check the only class requiring a persistence threshold in Section IV-D."""
    columns = transformed_columns()
    counts = Counter()
    for event, size in nested.items():
        assert (size == 0) == bool(event & 1)
        if size == 0:
            counts["unguarded"] += 1
        elif size >= 2:
            counts["two_or_more_or_empty"] += 1
        else:
            ids = [w for w in range(1, 63) if (event >> w) & 1]
            assert min(w.bit_count() for w in ids) == 1
            diff = [100 * sum(col[w] for w in ids) - 3 * sum(col) for col in columns]
            assert diff[0] > 0 > diff[-1]
            positive = [c > 0 for c in diff if c]
            assert sum(a != b for a, b in zip(positive, positive[1:])) == 1
            counts["singleton"] += 1
    assert counts == {"unguarded": 4683, "two_or_more_or_empty": 1437, "singleton": 3246}
    # At the maximum of p*(alpha - alpha**5) its fourth power is at most (1/25)**4 / 5.
    assert F(1, 25)**4 / 5 < F(3, 100)**4
    print("PASS 9,366 nested events, 3,246 single sign changes and 384 word identities", flush=True)


def rectangle(unions, algebra):
    """Count every Bernstein comparison, retaining the integer sign exactly."""
    assert algebra.test() == 42 * 64
    columns = algebra.columns()
    assert len(columns) == 42
    p, alpha = F(1, 20), F(7, 10)
    mass = [algebra.word_mass(w, p, alpha) for w in range(64)]
    assert sum(mass) == 1
    totals = [3 * sum(c) for c in columns]
    assert min(totals) > 0
    failed = passed = comparisons = positives = 0
    for event in unions:
        ids = [i for i in range(64) if (event >> i) & 1]
        if sum(mass[i] for i in ids) > F(3, 100):
            failed += 1
            continue
        passed += 1
        for c, limit in zip(columns, totals, strict=True):
            comparisons += 1
            positives += 100 * sum(c[i] for i in ids) > limit
    assert (failed, passed, comparisons, positives) == (13230, 5076, 213192, 0)
    print("PASS 18,306 unions, 13,230 failures, 5,076 passes, 213,192 coefficients, 0 positive", flush=True)
