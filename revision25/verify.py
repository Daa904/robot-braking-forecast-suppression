"""Offline checks for manuscript v2.5. Run from an extracted copy of the release."""
import argparse
import hashlib
import json
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CORE = ROOT / "replication" / "core"
BANDS = CORE / "实验结果" / "随机分区36"


def read(path):
    return json.loads(path.read_bytes())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(directory, *args):
    subprocess.run([sys.executable, "-B", "-X", "utf8", *args], cwd=directory, check=True)


def manifest():
    lines = (HERE / "SHA256SUMS").read_text(encoding="utf8").splitlines()
    expected = sorted(["README.md", "verify.py", "events.py"])
    assert [line.split("  ", 1)[1] for line in lines] == expected
    for line in lines:
        signature, name = line.split("  ", 1)
        assert sha(HERE / name) == signature, name
    for name, signature in read(BANDS / "hashes.json").items():
        folder = CORE / "src" / "revision18" if name.endswith(".py") else BANDS
        assert (folder / name).resolve().parent == folder.resolve()
        assert sha(folder / name) == signature, name
    assert sha(BANDS / "certificate.json") == "05bb66a419a5460b0ce19c30686e8e1766e385fe03ef83735898e7b928e4e025"


def evidence():
    # Rebuild the 12,395-pair histogram, verify all three seed sets and both integer units.
    run(ROOT, "revision24/verify.py")
    for population, batches in (("history", 64), ("fresh", 32)):
        table = read(ROOT / "revision24" / "results" / ("fixed-" + population + ".json"))
        assert table["batches"] == batches and table["n"] == 8192 * batches
        f, ell = (table["results"][rule] for rule in ("F", "L"))
        print(population, table["n"], "approaches", flush=True)
        for field, factor, unit, label in (
            ("sent", 1000, "cost_unit", "sends per 1,000"),
            ("mass", 1000000, "risk_unit", "violations per million"),
        ):
            diff = Fraction(factor * (ell[field] - f[field]), table[unit] * table["n"])
            assert diff > 0
            print(f"  L minus F {label} = {float(diff):.9f}", flush=True)
    cert = read(BANDS / "certificate.json")
    assert [cert[k] for k in ("scalar", "events", "full", "coarse")] == [129548, 9366, 253268, 26212]
    assert "".join(b["name"] for b in cert["bands"]) == "ABCDEFGH"
    ratios = ["21/13", "8/5", "12/7", "5/3", "22/15", "19/13", "16/11", "10/7"]
    for b, ratio in zip(cert["bands"], ratios, strict=True):
        w = b["witness"]
        assert b["ratio"] == w["ratio"] == ratio
        assert Fraction(w["floor"], w["denominator"]) == Fraction(ratio)
        assert b["checks"] and all(row["open"] == 0 for row in b["checks"])
    c = cert["bands"][2]
    assert (c["lo"], c["hi"], c["weights"]) == ("u2", "v1", {"0": 2, "2": 2, "3": 3})
    assert c["witness"]["weights"] == [4, 3, 2] and c["witness"]["best"] == [1, 2, 2]
    assert c["checks"][0]["stages"] == {
        "records": 23260, "paired": 25493, "expand": 139, "refine": 2961, "scalar": 57
    }
    print("PASS Fig. 2 stored records A-H, including interval C. Use --figure for recomputation.", flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Run Python without -O or -OO.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", action="store_true", help="rebuild the Fig. 2 certificate and run its cross-checks (NumPy)")
    parser.add_argument("--all", action="store_true", help="also check all Eq. (10) guard assignments and the Bernstein signs (NumPy)")
    args = parser.parse_args()
    manifest()
    evidence()
    from events import events, signs, rectangle

    unions, nested = events()
    signs(nested)
    if args.figure or args.all:
        sys.path.insert(0, str(CORE / "src"))
        from revision18 import domain

        graph, ordered, _ = domain.event_tables()
        assert len(graph[-1][0]) == 129548 and set(ordered) == set(nested)
        print("PASS identical events from guard chains and sorted advances", flush=True)
        del graph, ordered
        run(CORE / "src", "-m", "revision18.proof")
        run(CORE / "src", "-m", "revision18.audit")
    if args.all:
        sys.path.insert(0, str(CORE / "legacy"))
        import word_algebra
        from revision18 import check_finite

        rectangle(unions, word_algebra)
        last = check_finite.logic()[-1]
        assert last["minimal"] == 756 and last["online_systems"] == 20
        print("PASS 756 minimal failures and at most 20 joint tests for the sixth slot", flush=True)
    manifest()
    print("PASS manuscript v2.5 / replication package v1.3.0", flush=True)


if __name__ == "__main__":
    main()
