"""Verify the manuscript v2.6 reading of Fig. 2 and Eqs. (1) and (10) offline."""
import argparse
import hashlib
import json
import subprocess
import sys
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PREVIOUS = ROOT / "revision25"
CERTIFICATE = ROOT / "replication" / "core" / "实验结果" / "随机分区36" / "certificate.json"


def check_files():
    entries = (HERE / "SHA256SUMS").read_text(encoding="utf8").splitlines()
    assert [s.split("  ", 1)[1] for s in entries] == ["README.md", "verify.py"]
    for entry in entries:
        digest, name = entry.split("  ", 1)
        assert hashlib.sha256((HERE / name).read_bytes()).hexdigest() == digest
    assert hashlib.sha256(CERTIFICATE.read_bytes()).hexdigest() == (
        "05bb66a419a5460b0ce19c30686e8e1766e385fe03ef83735898e7b928e4e025"
    )


def interval_c():
    cert = json.loads(CERTIFICATE.read_bytes())
    b, c, d = cert["bands"][1:4]
    assert [b["name"], c["name"], d["name"]] == ["B", "C", "D"]
    assert b["hi"] == c["lo"] == "u2" and c["hi"] == d["lo"] == "v1"
    assert c["weights"] == {"2": 2, "3": 3, "0": 2} and c["ratio"] == "12/7"
    assert all(stage["open"] == 0 for stage in c["checks"])
    roots = {row["name"]: row for row in cert["boundaries"]}
    p, cap, design = F(1, 20), F(3, 100), F(7, 10)
    assert 1 - cap / p == F(2, 5)
    # On [p, 0.95] both products increase strictly. The certificate
    # uses ascending powers, with a common positive scale per polynomial.
    for name, coefficients, scale in (("u2", [-2, 0, 5], 100),
                                      ("v1", [-38, 5, -10, 100], 1900)):
        row = roots[name]
        assert row["poly"] == coefficients and row["hi"] == row["lo"] + 1
        lo, hi = (F(row[key], row["den"]) for key in ("lo", "hi"))
        assert p < lo < hi < F(19, 20)
        assert hi < design if name == "u2" else design < lo
        for a, sign in ((lo, -1), (hi, 1)):
            r2 = p + (a - p) ** 2 / (1 - p)
            product = a * a if name == "u2" else a * r2
            risk = p * (1 - product)
            value = sum(v * a**k for k, v in enumerate(coefficients))
            assert value == scale * (cap - risk) and sign * value > 0
        print(f"PASS {name} exact risk bracket, root ≈ {float((lo+hi)/2):.12f}")
    print("PASS C = [u2, v1), R weights (2,3,2)/7, design a = 0.70 inside C")


def guard_families():
    sys.path.insert(0, str(PREVIOUS))
    from events import events

    unions, nested = events()
    assert set(nested) < unions and len(unions.difference(nested)) == 8940
    print("PASS 9,366 nested-guard events form a proper subset of 18,306 unions")


def clearance():
    """Check strict and weak boundaries in milliseconds, without rounding."""
    prior, tau = 100, 20
    # Two possible omissions and one retained slot. Reuse each erasure
    # word for the full and reduced schedules. No random sampling.
    for rc in (89, 90, 91, 100, 110):
        c = min(rc, prior)
        for guard in (89, 90, 91):
            z = (70, 71, guard)
            for lost in range(8):
                delivered = {i for i in range(3) if not (lost >> i) & 1}
                full = min([c] + [z[i] for i in delivered])
                reduced = min([c] + [z[i] for i in delivered & {2}])
                eligible = {i for i in (0, 1) if c > z[i] + tau}
                guards = {i: {j for j in (2,) if z[j] <= z[i] + tau} for i in eligible}
                union = any(guards[i].isdisjoint(delivered) for i in eligible & delivered)
                assert union == (reduced - full > tau)
                if rc >= prior:
                    assert eligible == {i for i in (0, 1) if prior > z[i] + tau}
                if lost == 6:  # Only slot 0 is delivered
                    assert union == (rc > 90)
                if lost == 2 and rc > 90:
                    assert union == (guard > 90)
    print("PASS Eqs. (1) and (10), early and late clearance, threshold equality")


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions by omitting -O and -OO.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", action="store_true", help="also rebuild Fig. 2 (NumPy)")
    parser.add_argument("--all", action="store_true", help="include Fig. 2 and all Bernstein tests (NumPy)")
    args = parser.parse_args()
    check_files()
    flags = ["--all"] if args.all else ["--figure"] if args.figure else []
    print("Replaying the unchanged v2.5 proof checks first.", flush=True)
    subprocess.run([sys.executable, "-B", "-X", "utf8", str(PREVIOUS / "verify.py"), *flags],
                   cwd=ROOT, check=True)
    interval_c()
    guard_families()
    clearance()
    check_files()
    print("PASS manuscript v2.6 / replication package v1.3.1")


if __name__ == "__main__":
    main()
