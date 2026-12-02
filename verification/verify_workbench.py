"""Reproduce the Workbench 2.4 comparisons with Python's standard library.

The default checks the shipped CSV and journals. --write-csv PATH also writes
the independently computed level-8 rows. Use --run EXE to repeat the five
native jobs, or --records DIR to check an existing set of journals.
"""
import argparse
import csv
import io
import json
import subprocess
import tempfile
from math import comb, isqrt, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
SETUPS = HERE.parent / "workbench/experiments"
JOBS = {
    "kilbourn-04": "04-kilbourn-hecke-p3.json",
    "kilbourn-11": "11-kilbourn-trace-next-digit-p4.json",
    "kilbourn-12": "12-kilbourn-unit-root-next-digit-p4.json",
    "bauer-14": "14-bauer-full-half-tail-p8.json",
    "vandiver": "vandiver-quarter-theorem-3-2.json",
}
FIELDS = ["p", "m", "ap", "sum_mod_p4", "last_mod_p4", "ordinary",
          "root_mod_p4", "root_mod_p8", "trace_discrepancy_digit",
          "root_discrepancy_digit"]


def eta_coefficients(bound):
    # q times the coefficient vector of prod_n (1-q^(2n))^4(1-q^(4n))^4.
    coeff = [0] * (bound + 1)
    coeff[1] = 1
    for d in (2, 4):
        for j in range(d, bound + 1, d):
            for _ in range(4):
                for i in range(bound, j - 1, -1):
                    coeff[i] -= coeff[i - j]
    return coeff


def unit_root(p, ap, exponent):
    # Lift one base-p digit at a time using the derivative modulo p.
    root, modulus = ap % p, p
    slope_inv = pow(ap, -1, p)
    for _ in range(1, exponent):
        quotient, rest = divmod(root * (root - ap) + p**3, modulus)
        assert not rest
        root += modulus * (-quotient * slope_inv % p)
        modulus *= p
    assert (root * (root - ap) + p**3) % modulus == 0 and root % p == ap % p
    return root


def independent_rows():
    bound = 499
    coeff = eta_coefficients(bound)
    records = {}
    for p in range(3, bound + 1, 2):
        if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            continue
        mod = p**4
        total = 0
        for j in range(p):
            rho = comb(2 * j, j) * pow(4, -j, mod) % mod
            last = pow(rho, 4, mod)
            total = (total + last) % mod
        ap = coeff[p]
        assert (total - ap) % p**3 == 0
        digit_trace = ((total - ap) // p**3) % p
        r = dict(p=p, m=p-1, ap=ap, sum_mod_p4=total, last_mod_p4=last,
                 ordinary=int(ap % p != 0), root_mod_p4=None, root_mod_p8=None,
                 trace_discrepancy_digit=digit_trace, root_discrepancy_digit=None)
        if r["ordinary"]:
            root8 = unit_root(p, ap, 8)
            root4 = root8 % mod
            assert root4 == (ap - p**3 * pow(ap, -1, mod)) % mod
            assert (total - root4) % p**3 == 0
            digit_root = ((total - root4) // p**3) % p
            assert (digit_root - digit_trace - pow(ap, -1, p)) % p == 0
            r.update(root_mod_p8=root8, root_mod_p4=root4, root_discrepancy_digit=digit_root)
        records[p] = r
    return records


def journal(path, version):
    with path.open(encoding="utf-8") as file:
        header = json.loads(next(file))
        assert header["type"] == "header" and header["engineVersion"] == version
        assert not header.get("hitsOnly")
        rows = {}
        for line in file:
            entry = json.loads(line)
            assert entry["type"] == "batch"
            for row in entry.get("rows", []):
                p = int(row["p"])
                assert p not in rows
                rows[p] = row
    return rows


def compare(records, observations):
    ordinary = {p for p, r in observations.items() if r["ordinary"]}
    assert len(observations) == 94 and set(observations) - ordinary == {11}
    for setup, exponent in [("04", 3), ("11", 4), ("12", 4)]:
        new = journal(records / f"kilbourn-{setup}.jsonl", "2.4.0")
        assert set(new) == (set(observations) if setup == "04" else ordinary)
        for p, row in new.items():
            r, mod = observations[p], p**exponent
            right = r["ap"] if setup != "12" else r["root_mod_p4"]
            c = row["compare"]
            assert int(row["a"]["m"]) == r["m"]
            assert int(row["a"]["sum"]) == int(c["left"]) == r["sum_mod_p4"] % mod
            assert int(row["a"]["last"]) == r["last_mod_p4"] % mod
            assert int(c["right"]) == right % mod and c["precision"] == exponent
            assert c["invariants"]["ap"]["precision"] is None
            assert int(c["invariants"]["ap"]["value"]) == r["ap"]
            diff = (r["sum_mod_p4"] - right) % mod
            assert int(c["difference"]) == diff
            assert c["valuation"] == (3 if diff else exponent)
            assert c["valuationExact"] == bool(diff)
            assert c["firstDifferingDigit"] == (4 if diff else None)
            assert row["status"] == ("Differs" if diff else "Agrees")
            if setup == "12":
                x = row["compare"]["invariants"]["mfroot"]
                assert int(x["value"]) == r["root_mod_p8"] and x["precision"] == 8
    for field, expected in [("trace_discrepancy_digit", [3]), ("root_discrepancy_digit", [197])]:
        assert sorted(p for p in ordinary if observations[p][field] == 0) == expected
    quarter = journal(records/"vandiver.jsonl", "2.4.0")
    assert set(quarter) == {149, 241, 2946901}
    for p, digit in [(149, 67), (241, 78), (2946901, 2069705)]:
        r = quarter[p]
        assert r["status"] == "Agrees" and int(r["a"]["m"]) == (p-1)//4
        assert r["compare"]["precision"] == 4 and int(r["compare"]["difference"]) == 0
        assert int(r["compare"]["left"]) == int(r["compare"]["right"]) == 1+digit*p**3


def check_bauer(records):
    """Direct full and half prefixes and the conditional two-hit tail."""
    new = journal(records / "bauer-14.jsonl", "2.4.0")
    primes = [p for p in range(5, 998, 2)
              if all(p % d for d in range(2, isqrt(p) + 1))]
    assert set(new) == set(primes) and len(primes) == 166
    hits = []
    for p in primes:
        m, mod = (p - 1) // 2, p**8
        rho, total = 1, 1
        for j in range(1, p):
            rho = rho * (2*j - 1) * pow(2*j, -1, mod) % mod
            sign = -1 if j % 2 else 1
            total = (total + sign * (4*j + 1) * pow(rho, 3, mod)) % mod
            if j == m:
                half = total
        difference = (total - half) % mod
        assert difference % p**4 == 0
        if difference % p**5 == 0:
            hits.append(p)
        c = new[p]["compare"]
        assert c["precision"] == 8
        assert (int(c["left"]), int(c["right"]), int(c["difference"])) == (total, half, difference)
    assert hits == [5, 53]
    zero = prod(1 - 1/p for p in primes)
    one = zero * sum(1/(p-1) for p in primes)
    mean = sum(1/p for p in primes)
    assert round(mean, 5) == 1.36475 and round(1 - zero - one, 5) == 0.39978


def verify(records, rows):
    compare(records, rows)
    check_bauer(records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--records", type=Path, default=HERE / "records")
    source.add_argument("--run", type=Path, metavar="EXE")
    parser.add_argument("--write-csv", type=Path)
    args = parser.parse_args()
    rows = independent_rows()
    if args.run:
        binary = args.run.resolve(strict=True)
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for name, setup in JOBS.items():
                command = [str(binary), "-run", str(SETUPS / setup), "-workers", "2",
                           "-output", str(folder / (name + ".jsonl"))]
                result = subprocess.run(command, capture_output=True, text=True)
                if result.returncode:
                    raise SystemExit(result.stderr or result.stdout or f"Could not run {setup}")
            verify(folder, rows)
    else:
        verify(args.records, rows)
    buf = io.StringIO(newline="")
    out = csv.DictWriter(buf, fieldnames=FIELDS, lineterminator="\n")
    out.writeheader()
    out.writerows(rows.values())
    if args.write_csv:
        args.write_csv.write_text(buf.getvalue(), encoding="utf-8")
    else:
        assert (HERE / "records/kilbourn-exact.csv").read_text(encoding="utf-8") == buf.getvalue()
    print("94 odd primes, 93 ordinary. Checked all 280 comparisons in Workbench 2.4.0.")
    print("Fourth-digit agreements among ordinary primes: trace {3}, root {197}.")
    print("Bauer tail: 166 direct prefixes; fifth digit vanishes at 5 and 53.")
    print("All three v2.4 Vandiver comparisons agree modulo p^4.")


if __name__ == "__main__":
    main()
