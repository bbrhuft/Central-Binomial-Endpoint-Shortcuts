"""Verify direct sums, lower precisions and archived exact residue pairs."""
import csv
from math import isqrt
from pathlib import Path
from random import Random

from endpoint_shortcuts import (
    HALF_POWER_SUM_PRECISIONS, PAIR_PRECISIONS, HalfPowerResult, evaluate, quarter_euler_residue,
)

HERE = Path(__file__).resolve().parent


def cutoff(p, name):
    h = (p - 1) // 2
    return {
        "half": h, "half-3": h - 3, "half+3": h + 3, "full": p - 1, "full-3": p - 4,
        "quarter": (p - 1) // 4, "three-quarters": 3 * (p - 1) // 4,
        "two-thirds": 2 * (p - 1) // 3,
        "2p-1": 2 * p - 1, "2p-4": 2 * p - 4, "3p-1": 3 * p - 1,
        "p^2-1": p*p - 1, "p^2-4": p*p - 4, "2p^2-1": 2*p*p - 1,
    }[name]


def direct(p, family, m, precision):
    """Sum every term using exact integer binomials and the original weight."""
    modulus = p**precision
    rank = int(family[-1]) if family.startswith("power-") else 1
    divisor = 8 if family in ("eighth", "weighted-eighth") else 4
    geometric_step = pow(divisor, -rank, modulus)
    binomial, geometric, total = 1, 1, 0
    for k in range(m + 1):
        term = pow(binomial, rank, modulus) * geometric % modulus
        if family.startswith("power-"):
            weight = (2*k + 1)**rank - (2*k)**rank
        elif family == "weighted-eighth":
            weight = 1 - 2*k
        else:
            weight = 1
        total = (total + weight * term) % modulus
        geometric = geometric * geometric_step % modulus
        # The division here is exact in Z, even for k+1 a multiple of p.
        binomial = binomial * (4*k + 2) // (k + 1)
    return total, term


def eligible(p, family, name):
    if p == 3 and family != "eighth":
        return False
    if name in ("quarter", "three-quarters"):
        return p % 4 == 1
    if name == "two-thirds":
        return p % 6 == 1
    if name == "full-3" and family == "eighth":
        return p >= 5
    if name in ("half-3", "half+3"):
        return p >= 7
    if name in ("2p-4", "p^2-4") or (name == "full-3" and family != "eighth"):
        return p >= 11
    if name == "3p-1":
        return p >= 7
    return True


def check_direct(rng):
    complete = lower = sum_only = mixed = 0
    for p in range(3, 252, 2):
        if any(p % d == 0 for d in range(3, isqrt(p) + 1, 2)):
            continue
        for family, cases in PAIR_PRECISIONS.items():
            for name, high in cases.items():
                if not eligible(p, family, name) or ("p^2" in name and p > 47):
                    continue
                m = cutoff(p, name)
                expected = direct(p, family, m, high)
                requested = high if name == "quarter" else None
                assert evaluate(p, family, name, requested, rng=rng) == expected, (
                    p, family, name, high,
                )
                complete += 1
                for e in range(1, high):
                    projection = tuple(x % p**e for x in expected)
                    assert evaluate(p, family, name, e, rng=rng) == projection, (p, family, name, e)
                    lower += 1
                if name == "half" and family in ("quarter", "weighted-eighth"):
                    assert evaluate(p, family, name, 4, sum_only=True) == direct(p, family, m, 4)[0]
                    sum_only += 1
                if name == "half" and family in HALF_POWER_SUM_PRECISIONS:
                    ceiling = HALF_POWER_SUM_PRECISIONS[family]
                    total, term = direct(p, family, m, ceiling)
                    max_pair = HalfPowerResult(total, ceiling, term % p**high, high)
                    assert evaluate(p, family, name, mixed_precision=True) == max_pair
                    assert evaluate(p, family, name, sum_only=True) == total
                    for e in range(1, ceiling):
                        sum_residue = total % p**e
                        last_e = min(e, high)
                        expected_pair = HalfPowerResult(sum_residue, e, term % p**last_e, last_e)
                        assert evaluate(p, family, name, e, mixed_precision=True) == expected_pair
                        assert evaluate(p, family, name, e, sum_only=True) == sum_residue
                    mixed += 1
    print(f"{complete} direct complete-pair checks, {lower} lower-precision projections, "
          f"{sum_only} linear Half sum-only checks, {mixed} weighted Half mixed-precision checks.")


def check_archive(rng, filename):
    expected = {}
    with filename.open(newline="") as stream:
        for record in csv.DictReader(stream):
            p, e = int(record["p"]), int(record["precision"])
            family, name = record["family"], record["cutoff"]
            pair = int(record["sum"]), int(record["last_term"])
            assert cutoff(p, name) == int(record["m"])
            key = p, family, name, e
            assert expected.setdefault(key, pair) == pair, (filename, key)
    for (p, family, name, e), pair in expected.items():
        assert evaluate(p, family, name, e, rng=rng) == pair, (filename, p, family, name, e)
        for lower in range(1, e):
            assert evaluate(p, family, name, lower, rng=rng) == tuple(x % p**lower for x in pair)
    print(f"{len(expected)} distinct complete-pair queries matched {filename.name}.")


def check_errors():
    for args in (
        (15, "eighth", "half"), (2**64+1, "eighth", "half"),
        (7, "quarter", "quarter"), (11, "power-6", "two-thirds"),
        (7, "power-5", "full-3"), (5, "eighth", "half+3"),
        (5, "power-5", "3p-1"), (5, "quarter", "half", 4),
        (11, "power-3", "p^2-1", 10), (11, "power-3", "quarter"),
        (7, "quarter", "three-quarters", 3),
        (13, "quarter", "three-quarters", 4),
        (13, "weighted-eighth", "three-quarters", 4),
        (5, "quarter", "two-thirds", 3),
        (11, "weighted-eighth", "two-thirds", 3),
        (7, "quarter", "two-thirds", 4),
        (7, "weighted-eighth", "two-thirds", 4),
        (3, "power-3", "half", 3),
        (7, "power-5", "half", 4),
        (13, "quarter", "quarter", 4),
    ):
        try:
            evaluate(*args)
        except ValueError:
            continue
        raise AssertionError(f"Accepted invalid query: {args}")
    for args, kwargs in (
        ((7, "power-3", "half", 7), {"mixed_precision": True}),
        ((7, "power-3", "half", 7), {"sum_only": True}),
        ((7, "power-3", "half"), {"mixed_precision": True, "sum_only": True}),
        ((7, "power-3", "full"), {"mixed_precision": True}),
        ((13, "quarter", "quarter", 2), {"euler_residue": 10}),
        ((13, "quarter", "three-quarters", 3), {"euler_residue": 10}),
        ((13, "quarter", "quarter", 3), {"euler_residue": True}),
    ):
        try:
            evaluate(*args, **kwargs)
        except ValueError:
            continue
        raise AssertionError(f"Accepted invalid query: {args}, {kwargs}")


def check_fractional_lifts(rng):
    p = 1_000_000_009
    # Each cutoff shares one terminal binomial reconstructed from
    # independent Harvey/NTL factorial products.
    for (name, family), expected in {
        ("three-quarters", "quarter"): (178107105386205409049173275, 562120481757613424286762206),
        ("three-quarters", "weighted-eighth"): (759985036860008034181284876, 398364645810008417022539733),
        ("two-thirds", "quarter"): (45346575373437391687863953, 177571730524693968338935672),
        ("two-thirds", "weighted-eighth"): (902277949131042519094869450, 612690394358307987596850392),
    }.items():
        assert evaluate(p, family, name, rng=rng) == expected
        assert evaluate(p, family, name, 3, sum_only=True, rng=rng) == expected[0]
        for precision in (1, 2):
            assert evaluate(p, family, name, precision, rng=rng) == tuple(
                residue % p**precision for residue in expected
            )
    print("Four upper-fractional pairs matched the Harvey/NTL reference modulo p³.")


def check_weighted_half():
    # C(p-1,(p-1)/2) modulo p^3 from Harvey/NTL scalar interval products.
    for p, binomial in (
        (1_000_000_007, 141054423995078208053880728),
        (1_000_000_009, 140071349769552871580196616),
    ):
        modulus = p**3
        h = (p - 1) // 2
        rho = binomial * pow(4, -h, modulus) % modulus
        for rank in (3, 5, 6, 7):
            term = pow(rho, rank, modulus)
            expected = HalfPowerResult(p**rank * term, rank+3, term, 3)
            assert evaluate(p, f"power-{rank}", "half", mixed_precision=True) == expected
    print("Eight weighted Half pairs matched the Harvey/NTL terminal binomial reference.")


def check_lower_quarter_lift(rng):
    p = 1_000_000_009
    # Euler correction from shifted factorial products and residue pairs
    # from independent ordinary factorial products, cross-checked by
    # reducing the prior p^8 outputs.
    for family, expected in {
        "quarter": (957661110647757234259262097, 95599727540517517121072299),
        "weighted-eighth": (715432319070449143684021223, 45521958204737879155354837),
    }.items():
        assert evaluate(p, family, "quarter", euler_residue=367881665, rng=rng) == expected
        assert evaluate(p, family, "quarter", rng=rng) == tuple(
            value % p**2 for value in expected
        )
    # E_2 = -1 and E_10 = -50521.
    assert quarter_euler_residue(5) == 4 and quarter_euler_residue(13) == 10
    assert evaluate(13, "quarter", "quarter", 3, euler_residue=-3) == (1238, 2060)
    print("Both lower-quarter pairs matched the Harvey/NTL reference modulo p³.")


if __name__ == "__main__":
    rng = Random(31)
    check_errors()
    check_direct(rng)
    check_fractional_lifts(rng)
    check_weighted_half()
    check_lower_quarter_lift(rng)
    check_archive(rng, HERE / "fixtures/endpoint-pairs.csv")
