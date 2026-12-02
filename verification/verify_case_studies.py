"""Recompute the case-study residues without importing Workbench code."""
import argparse
import json
from fractions import Fraction
from math import comb, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def is_prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def legendre(a, p):
    value = pow(a, (p - 1) // 2, p)
    return -1 if value == p - 1 else value


def signed_quarter_harmonic(p):
    q = p // 4
    reciprocal_squares = sum(pow(k, -1, p) ** 2 for k in range(1, q + 1)) % p
    return reciprocal_squares * legendre(-1, p) * pow(4, -1, p) % p


def small_euler(n):
    values = [1]
    for j in range(1, n + 1):
        values.append(-sum(comb(j, k) * values[k] for k in range(0, j, 2)) if j % 2 == 0 else 0)
    return values[n]


def binomial_mod(n, k, modulus):
    # For every use here k < p and all denominator factors are units.
    top = bottom = 1
    for j in range(1, k + 1):
        top = top * (n - k + j) % modulus
        bottom = bottom * j % modulus
    return top * pow(bottom, -1, modulus) % modulus


def sun_rows():
    rows = []
    for p in range(5, 258, 2):
        if not is_prime(p):
            continue
        h, modulus = (p - 1) // 2, p**3
        exact = sum(Fraction(comb(2*k, k), 8**k) for k in range(h + 1))
        value = exact.numerator * pow(exact.denominator, -1, modulus) % modulus
        euler = small_euler(p - 3) % p
        assert euler == signed_quarter_harmonic(p)
        chi, sign = legendre(2, p), legendre(-2, p)
        delta = (value - chi) % modulus
        assert delta % p**2 == 0
        digit = delta // p**2
        assert digit == sign * euler * pow(4, -1, p) % p
        rows.append(dict(p=str(p), m=str(h), comparison_exponent=3, sum=str(value),
                         chi=chi, legendre_minus_two=sign, euler=str(euler),
                         third_digit=str(digit),
                         unsigned_sign_agrees=digit == chi * euler * pow(4, -1, p) % p))
    return rows


def unit_root_two_squares(a, p, e):
    # Hensel lift one digit at a time, independently of the Workbench's
    # Newton lifting at the full modulus.
    root, modulus = 2*a % p, p
    for _ in range(1, e):
        error = root**2 - 2*a*root + p
        assert error % modulus == 0
        digit = -error // modulus * pow(2*root - 2*a, -1, p) % p
        root += digit * modulus
        modulus *= p
    assert (root**2 - 2*a*root + p) % modulus == 0
    return root


def quarter_rows():
    rows = []
    for p in (13, 149, 241, 2946901):
        assert is_prime(p) and p % 4 == 1
        q, modulus = (p - 1) // 4, p**4
        signed_a = [a for a in range(-isqrt(p), isqrt(p) + 1) if a % 4 == 1
                    and a*a + isqrt(p - a*a)**2 == p]
        a, = signed_a
        binomial = binomial_mod(2*q, q, modulus)
        euler = signed_quarter_harmonic(p)
        root = unit_root_two_squares(a, p, 4)
        scale = root * legendre(2, p) * pow(2, 2*q, modulus)
        normalized = binomial * pow(scale, -1, modulus) % modulus
        delta = (normalized - 1) % modulus
        assert delta % p**2 == 0
        third, fourth = delta // p**2 % p, delta // p**3
        assert third == euler * pow(4, -1, p) % p
        rows.append(dict(p=str(p), m=str(q), comparison_exponent=4, a=str(a), euler=str(euler),
                         binomial=str(binomial), unit_root=str(root), normalized=str(normalized),
                         third_digit=str(third), fourth_digit=str(fourth)))
    return rows


def ramanujan_rows():
    rows = []
    for p in (16843, 2124679):
        assert is_prime(p)
        wolstenholme = binomial_mod(2*p - 1, p - 1, p**4)
        assert wolstenholme == 1
        h, modulus = (p - 1) // 2, p**6
        # The ratio of the unweighted g_k=C(2k,k)^3/256^k terms is
        # (2k-1)^3/(32*k^3). All k through Half are units.
        inv32 = pow(32, -1, modulus)
        last = total = 1
        for k in range(1, h + 1):
            last = last * pow((2*k - 1) * pow(k, -1, modulus), 3, modulus) * inv32 % modulus
            total = (total + (6*k + 1) * last) % modulus
        rhs = p * legendre(-1, p) % modulus
        delta = (total - rhs) % modulus
        assert delta and delta % p**5 == 0
        rows.append(dict(p=str(p), m=str(h), comparison_exponent=6, sum=str(total), last=str(last),
                         rhs=str(rhs), difference=str(delta), sixth_digit=str(delta // p**5),
                         valuation=5, wolstenholme_binomial=str(wolstenholme)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the reference JSON fixture")
    args = parser.parse_args()
    result = {"sun": sun_rows(), "quarter": quarter_rows(), "ramanujan": ramanujan_rows()}
    path = HERE / "records" / "independent-cases.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(path.read_text()) == result
    print("Independently verified", len(result["sun"]), "Sun rows,",
          len(result["quarter"]), "quarter rows and", len(result["ramanujan"]), "Ramanujan rows.")


if __name__ == "__main__":
    main()

