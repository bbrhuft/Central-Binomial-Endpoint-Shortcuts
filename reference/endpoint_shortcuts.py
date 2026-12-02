"""Central-Binomial Endpoint Shortcuts. Python 3.10+, standard library only."""
import argparse
import json
from dataclasses import asdict, dataclass
from math import comb, isqrt
from random import SystemRandom


@dataclass(frozen=True)
class Endpoint:
    offset: int = 0
    multiple: int = 1
    depth: int = 1


@dataclass(frozen=True)
class HalfPowerResult:
    """Canonical residues with their respective exponents of p."""
    sum: int
    sum_precision: int
    last_term: int
    last_term_precision: int


ENDPOINTS = {
    "full": Endpoint(),
    "full-3": Endpoint(3),
    "2p-1": Endpoint(multiple=2),
    "2p-4": Endpoint(3, 2),
    "3p-1": Endpoint(multiple=3),
    "p^2-1": Endpoint(depth=2),
    "p^2-4": Endpoint(3, depth=2),
    "2p^2-1": Endpoint(multiple=2, depth=2),
}

PAIR_PRECISIONS = {
    "eighth": {name: 2 for name in ("half-3", "half", "half+3", "full-3", "full")},
    "quarter": {"quarter": 3, "three-quarters": 3, "two-thirds": 3, "half": 3, "full": 4},
    "weighted-eighth": {"quarter": 3, "three-quarters": 3, "two-thirds": 3, "half": 3, "full": 4},
    "power-3": {"half": 3, "full": 6, "full-3": 6, "half+3": 6, "p^2-1": 9},
    "power-5": {
        "half": 3, "full": 8, "full-3": 8, "half+3": 8, "2p-1": 8, "2p-4": 8, "3p-1": 8,
        "p^2-1": 13, "p^2-4": 13, "2p^2-1": 13,
    },
    "power-6": {"half": 3, "two-thirds": 8, "three-quarters": 8, "full": 9},
    "power-7": {"half": 3, "full": 10},
}

HALF_POWER_SUM_PRECISIONS = {f"power-{rank}": rank + 3 for rank in (3, 5, 6, 7)}


def _is_prime_u64(p):
    """Deterministic Miller–Rabin for 2 <= p < 2**64."""
    if p < 2 or p % 2 == 0:
        return p == 2
    odd_part = p - 1
    twos = 0
    while odd_part % 2 == 0:
        twos += 1
        odd_part //= 2
    for base in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if base % p == 0:
            continue
        value = pow(base, odd_part, p)
        if value in (1, p - 1):
            continue
        for _ in range(twos - 1):
            value = value * value % p
            if value == p - 1:
                break
        else:
            return False
    return True


def _validate_prime(p, minimum, assume_prime):
    if type(p) is not int or p < minimum or p % 2 == 0:
        raise ValueError("expected an eligible odd prime")
    if not assume_prime:
        if p >= 2**64:
            raise ValueError("p >= 2**64 requires assume_prime=True and external validation")
        if not _is_prime_u64(p):
            raise ValueError("p must be prime")


def _cutoff(p, family, name):
    """Resolve the inclusive index and check the formula's prime class."""
    half = (p - 1) // 2
    if name in ("quarter", "three-quarters"):
        if p % 4 != 1:
            raise ValueError("this cutoff requires p ≡ 1 (mod 4)")
        return (p - 1) // 4 * (1 if name == "quarter" else 3)
    if name == "two-thirds":
        if p % 6 != 1:
            raise ValueError("this cutoff requires p ≡ 1 (mod 6)")
        return 2 * (p - 1) // 3
    if name.startswith("half"):
        offset = {"half": 0, "half-3": -3, "half+3": 3}[name]
        m = half + offset
        if not 0 <= m < p:
            raise ValueError("the Half offset must lie in [0, p-1]")
        return m

    endpoint = ENDPOINTS[name]
    if family != "eighth" and (p <= 2 * endpoint.multiple or endpoint.offset >= half):
        raise ValueError("endpoint requires p > 2·multiple and offset < (p-1)/2")
    m = endpoint.multiple * p**endpoint.depth - 1 - endpoint.offset
    if m < 0:
        raise ValueError("the Full offset must be nonnegative")
    return m


def _lucas_u(n, modulus):
    # U(0)=0, U(1)=1, U(n+1)=6*U(n)-U(n-1).
    current, following = 0, 1
    for bit in bin(n)[2:]:
        even = current * (2 * following - 6 * current) % modulus
        odd = (following * following - current * current) % modulus
        if bit == "0":
            current, following = even, odd
        else:
            current, following = odd, (6 * odd - even) % modulus
    return current


def _eighth(p, m):
    half, full = (p - 1) // 2, p - 1
    modulus = p * p
    chi = 1 if p % 8 in (1, 7) else -1
    if m > half and full - m < m - half:
        anchor, total, term = full, chi + _lucas_u(p - chi, modulus), -p
    else:
        anchor, total = half, chi
        term = (-1)**half * pow(2, half, modulus) % modulus

    for j in range(anchor + 1, m + 1):
        term = term * (2 * j - 1) * pow(4 * j, -1, modulus) % modulus
        total += term
    for j in range(anchor, m, -1):
        total -= term
        term = term * (4 * j) * pow(2 * j - 1, -1, modulus) % modulus
    return total % modulus, term % modulus


def _quadratic_form(p, d, rng):
    """Cornacchia descent after finding a root of -d in F_p."""
    exponent = (p - 1) // 2
    if d == 1:
        while True:
            root = pow(rng.randrange(2, p), (p - 1) // 4, p)
            if root * root % p == p - 1:
                break
    else:
        # Cipolla exponentiation in F_p[t]/(t^2-c).
        a = rng.randrange(p)
        c = (a * a + d) % p
        while pow(c, exponent, p) != p - 1:
            a = rng.randrange(p)
            c = (a * a + d) % p
        x, y = 1, 0
        for bit in bin((p + 1) // 2)[2:]:
            x, y = (x * x + c * y * y) % p, 2 * x * y % p
            if bit == "1":
                x, y = (a * x + c * y) % p, (x + a * y) % p
        if y or (x * x + d) % p:
            raise ArithmeticError("Cipolla root failed verification")
        root = x
    a, b = p, min(root, p - root)
    while b * b > p:
        a, b = b, a % b
    c = isqrt((p - b * b) // d)
    if b * b + d * c * c != p:
        raise ArithmeticError("Cornacchia representation failed verification")
    return b, c


def _quarter_odd_component(p, rng):
    a, b = _quadratic_form(p, 1, rng)
    odd = a if a % 2 else b
    return odd if odd % 4 == 1 else -odd


def _quarter_binomial_and_fermat_quotient(p, rng):
    a = _quarter_odd_component(p, rng)
    modulus = p * p
    fermat_quotient = (pow(2, p - 1, modulus) - 1) // p
    factor = 1 + p * fermat_quotient * pow(2, -1, modulus)
    coefficient = factor * (2 * a - p * pow(2 * a, -1, modulus)) % modulus
    return coefficient, fermat_quotient


def quarter_euler_residue(p, *, assume_prime=False):
    """Return E_(p-3) modulo p for p ≡ 1 (mod 4), using O(p) modular work."""
    _validate_prime(p, 5, assume_prime)
    if p % 4 != 1:
        raise ValueError("this cutoff requires p ≡ 1 (mod 4)")

    # Keep degrees 0, 1, 2 of the product of (k + X) modulo p.
    constant, linear, quadratic = 1, 0, 0
    for k in range(1, (p - 1)//4 + 1):
        constant, linear, quadratic = (
            k * constant % p,
            (k * linear + constant) % p,
            (k * quadratic + linear) % p,
        )
    inverse = pow(constant, -1, p)
    reciprocal_sum = linear * inverse % p
    reciprocal_squares = reciprocal_sum**2 - 2 * quadratic * inverse
    return reciprocal_squares * pow(4, -1, p) % p


def _quarter_binomial_p3(p, euler_residue, rng):
    modulus = p**3
    twice_a = 2 * _quarter_odd_component(p, rng)
    inverse = pow(twice_a, -1, modulus)
    fermat_quotient = (pow(2, p - 1, modulus) - 1) // p
    # Cosgrave–Dilcher, Theorem 3.
    first = twice_a - p * inverse - p**2 * pow(inverse, 3, modulus)
    second = 1 + p * fermat_quotient * pow(2, -1, modulus)
    second += p**2 * (2 * euler_residue - fermat_quotient**2) * pow(8, -1, modulus)
    return first * second % modulus


def _reflected_binomial_unit(p, m, name, rng):
    """Return C(2m,m)/p modulo p² by factorial reflection."""
    q = p - 1 - m
    modulus = p * p
    if name == "three-quarters":
        lower, q2 = _quarter_binomial_and_fermat_quotient(p, rng)
        delta = q2 + 2
    else:
        a, b = _quadratic_form(p, 3, rng)
        t, _ = next((x, y) for x, y in ((2*a, 2*b), (a+3*b, a-b), (a-3*b, a+b))
                    if y % 3 == 0)
        if t % 3 != 1:
            t = -t
        lower = -t + p * pow(t, -1, modulus)
        delta = 3
    return -(1 + 2 * p * delta) * pow((2*q + 1) * lower, -1, modulus) % modulus


def _linear_telescope(p, m, name, divisor, precision, rng, euler_residue):
    modulus = p**precision
    if name == "two-thirds" or (name == "three-quarters" and precision == 3):
        if precision == 1:
            return 0, 0
        # Reflection gives two digits of the terminal term after removing p.
        unit_modulus = p**(precision - 1)
        binomial_unit = _reflected_binomial_unit(p, m, name, rng)
        term = p * (binomial_unit * pow(divisor, -m, unit_modulus) % unit_modulus)
        return (2*m + 1) * term % modulus, term

    if name == "full":
        binomial = p * pow(2 * p - 1, -1, modulus)
    elif name == "half":
        # At precision 4 the term is used only to compute the sum.
        binomial = (-1)**m * pow(4, p - 1, p**min(precision, 3))
    elif name == "quarter" and precision == 3:
        if euler_residue is None:
            euler_residue = quarter_euler_residue(p, assume_prime=True)
        binomial = _quarter_binomial_p3(p, euler_residue, rng)
    else:
        q = (p - 1) // 4
        binomial, _ = _quarter_binomial_and_fermat_quotient(p, rng)
        if name == "three-quarters":
            binomial = -p * pow((2*q + 1) * binomial, -1, p)
    term = binomial * pow(divisor, -m, modulus) % modulus
    return (2*m + 1) * term % modulus, term


def _weighted_pair(p, m, rank, valuation, precision, unit):
    unit_modulus = p**(precision - rank * valuation)
    scale = p**(rank * valuation)
    term = pow(unit, rank, unit_modulus)
    return scale * (pow(2*m + 1, rank, unit_modulus) * term % unit_modulus), scale * term


def _half_power_pair(p, half, rank, sum_precision, last_term_precision):
    # Morley gives rho_half = (-1)^half * 4^half modulo p³.
    # The telescope multiplies rho_half**rank by p**rank.
    sum_unit_precision = max(0, sum_precision - rank)
    unit_precision = max(sum_unit_precision, last_term_precision)
    if unit_precision == 0:
        return 0, 0
    modulus = p**unit_precision
    rho = (-1)**half * pow(4, half, modulus)
    term = pow(rho, rank, modulus)
    total = p**rank * (term % p**sum_unit_precision)
    return total, term % p**last_term_precision


def _power_pair(p, m, name, rank, precision, rng):
    if name in ("two-thirds", "three-quarters"):
        valuation = 1
    elif name == "half+3":
        valuation = 1
    else:
        valuation = ENDPOINTS[name].depth
    if precision <= rank * valuation:
        return 0, 0
    modulus = p**(precision - rank * valuation)
    if name in ("two-thirds", "three-quarters"):
        unit = _reflected_binomial_unit(p, m, name, rng) * pow(4, -m, modulus) % modulus
    elif name == "half+3":
        half = (p - 1) // 2
        numerator = (-1)**half * pow(4, half, modulus)
        denominator = p + 1
        for k in range(half + 2, m + 1):
            numerator *= 2*k - 1
            denominator *= 2*k
        unit = numerator * pow(denominator, -1, modulus)
    else:
        endpoint = ENDPOINTS[name]
        full = m + endpoint.offset
        ell = endpoint.multiple
        numerator = ell * (comb(2*ell, ell) // 2) * pow(4, -full, modulus)
        denominator = 2*full + 1
        for k in range(m + 1, full + 1):
            numerator *= 2*k
            denominator *= 2*k - 1
        unit = numerator * pow(denominator, -1, modulus)
    return _weighted_pair(p, m, rank, valuation, precision, unit)


def evaluate(p, family, cutoff, precision=None, *, sum_only=False, mixed_precision=False,
             assume_prime=False, rng=None, euler_residue=None):
    """Return (inclusive sum, unweighted last term), or just the sum.

    Use a named family/cutoff from PAIR_PRECISIONS. A regular query
    defaults to the registered complete-pair ceiling. The lower quarter
    defaults to precision 2 unless an Euler residue is supplied. At
    lower quarter precision 3, a supplied E_(p-3) modulo p is trusted.
    Without it the evaluator computes the correction in O(p) modular work.
    The linear Half
    routes accept precision 4 in sum-only mode. At weighted-power Half,
    sum_only=True or mixed_precision=True defaults to precision r+3.
    Mixed mode returns a HalfPowerResult with the last term at precision
    min(precision, 3). The two output modes are mutually exclusive.
    Primes below 2**64 are
    deterministically validated by default. Set assume_prime=True only
    for an independently validated prime. Fractional routes sample
    internally and accept an optional RNG with randrange().
    """
    _validate_prime(p, 3 if family == "eighth" else 5, assume_prime)
    try:
        pair_ceiling = PAIR_PRECISIONS[family][cutoff]
    except KeyError:
        raise ValueError("unsupported family/cutoff pair") from None
    half_power_ceiling = HALF_POWER_SUM_PRECISIONS.get(family) if cutoff == "half" else None
    if mixed_precision and (sum_only or half_power_ceiling is None):
        raise ValueError("mixed precision requires a weighted-power Half pair")
    ceiling = pair_ceiling
    if half_power_ceiling is not None and (sum_only or mixed_precision):
        ceiling = half_power_ceiling
    if precision is None:
        precision = 2 if cutoff == "quarter" and euler_residue is None else ceiling
    if sum_only and cutoff == "half" and family in ("quarter", "weighted-eighth"):
        ceiling = 4
    if type(precision) is not int or not 1 <= precision <= ceiling:
        raise ValueError(f"precision must be an integer from 1 to {ceiling}")
    if euler_residue is not None:
        if cutoff != "quarter" or precision != 3 or type(euler_residue) is not int:
            raise ValueError("an integer Euler residue is accepted only at lower quarter precision 3")
        euler_residue %= p
    m = _cutoff(p, family, cutoff)
    if rng is None and cutoff in ("quarter", "two-thirds", "three-quarters"):
        rng = SystemRandom()

    if family == "eighth":
        modulus = p**precision
        total, term = _eighth(p, m)
        total, term = total % modulus, term % modulus
    elif family in ("quarter", "weighted-eighth"):
        divisor = 4 if family == "quarter" else 8
        total, term = _linear_telescope(p, m, cutoff, divisor, precision, rng, euler_residue)
    else:
        rank = int(family.split("-")[1])
        if half_power_ceiling is not None:
            last_precision = 0 if sum_only else min(precision, pair_ceiling)
            total, term = _half_power_pair(p, m, rank, precision, last_precision)
            if mixed_precision:
                return HalfPowerResult(total, precision, term, last_precision)
        else:
            total, term = _power_pair(p, m, cutoff, rank, precision, rng)
    return total if sum_only else (total, term)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("p", type=int)
    parser.add_argument("family", choices=PAIR_PRECISIONS)
    parser.add_argument("cutoff")
    parser.add_argument("-e", "--precision", type=int)
    parser.add_argument("--euler-residue", type=int,
                        help="externally computed E_(p-3) modulo p for the lower quarter at p^3")
    output_mode = parser.add_mutually_exclusive_group()
    output_mode.add_argument("--sum-only", action="store_true")
    output_mode.add_argument("--mixed-precision", action="store_true",
                             help="report separate sum and last-term precisions at weighted-power Half")
    parser.add_argument("--assume-prime", action="store_true")
    args = parser.parse_args()
    try:
        result = evaluate(args.p, args.family, args.cutoff, args.precision,
                          sum_only=args.sum_only, mixed_precision=args.mixed_precision,
                          assume_prime=args.assume_prime, euler_residue=args.euler_residue)
    except ValueError as error:
        parser.error(str(error))
    if args.mixed_precision:
        output = asdict(result)
    else:
        output = {"sum": result} if args.sum_only else dict(zip(("sum", "last_term"), result))
    print(json.dumps(output))


if __name__ == "__main__":
    main()
