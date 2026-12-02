"""Independent checks of the fourth-digit theorem. Python 3.10+, standard library.

The Euler power sums, alternating reciprocals, direct binomial, and gamma
products are evaluated separately. No Workbench formula supplies the left side.
"""
import argparse
import json
from math import comb, isqrt
from pathlib import Path

from verify_case_studies import binomial_mod, is_prime, unit_root_two_squares


def quarter(p):
    q = (p - 1) // 4
    a, = [a for a in range(-isqrt(p), isqrt(p) + 1) if a % 4 == 1
          and isqrt(p - a*a)**2 == p - a*a]
    modulus = p**4
    root = unit_root_two_squares(a, p, 4)
    c = comb(2*q, q) % modulus if p <= 10000 else binomial_mod(2*q, q, modulus)
    geometric = (-1)**q * pow(2, 2*q, modulus)
    return c * pow(root * geometric, -1, modulus) % modulus, root


def euler_pair(p):
    modulus = p*p
    first = second = 0
    for j in range(p):
        x = 2*j + 1
        v = pow(x, p-3, modulus)
        w = ((v*x) % modulus)**2 % modulus  # x^(2p-4)
        if j & 1:
            first -= v
            second -= w
        else:
            first += v
            second += w
    return first % modulus, second % modulus


def alternating_squares(p):
    modulus = p*p
    numerator, denominator = 0, 1
    for j in range(p):
        x = 2*j + 1
        if x == p:
            continue
        d = x*x % modulus
        sign = -1 if j & 1 else 1
        numerator = (d*numerator + sign*denominator) % modulus
        denominator = d*denominator % modulus
    return numerator * pow(denominator, -1, modulus) % modulus


def row(p):
    value, _ = quarter(p)
    e1, e2 = euler_pair(p)
    k = (2*e1 - e2) % (p*p)
    alt = alternating_squares(p)
    predicted = 1 + p*p * (k*pow(4, -1, p*p) % (p*p))
    assert k == alt and value == predicted and (e1-e2) % p == 0, p
    return dict(p=p, Ep3_mod_p2=str(e1), E2p4_mod_p2=str(e2), K_mod_p2=str(k),
                alt_mod_p2=str(alt), N_mod_p4=str(value), predicted_mod_p4=str(predicted),
                coefficient_p3=(value-1)//p**3)


def check_gamma(p):
    modulus = p**4
    t = pow(4, -1, modulus)
    u = p*t % modulus
    def gamma(residue):
        n = residue % modulus or modulus
        acc = (-1)**(n % 2)
        for k in range(1, n):
            if k % p:
                acc = acc*k % modulus
        return acc
    def symmetric(x):
        return gamma(x+u)*gamma(x-u)*pow(gamma(x)**2,-1,modulus) % modulus
    normalized, root = quarter(p)
    assert gamma(t)**2 * pow(gamma(2*t),-1,modulus) % modulus == root
    assert symmetric(t) == normalized and symmetric(1-t)*normalized % modulus == 1
    count = (modulus+1)//2
    even_sum = sum(pow((4*j+1)**2,-1,p*p) for j in range(count) if (4*j+1) % p) % (p*p)
    assert pow(normalized,-2,modulus) == (1-p*p*even_sum) % modulus
    assert 2*even_sum % (p*p) == alternating_squares(p)
    return dict(p=p, N_mod_p4=normalized, R_mod_p4=root, reflected_half_sum_mod_p2=even_sum)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='write the exact check records as JSON')
    args = parser.parse_args()
    primes = [p for p in range(5,10001,4) if is_prime(p)]
    rows = [row(p) for p in primes + [2946901]]
    gamma_checks = [check_gamma(p) for p in (5,13,17,29)]
    counts = dict(through_4000=sum(p<=4000 for p in primes), additional_through_10000=sum(p>4000 for p in primes))
    print(counts, 'and p=2946901; gamma products verified at', [r['p'] for r in gamma_checks])
    for r in rows:
        if r['p'] in (5,13,149,241,2946901):
            print(r)
    if args.output:
        args.output.write_text(json.dumps(dict(counts=counts,gamma_checks=gamma_checks,rows=rows),indent=2)+'\n')


if __name__ == '__main__':
    main()
