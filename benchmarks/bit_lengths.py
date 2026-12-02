"""Measure prepared exact endpoint queries. On Linux, run on one pinned CPU."""
import json
import platform
from pathlib import Path
from statistics import median, quantiles
from sys import path
from time import perf_counter_ns

path.insert(0, str(Path(__file__).resolve().parents[1] / "reference"))
from endpoint_shortcuts import evaluate

PRIMES = (1_000_000_007, 2**256 - 2**32 - 977)
QUERIES = (
    ("eighth", "half", 2, False),
    ("eighth", "full", 2, False),
    ("power-5", "half", 8, True),
    ("power-5", "full", 8, False),
)
WARMUPS = 20
ROUNDS = 301


def run(case):
    p, family, cutoff, e, mixed = case
    return evaluate(p, family, cutoff, e, mixed_precision=mixed, assume_prime=True)


def main():
    cases = [(p, *query) for p in PRIMES for query in QUERIES]
    exact = [run(q) for q in cases]
    for _ in range(WARMUPS):
        for q in cases:
            run(q)
    samples = [[] for _ in cases]
    for i in range(ROUNDS):
        for j in range(len(cases)):
            index = (i + j) % len(cases)
            start = perf_counter_ns()
            actual = run(cases[index])
            samples[index].append(perf_counter_ns() - start)
            assert actual == exact[index]
    rows = []
    for (p, family, cutoff, e, mixed), record, times in zip(cases, exact, samples):
        total, last = (record.sum, record.last_term) if mixed else record
        q1, _, q3 = quantiles(times, n=4, method="inclusive")
        rows.append(dict(p=str(p), bits=p.bit_length(), family=family, cutoff=cutoff,
                         e_sum=e, e_last=3 if mixed else e, sum=str(total), last=str(last),
                         median_us=median(times)/1000, q1_us=q1/1000, q3_us=q3/1000, trials_ns=times))
    print(json.dumps(dict(python=platform.python_version(), platform=platform.machine(),
                          warmups=WARMUPS, measured_trials=ROUNDS, results=rows), indent=2))


if __name__ == "__main__":
    main()

