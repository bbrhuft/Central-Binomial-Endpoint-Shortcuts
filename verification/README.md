# Numerical verification

Run the commands below from the repository root with Python 3.10 or later. Each check exits with a failure if an assertion fails. Use Python’s normal mode so its assertions are active.

| Command | What it checks |
| --- | --- |
| `python reference/verify.py` | Compares 1,484 complete endpoint pairs with direct summation. Checks 6,170 lower-precision projections, the Half outputs with different precisions, and 74 large-prime exact pairs. |
| `python verification/verify_quarter_lift.py` | Theorem 3.2 for all 609 eligible primes through 10,000 and separately for 2,946,901. It computes the binomial and Euler quantities independently. Add `--output quarter-check.json` to retain every row. |
| `python verification/verify_case_studies.py` | Recomputes the 53 signed Sun rows, four lower-quarter rows, and both Wolstenholme-prime Ramanujan rows in `records/independent-cases.json`. |
| `python verification/verify_workbench.py` | Checks the five included Workbench 2.4.0 journals. It uses direct eta factors, binomials and digit-by-digit root lifting for the three Kilbourn comparisons. It also checks the Bauer tail and the Vandiver fourth digits. |

To repeat the five jobs using the **current executable**, run the following in PowerShell. A Linux or macOS build can be passed as `--run ./workbench/workbench` instead. The verifier uses a temporary directory, leaving the published records intact.

```powershell
python verification/verify_workbench.py --run .\workbench\Central-Binomial-Workbench.exe
```

To run all 17 numbered literature setups against direct sums and independent right-hand sides, install SymPy and run

```powershell
python -m pip install sympy
python verification/verify_literature.py --binary .\workbench\Central-Binomial-Workbench.exe
```

This audit runs the current executable on each saved setup, including the Ramanujan calculation at $p=2{,}124{,}679$, and checks 1,392 prime rows. On Linux or macOS use `--binary ./workbench/workbench`.

## Inspect the evidence

- [Kilbourn residues by prime](records/kilbourn-exact.csv) gives the exact coefficient, sum, last term, ordinarity, root and discrepancy digits. The sum and last term use modulus $p^4$. Blank root fields identify the nonordinary prime. The three `kilbourn-*.jsonl` files record experiments 04, 11 and 12.
- [Vandiver journal](records/vandiver.jsonl) records the inclusive cutoffs and the two normalized residues modulo $p^4$. Their coefficients of $p^3$ are 67, 78 and 2,069,705. The difference is zero on each row.
- [Bauer journal](records/bauer-14.jsonl) records both truncations for 166 primes. The fifth digit of their difference vanishes at 5 and 53.
- [Mixed-class Sun fit](records/sun-mixed-fit.json) records the training and holdout sets, coefficients and completion state used in §9.1.

The five `.jsonl` journals open in the GUI using **Open results**. The executable and standalone page also ship with their own [test drivers](../workbench/source/verification/). The [Workbench guide](../workbench/README.md) documents the Go, Node.js and Chromium test commands.
