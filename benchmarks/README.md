# Benchmarks

All paths in these commands start at the repository root. Machine, precision, timer boundary and dispersion matter when comparing results. See §§8.2–8.6 of the [paper](../paper/manuscript.pdf) for the protocols.

| Paper measurement | Observations and implementation |
| --- | --- |
| Matched endpoints and regular-series controls, §§8.2–8.3 | [Prepared Python and C++/NTL observations](data/matched-controls.jsonl). [Native Go observations](data/native-2.2.0.jsonl) came from Workbench 2.2.0. The independent Harvey/NTL control computes the terminal factorial product. |
| Singular series and browser comparisons, §§8.3–8.4 | [Ceiling-scale timings](data/native-segmented-timings.json) and [standalone browser data](data/standalone-2.2.1.json). The latter records Workbench 2.2.1. |
| 30-bit and 256-bit endpoints, §8.5 | [Python trials and exact outputs](data/bit-length-benchmarks.json). `bit_lengths.py` repeats the prepared single-prime evaluations. |
| Bounded eta products, §8.6 | [Workbench 2.4.0 observations](data/eta-2.4.0.json). Each cell uses two warm-ups and nine timed generations. Both clocks stop when the browser holds the full exact coefficient array. The connected timing includes loopback transport and decoding. |

Reconcile the archived endpoint, series and browser measurements and write the medians and quartiles to a new file. The individual observations retain the versions on which they were measured.

```sh
python benchmarks/check_and_summarize.py --output checked-summary.json
python benchmarks/bit_lengths.py > bit-lengths-new.json
```

Repeat the v2.4 coefficient benchmark with Python Playwright, Chromium and a host-native build. For Windows replace `./workbench/workbench` with `./workbench/Central-Binomial-Workbench.exe`.

```sh
python -m pip install playwright
python -m playwright install chromium
python benchmarks/eta_coefficients.py --binary ./workbench/workbench --output eta-new.json
```

The benchmark checks all retained coefficients independently by formal differentiation of the defining product. It accepts `--chromium PATH` for an installed Chromium executable.

To build the four C++ controls on Linux with a C++17 compiler, GMP and NTL already installed, supply the local NTL installation prefix. Repeating the product controls can take substantially longer than the endpoint shortcuts.

```sh
bash benchmarks/build_controls.sh ./controls-build /path/to/ntl-prefix
python benchmarks/matched.py ./controls-build matched-new.jsonl
```

The C++ drivers are in [controls/](controls/). The [upstream source record](controls/upstream/SOURCE_PROVENANCE.json) lists the original URLs and checksums for the interval-product implementation, alongside its [license](controls/upstream/COPYING.txt). The `matched.py` driver checks both outputs against the reference evaluator. The original C++ build used GCC 14.2.0, NTL 11.6 and GMP 6.3.
