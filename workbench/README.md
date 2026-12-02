# Central-Binomial Endpoint Workbench 2.4.0

## Start on Windows 11 x64

1. Extract the entire ZIP into its own folder.
2. Double-click **Central-Binomial-Workbench.exe**. It opens the Workbench in your default browser. If the tab does not open, copy the local address printed in the console.
3. Keep the console open while you work. Close it or press Ctrl+C when finished.

Keep the supplied HTML beside the executable. It also opens directly as a standalone offline application. The executable is unsigned and uses a local service bound to 127.0.0.1. Running it requires neither Go nor an installation.

## Modular forms in 2.4.0

Open **Modular forms**. The first example is the weight-4 level-8 form in Kilbourn’s theorem. The tab generates the Fourier expansion once, initially through the inclusive exponent B = 500. The other built-in form is Ramanujan’s weight-12 Delta. Each preset has a published identification. [Level 8, LMFDB 8.4.a.a](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/8/4/a/a/) · [Delta, LMFDB 1.12.a.a](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/1/12/a/a/) · [Kilbourn (2006), Theorem 1](https://doi.org/10.4064/aa123-4-3)

1. Select the level-8 form, p = 5 and precision p⁴. The preview starts with $q-4q^3-2q^5+24q^7-11q^9-44q^{11}$. The inspector shows $a_5=-2$, the polynomial $X^2+2X+125$, and the ordinary root 373 modulo 625. Its base-5 digits, starting at the units place, are 3, 4, 4, 2.
2. Select **Open Kilbourn’s comparison experiment** for the full setup. **Run experiment** compares the truncated sum with the unit root modulo p⁴. At p = 5 the sum is 123, the root is 373 and the discrepancy first appears in the coefficient of p³. Kilbourn’s published congruence with the Fourier coefficient is modulo p³.
3. For an existing Workbench experiment use **Compare with aₚ** or **Compare with αₚ**. These buttons place `ap` or `mfroot` on the right. The current prime list and precision carry over. Check **Use this prime and precision for evaluation A** to transfer the inspector values instead. The receiving endpoint must support the requested precision.
4. **Save setup** preserves the attached definition and coefficient source. Generated setups can be replayed offline or with `-run`. The generating recipe determines the coefficients on replay. Supplied setups keep the signed integer table. JSON, CSV and LaTeX identify the source. Used `mfroot` values in result exports have a recorded working precision, which can exceed the common precision of the comparison. **Export Sage check** includes an independent finite-product check for a generated coefficient and verifies the root polynomial and branch when used.

### Exact coefficient generation

For integer multipliers $d$ and nonnegative integer exponents $r_d$, the tab forms

$$f(\tau)=\prod_d\eta(d\tau)^{r_d}
=q^{s}\prod_d\prod_{n\ge1}(1-q^{dn})^{r_d},
\qquad s=\frac1{24}\sum_d d\,r_d,\quad q=e^{2\pi i\tau}.$$

The formal expansion includes exactly those exponents at most B. Fractional exponents are displayed as reduced fractions. For integral exponents below the leading term the coefficient is zero. A requested prime above the generated bound needs a larger bound or a supplied coefficient. **Prime indices** and **Export coefficient CSV** produce a `p,ap` table. **All coefficients** uses `n,an`. Up to 12 input factors, multipliers from 1 through 1,000,000 and total exponent at most 48 are supported. Negative eta exponents would require reciprocal series. For a custom product, the launcher treats coefficients as formal unless the user supplies a normalized eigenform identification and source. Weight and leading exponent are checked against the factors. These checks alone do not prove an eigenform identification.

The generator multiplies truncated sparse series using Euler’s pentagonal identity for the Euler product and Jacobi’s triangular-number identity for its cube. All coefficients are signed integers in JavaScript `BigInt` or Go `math/big.Int`. For fixed factors, the straightforward sparse convolutions cost $O(B^{3/2})$ integer arithmetic operations and $O(B)$ coefficient slots. The logarithmic-in-p claim for selected endpoint shortcuts does not describe coefficient generation. [NIST DLMF §27.14](https://dlmf.nist.gov/27.14)

| Inclusive generation bound | Standalone HTML | Native engine |
| --- | ---: | ---: |
| Initial setting | 500 | 500 |
| Largest accepted B | 10,000 | 40,000 |

### Ordinary unit root

For a normalized eigenform of integral weight $k\ge2$ and level $N$, at a prime $p\nmid N$ with $p\nmid a_p$, the unit root is the unique lift of $a_p\bmod p$ solving

$$\alpha_p^2-a_p\alpha_p+\varepsilon(p)p^{k-1}=0,\qquad
\alpha_p\equiv a_p\pmod p.$$

The polynomial derivative at the starting residue is $a_p\bmod p$, a unit. Newton–Hensel lifting doubles the available precision, with at most three updates through p⁸. Both engines verify the polynomial and the branch at the requested precision. The tab distinguishes level primes, nonordinary primes and missing coefficients. `R` in earlier comparisons retains its Gaussian unit-root definition.

The standalone inspector uses JavaScript integer arithmetic. The connected inspector and headless executable use the native Go root routine. An interactive Workbench comparison evaluates the expression in JavaScript using the same generating definition and a cached coefficient table. Native hypergeometric sums continue to use the compiled evaluator.

The coefficient domain in this release is the rational integers. Characters are trivial or quadratic Kronecker characters supplied by their fundamental discriminant $D$, with $|D|\le10^6$, conductor dividing the level, and the same parity as the weight. Imported coefficients can be entered directly or read from a `p,ap` CSV, independently of B. Inputs at or above 2⁶⁴ in the inspector require the existing external primality confirmation. Headless sweeps retain the bounds in the batch section.

### Verification and representative timings

The standalone and native inspectors agreed at all 93 ordinary primes in the level-8 sample through 499 at every exponent from 1 to 8, giving 744 matching residues. A separate digit-by-digit lift and direct eta-factor multiplication are included in the verification suite. Experiments **04**, **11** and **12** reproduced the earlier release at all 94, 93 and 93 primes respectively, including each side’s exact comparison residue. Experiment 04 agreed throughout at p³. The two p⁴ experiments each had one agreement and 92 discrepancies. The updated experiment 12 evaluates `mfroot` directly. On this sample it agrees modulo p⁴ with the former expression `ap-p^3/ap`.

The following median generation times were measured on a virtualized Linux x86-64 host identifying as AMD EPYC 9V45. Each entry uses one warmup followed by three measurements. Standalone time includes JavaScript generation and cooperative yields. Native time includes a loopback HTTP request, Go generation, transfer and decoding the exact coefficient array. Both omit DOM rendering, startup, prime selection and subsequent unit-root calculations. These timings describe this host.

| Product | Standalone B = 10,000 | Native B = 10,000 | Native B = 40,000 |
| --- | ---: | ---: | ---: |
| Level-8 form | 17 ms | 15 ms | 91 ms |
| Delta | 185 ms | 136 ms | 1.09 s |
| η(τ)⁴⁸ | 445 ms | 339 ms | 2.66 s |

To reproduce the new arithmetic tests run `node source/verification/check-modular.cjs` and the Go test suite. With Python Playwright, Chromium and a host-native executable, `python source/verification/check-modular-browser.py` exercises both GUI paths. Set `WORKBENCH_TEST_BINARY` to the executable and optionally `WORKBENCH_TEST_CHROMIUM` to a Chromium installation. `python source/verification/bench-modular.py` uses the same environment variables to repeat the timings.

## Research workflows from 2.3.0

This general release includes the two-digit Euler and Bernoulli references from the lift-study companion. The three experiments below are available on the **Experiments** tab and as JSON files in the **experiments** folder. That folder also contains the original numbered 01–17 literature collection. Open any numbered file with **Open setup**. Experiment 14 includes its fifth-digit analysis settings.

| Experiment | What to inspect |
| --- | --- |
| **Vandiver primes: the two Euler lifts at the lower quarter** | Run it from the executable. The table shows inclusive cutoffs 37, 60 and 736,725. The coefficients of p³ in the normalized left residue Nₚ are 67, 78 and 2,069,705. Both sides agree modulo p⁴ for the three primes. Adding the p³ coefficient of Left − Right gives zero on every row. |
| **Which Euler sign occurs in Sun’s Half sum?** | Run `5..257` with **All**. In **Analysis**, choose **Check training columns**, then **Find relations**. The two sign columns are distinguishable. At height 4 the unique verified relation is `(S−chi)/p² ≡ leg(-2,p)*E/4 (mod p)`. With the `1 mod 4` filter the two columns coincide on all 18 training primes. |
| **Extra vanishing in the Bauer Full-minus-Half tail** (experiment 14) | Run `5..997` and open **Analysis**. At threshold 5, two of 166 primes reach an extra digit, namely 5 and 53. The independent uniform-digit model gives a mean of 1.36475 and an upper-tail probability of 39.98%. |

**Save setup / Open setup.** A setup saves the editable fit basis, height bound, removed power j, basis-generation choices, extra-vanishing threshold, prime-class view, result columns and digit display. Earlier version-1 JSON files still open. Earlier setups without these settings get defaults based on their formula. A new setup clears the preceding result table. **Open results** restores the completed rows and saved analysis choices for further inspection. A saved fit also remains available as its own JSON export.

**Result columns.** Open the result-column selector below the run controls. Add either inclusive cutoff, the common precision, the agreement exponent, the discrepancy valuation, or the coefficient of a chosen power of p in Left, Right or Left − Right. For common exponent e, the last available coefficient is that of p^(e−1). Digits use the unsigned residue after each side's normalization, reduced to the common precision. “Insufficient precision” records that the selected coefficient is unknown. A dash indicates a quantity with no result on that row. The CSV includes the selected fields, and the result JSON stores their definitions alongside the exact integers.

**Basis builder.** Open **Analysis → Build a basis from invariants**. Select invariants and Legendre factors, choose a maximum product weight, tick the products of interest, then choose **Use selected products**. Enter up to four additional invariants as `weight: expression`, one per line. Weights from 1 to 4 control which products the builder offers. The fitter accepts up to eight final expressions. It compares columns on the actual usable training primes, with all entries reduced modulo that row’s prime. Identical columns trigger a warning before lattice enumeration. The largest usable primes are held out. Pairwise-distinct columns can still satisfy other linear dependencies.

**Chance and valuations.** For a chosen threshold t, the cohort includes distinct primes with known common precision ≥ t and valuation ≥ t−1. A hit reaches t. The probability model assigns 1/p to the next digit vanishing and assumes independence across primes. The software computes the upper tail of the Poisson–binomial distribution by recurrence. Very small tails receive an explicit mathematical upper bound. Hits-only journals and unfinished sweeps show counts without full-sample probabilities. The plot marks exact valuations with solid circles and lower bounds with open triangles. A class selection applies to the probability and plot. The Workbench prime filter determines the sample for a run or fit.

**Two-digit invariants.** `Euler2(p-3)`, `Euler2(2*p-4)` and `Bernoulli2(p-3)` return residues modulo p² for 5 ≤ p ≤ 10⁷. The ordinary `E` supplies one digit modulo p. Two-digit references evaluate finite power sums and can dominate total time. The native time in an interactive row covers the native calculation. JavaScript comparison and invariant time is outside that measurement.

**LaTeX export.** After a run, select **Export LaTeX** beneath the table. The document records the summand, inclusive cutoff, normalized expressions, per-prime residues, precision, valuation bounds, sample coverage, methods, primality checks and bibliographic sources. It includes a completed fit when available. Run `pdflatex workbench-statement`, `bibtex workbench-statement`, then `pdflatex workbench-statement` twice, or use `latexmk -pdf workbench-statement.tex`. The first LaTeX pass creates the bibliography from BibTeX embedded in the exported file. The Open results and Export JSON controls preserve the exact data for reuse.

## Glossary

| Term | Definition |
| --- | --- |
| Inclusive cutoff m | The sum runs over k = 0, 1, …, m and contains m+1 terms. |
| Half | m = (p−1)/2. The Half sum has (p+1)/2 terms. |
| Full or fractional cutoff 1/1 | m = p−1. The sum runs over k = 0, 1, …, p−1 and contains p terms. |
| E | The ordinary Euler number E_(p−3) reduced modulo p. The convention is E₀ = 1, E₂ = −1, E₄ = 5, from the exponential generating function 1/cosh(t). The Legendre sign is a separate factor. |
| χ, entered as chi | The Legendre symbol (2/p). Sun’s correction uses (−2/p), entered as leg(-2,p). |

## Fit a known correction as a control

Open **Experiments**, load **Recover Sun’s third digit**, and run it. The comparison uses the unweighted Half series modulo p³ against χ. Open **Analysis**, keep j = 2 and the basis on the form, and choose **Find relations**. After the identical columns are flagged, choose **Fit with coincident columns** to inspect the ambiguity. The result should contain leg(-2,p)·E/4. The starting sample uses p ≡ 1 mod 4, with 18 training primes and seven larger holdout primes.

Sun’s formula for every prime p ≥ 5 is S ≡ (2/p) + p²·(−2/p)·E/4 modulo p³. The two Legendre symbols coincide when p ≡ 1 mod 4, which explains the original fit. Go back to Workbench, enter **chi+p^2*leg(-2,p)*E/4** as the right expression, and rerun. Set the prime filter to **All** to check both classes. [Sun (2011), Theorem 1.2, Eq. (1.6)](https://arxiv.org/abs/1001.4453)

For a sign check at p = 7, χ = 1, (−2/p) = −1, and E₄ = 5. The Half sum is 197 modulo 343, giving (S − 1)/7² ≡ 4 modulo 7.

The fit accepts up to eight basis expressions. Each training prime gives one modular equation in the numerators and their positive common denominator. Modular elimination combines these constraints in an integer lattice via CRT, and exact LLL reduction finds short vectors. The height bound covers the absolute numerators and the denominator. Set it to at least 144 if you want to test denominators up to 144.

Candidates are checked against every training prime and every held-out prime, including the requirement that the denominator be a unit. The export records the basis, height, samples, number of primes used for the lattice, and whether the search finished. Dense or dependent bases can reach the short-vector search budget. The app marks these results as incomplete. Holdout agreement is evidence for an identity on the tested primes. [Lenstra, Lenstra & Lovász (1982)](https://doi.org/10.1007/BF01457454)

Use **Valuation by residue class** to see how agreement varies across the tested prime classes, including precision limits on valuations.

## Define a hypergeometric query

Select **Hypergeometric series** as the summand for either evaluation. Enter rational parameter lists α and β, an exact rational z, and polynomial coefficients in ascending degree. A blank list is empty. The term is zᵏ·∏(αᵢ)ₖ/(k!·∏(βⱼ)ₖ). The sum includes the polynomial multiplier P(k), and the last-term output omits P(m). Use an integer cutoff or a fraction of p−1, rounded down. Use `1/1` for m = p−1, summing over k = 0, 1, …, p−1. This includes p terms.

| Series | Upper parameters | Lower parameters | z | Weight |
| --- | --- | --- | --- | --- |
| C(2k,k)/8ᵏ | `1/2` | blank | `1/2` | `1` |
| C(2k,k)²/16ᵏ | `1/2,1/2` | `1` | `1` | `1` |
| C(2k,k)³/64ᵏ | `1/2,1/2,1/2` | `1,1` | `1` | `1` |
| C(2k,k)C(3k,k)C(6k,3k)/1728ᵏ | `1/6,1/2,5/6` | `1,1` | `1` | `1` |
| A multiplier 1 + 6k | use your series | use your series | use your series | `1,6` |

Input denominators must be units at p. Each term must be p-integral. The valuation-tracking route handles denominator factors divisible by p if the terms stay p-integral. An exact zero in a lower Pochhammer factor within the truncation is an error. Simplify exact cancellations between upper and lower parameters before entering the series if necessary.

The curated endpoint shortcuts retain their logarithmic modular operation counts at fixed precision when the needed inputs are available. The general native evaluator uses an adaptation of Bostan–Gaudry–Schost polynomial block products on unit-denominator recurrences. It also uses block products for large factorial references. The implementation uses Go big integers and packed polynomial multiplication. Performance depends on cutoff, degree, precision, and operand size. For isolated singular steps the native engine splits the products at both numerator and denominator roots. It carries the unit part modulo pᵉ independently of the valuation, including when a term is temporarily zero to the requested precision. [Bostan, Gaudry & Schost (2007)](https://doi.org/10.1137/S0097539704443793)

| Native route | Input ceiling |
| --- | --- |
| Hypergeometric series | p ≤ 10¹², m ≤ 250,000,000, p through p⁸ |
| Hypergeometric series with singular steps | Same main cutoff for up to 256 singular step indices, including numerator roots. Denser cases use direct valuation tracking for m ≤ 100,000. |
| Rare Euler residues | p ≤ 10⁹, both odd prime classes |
| Lower-quarter fourth digit | p ≤ 10⁹, p ≡ 1 mod 4 |
| Next Wolstenholme digit | p ≤ 1.1 × 10⁹ |
| Sun’s Half fourth digit | p ≤ 5 × 10⁸, both odd prime classes |

The standalone HTML uses direct hypergeometric recurrences for m ≤ 10,000. These are input bounds. Very large jobs can take substantial time and memory. The native backend partitions prime batches across workers. The browser accepts up to 250,000 integers per inclusive range and 25,000 prime entries per run.

## Prime limits and timing

The experiment panel shows both prime limits and the active mode. For **Rare Euler residues**, open the HTML directly for the standalone limit p ≤ 10⁷. Launch the matching Windows executable and use the tab it opens for the native limit p ≤ 10⁹. The standalone limits for the lower-quarter and Sun fourth-digit presets are p ≤ 10⁸ and p ≤ 5 × 10⁶, respectively.

The **Compute missing Euler residues** checkbox in a lower-quarter p³ query uses the browser recurrence up to p = 10⁷ in either mode. For a larger eligible prime, compute E with **Rare Euler residues** in the native app and enter the result as a supplied correction.

The Euler-zero condition is defined for all primes p ≥ 5. Rare Euler residues uses Lehmer’s congruence H^(2) at floor(p/4) ≡ 4·(−1/p)·E modulo p and removes the Legendre sign. Select **All** to test both classes. Set K = 0 to report Euler zeros as hits. The exact lower-quarter lift needs (p−1)/4 to be an integer, so it remains restricted to p ≡ 1 mod 4. [Lehmer (1938), Eq. (20)](https://doi.org/10.2307/1968791)

The ms column can display thousandths of a millisecond when the timer supports them. A browser reading of zero at a 1 ms clock step is displayed as **<1**. A coarser clock can give a larger bound. Browser-only timings cover the evaluation and any requested comparison or reference after the browser’s prime check. Native timings cover computation in the executable, including its prime check and excluding browser processing and transport. Exact residue fields are independent of timing precision. CSV uses the displayed timing and its source. JSON carries the measured value, source, and browser clock step when available.

## Run or resume a headless sweep

Use **Save setup** for a comparison against an expression, evaluation B, or a direct reference. Headless runs also accept single evaluations and research presets. The executable shares the browser’s expression evaluator and uses the compiled series engine for hypergeometric queries. The input limits for individual routes, independent references, and supplied invariants apply in both interfaces. The interactive **Spot-check** checkbox is specific to browser runs.

The setup JSON’s `primes` field can contain intervals beyond the interactive range length, such as `5..1000000`. Run these PowerShell commands from the extracted folder.

```powershell
.\Central-Binomial-Workbench.exe -run .\endpoint-experiment.json -output .\sweep.jsonl
.\Central-Binomial-Workbench.exe -run .\endpoint-experiment.json -output .\counterexamples.jsonl -hits-only
.\Central-Binomial-Workbench.exe -run .\endpoint-experiment.json -output .\valuation3.jsonl -hits-only -min-valuation 3
```

For custom comparisons, `-hits-only` retains disagreements and calculation errors. Adding `-min-valuation 3` selects rows with vₚ(Left − Right) ≥ 3 at sufficient common precision, plus calculation errors. A difference of zero modulo p³ establishes a lower bound of 3 and qualifies. Rows known only modulo p² cannot qualify for that threshold. For research presets, `-hits-only` retains the preset’s own hits and calculation errors.

Append `-resume` after Ctrl+C to continue with the same setup, output, version, and selection flags. The program commits each finished interval and checks the setup hash before resuming. Use `-workers 4` to control CPU parallelism. Each checkpoint records the number of primes evaluated and, for comparisons, the number testable at the requested precision.

Use **Open results** to inspect a browser JSON export or a native JSONL journal of at most 25,000 stored rows and 64 MB. A hits-only journal describes its stored hits. The full-sample counts remain in the journal even when ordinary rows are omitted.

## Audit and reproduce

**Spot-check** tests up to eight Evaluation A results against independent direct summation. It accepts m ≤ 200 for exact rational series and m ≤ 2,000 for curated sums. **Export Sage check** emits assertions for the selected raw residues. Run the generated script with `sage -python workbench-verify-149.py`, substituting your exported filename. Direct Sage checks for very large cutoffs may take substantial time. JSON exports contain the exact setup, engine version, completion state, row-level method and primality verdict, and analysis settings and fit when available. Digits are displayed units first and zero differences give lower bounds on the valuation.

The following measurements and large controls were recorded for the 2.2 engine on Linux.

- A custom comparison for the mixed-precision weighted Half identity completed across 78,496 primes in `5..1000000` with no disagreements. The 6.74-second wall time includes interruption and resumption. It measures this shortcut-based workload at four workers.
- The eight-term Fermat quotient fixture in the source recovered a rational coefficient vector with common denominator 144 and passed all 21 held-out primes. Changing a held-out value rejected the candidate.
- A hypergeometric truncation at p = 400,000,009 and m = 250,000,000 crossed two singular steps. Both residues modulo p⁴ agreed with the independent closed form. The native calculation took about 1.6 seconds.
- Both prime classes passed an independent Euler-number check for all primes 5 ≤ p ≤ 109. The native search also reproduced seven Euler zeros below 10⁹ at p = 149, 241, 2,946,901, 16,467,631, 17,613,227, 327,784,727, and 426,369,739.

Headless prime sweeps evaluate primes individually in parallel. Shared accumulating remainder trees are a separate algorithm for workloads that admit a common product. [Costa, Gerbicz & Harvey (2014)](https://doi.org/10.1090/S0025-5718-2014-02800-7)

The 2.3.0 release checks exercised the standalone HTML and the browser connected to the native service on Linux. They covered opening older setups, saving and reopening modified settings, native comparisons for all three split Vandiver primes, the Sun sign fits and the 166-prime Bauer sweep. The LaTeX exports from these three runs compiled with BibTeX. The supplied Windows binary was cross-compiled for x64.

## Rebuild

With Go 1.26 or newer installed, open PowerShell in the extracted folder. The source includes the vendored dependencies for the headless JavaScript evaluator.

```powershell
Set-Location source
go test -mod=vendor -buildvcs=false ./...
go build -mod=vendor -buildvcs=false -trimpath -o ..\Central-Binomial-Workbench.exe .
```

To regenerate the standalone HTML and the embedded headless evaluator with Python 3, run this from the extracted folder before building.

```powershell
python .\source\web\build.py .\Central-Binomial-Endpoint-Workbench-Extended.html .\source\compare_engine.js
```

To reproduce the relation-fitting checks with Node.js, run `node .\source\verification\check-relations.cjs` from the extracted folder.

The same source builds on Linux or macOS with the Go toolchain. From the extracted folder, run the following commands.

```sh
python3 source/web/build.py
(cd source && go test -mod=vendor ./... && go build -mod=vendor -trimpath -o ../workbench .)
./workbench -no-browser
```

The arithmetic and analysis checks use Node.js 20 or newer. Run `node source/verification/check-analysis.cjs` and `node source/verification/check-relations.cjs`. For the browser integration check, install Python Playwright and its Chromium browser, set `WORKBENCH_TEST_BINARY` to a host-native executable, and run `python source/verification/check-browser.py`. The test also accepts `WORKBENCH_TEST_CHROMIUM` for an existing Chromium executable.
