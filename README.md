# Central-Binomial Endpoint Shortcuts

**Workbench 2.4.0 · Manuscript revision R4 · 2 December 2026**

The **Central-Binomial Endpoint Workbench** computes exact residues of truncated central-binomial and hypergeometric sums modulo prime powers $p^e$. It then tests a proposed congruence one $p$-adic digit at a time. It is built for experimental number theory: supercongruences, truncated hypergeometric series, congruences involving Euler and Bernoulli numbers, and comparisons with the coefficients of modular forms.

Every query returns two exact outputs for an inclusive cutoff $m$: the sum $S=\sum_{k=0}^{m}P(k)u_k$ and the last term $T=u_m$. The precision of each is recorded separately. The Workbench reports exactly which digits a published theorem predicts and which digit is the first one still left to measure.

The Workbench runs on Windows 11 as a double-click application, or anywhere as a single offline HTML page. This repository also contains a standard-library Python reference implementation, independent verification scripts, benchmark controls, and the accompanying [paper](paper/manuscript.pdf).

## The selling point: O(log p) modular arithmetic

A truncated sum that runs to $m=p-1$ has $p$ terms. Direct summation needs $O(p)$ modular operations. The best general methods, such as Bostan–Gaudry–Schost polynomial-matrix products and Harvey's interval products, need roughly $\sqrt{p}$, up to logarithmic factors. **At its named endpoints, the Workbench needs only $O(\log p)$ modular operations at fixed precision.**

Two ingredients make this possible. Write $\rho_k=\binom{2k}{k}/4^k$.

1. **An exact telescope removes the summation.** For every $m\ge0$ and $r\ge1$,

   $$\sum_{k=0}^{m}\bigl((2k+1)^r-(2k)^r\bigr)\rho_k^{\,r}=(2m+1)^r\rho_m^{\,r}.$$

   The sum is a known multiple of its last term, and the factor $(2m+1)^r$ can contribute extra powers of $p$.

2. **A classical congruence supplies the last term.** At Half, $m=h=(p-1)/2$ with $p\ge5$, Morley's congruence gives $\rho_h\equiv(-1)^h4^h\pmod{p^3}$, and $2h+1=p$. Hence $S=p^rT$ exactly, and one modular exponentiation determines the sum modulo $p^{r+3}$.

Other endpoints use the congruences of Wolstenholme (Full, $m=p-1$), Jacobsthal–Ljunggren (prime-power depths $\ell p^d-1$), Chowla–Dwork–Evans and Cosgrave–Dilcher (the lower quarter), Yeung (two-thirds) and Z.-W. Sun (the $8^{-k}$ family). Table 1 of the paper lists every endpoint with its prime condition and precision.

### What this means in practice

At $p=1{,}000{,}000{,}007$ the shortcuts return exact pairs in microseconds. The control column computes the same residues from interval products, using Harvey's NTL kernel from SageMath, without relying on any congruence. Medians of 15 queries on one pinned CPU (paper, Table 3):

| Summand | Cutoff | Precision | Shortcut, Python | Shortcut, C++/NTL | Interval-product control |
| --- | --- | :---: | ---: | ---: | ---: |
| $\binom{2k}{k}/8^k$ | Half | $p^2$ | 1.87 µs | 0.24 µs | 151 ms |
| $\binom{2k}{k}/8^k$ | Full | $p^2$ | 7.09 µs | 5.94 µs | 244 ms |
| $\rho_k$ | Full | $p^4$ | 3.89 µs | 1.03 µs | 192 ms |
| $(1-2k)\binom{2k}{k}/8^k$ | Full | $p^4$ | 3.97 µs | 1.02 µs | 191 ms |
| $W_5(k)\rho_k^5$ | Full | $p^8$ | 4.19 µs | 1.21 µs | 194 ms |
| $W_5(k)\rho_k^5$ | $h+3$ | $p^8$ | 4.52 µs | 1.26 µs | 153 ms |

Here $W_5(k)=(2k+1)^5-(2k)^5$.

The difference becomes decisive at cryptographic sizes. For the 256-bit prime $p=2^{256}-2^{32}-977$, the Full sum below has about $1.16\times10^{77}$ terms, far beyond any summation or $\sqrt{p}$ method. The shortcut returns both residues modulo $p^8$, each a 617-digit integer, in well under a millisecond (paper, Table 6):

```sh
python reference/endpoint_shortcuts.py 115792089237316195423570985008687907853269984665640564039457584007908834671663 power-5 full -e 8 --assume-prime
```

This prime is the field prime of the secp256k1 curve. Inputs at or above $2^{64}$ need `--assume-prime`, which confirms that primality has been certified externally.

**Scope of the claim.** The $O(\log p)$ count applies to the curated endpoints at fixed precision, given the required invariants. For example, the lower quarter at $p^3$ needs $E_{p-3}\bmod p$. Unless that residue is supplied, preparing it has its own cost, which is $O(p)$ in the Python reference. The count is in modular operations, so the cost in bit operations still grows faster than $\log p$. A new weight, denominator or cutoff is handled by the general engine described below, whose cost on a regular interval grows roughly like the square root of its length.

## What the Workbench does

- **Evaluate.** It computes $S$ and $T$ modulo $p^e$ for any inclusive cutoff. Curated endpoints use the shortcuts. Any rational hypergeometric term $z^k\prod_i(\alpha_i)_k/\bigl(k!\prod_j(\beta_j)_k\bigr)$ with a polynomial weight uses a compiled Bostan–Gaudry–Schost block-product engine. The native limits are $p\le10^{12}$, $m\le2.5\times10^8$, up to $p^8$. The engine tracks the $p$-adic valuation through singular steps, even when a term temporarily vanishes modulo $p^e$.
- **Compare.** It tests Left $\equiv$ Right with an expression language. The language includes Legendre symbols, Fermat and Lucas quotients, harmonic sums, and one- or two-digit Euler and Bernoulli numbers. It also includes the Gaussian unit root and modular-form coefficients. Precision propagates conservatively, and the result is the valuation of the discrepancy and its first differing digit.
- **Discover.** It fits a modular relation for the next digit by lattice reduction (CRT lattice, exact LLL, Fincke–Pohst enumeration) and checks it on held-out primes. It flags basis columns that the sample cannot distinguish. It estimates the probability of extra vanishing under a uniform-digit model.
- **Modular forms.** It generates exact eta-product Fourier coefficients and ordinary Hecke unit roots, so a sum can be compared with either $a_p(f)$ or $\alpha_p(f)$.
- **Sweep and record.** The same saved JSON setup runs interactively or as a resumable, parallel headless sweep. Results export to JSON, CSV, LaTeX and Sage verification scripts.

Nineteen ready-made [experiment setups](workbench/experiments/) test published theorems and conjectures, including those of Sun, Guillera–Zudilin, Ramanujan, Kilbourn and Bauer.

## Worked example: the three Vandiver primes below 10¹¹

A **Vandiver prime** is a prime $p$ that divides the Euler number $E_{p-3}$, defined by $1/\cosh z=\sum E_jz^j/j!$. Exactly eight exist below $10^{11}$ (Booker et al., 2022). Three of them are congruent to 1 modulo 4: **149, 241 and 2,946,901**.

For $p=4q+1=A^2+B^2$ with $A\equiv1\pmod4$, Cosgrave and Dilcher (2010) determined $\binom{2q}{q}$ modulo $p^3$. Their $p^2$ correction contains $E_{p-3}$, which vanishes at a Vandiver prime. The paper removes the two elementary factors so that this vanishing becomes a zero digit. Let $R$ be the $p$-adic root of $X^2-2AX+p$ with $R\equiv2A\pmod p$, and let $G=\left(\tfrac{2}{p}\right)2^{(p-1)/2}$. The paper proves (Theorem 3.2)

$$N_p=\frac{\binom{2q}{q}}{RG}\equiv1+\frac{p^2}{4}K_p\pmod{p^4},\qquad K_p=2E_{p-3}-E_{2p-4}.$$

At a Vandiver prime $p$ divides $K_p$, so the first unsettled digit of $N_p$ is the coefficient of $p^3$, namely $(K_p/p)/4\bmod p$. The prime 13 is included as a control.

| $p$ | $E_{p-3}\bmod p$ | $K_p\bmod p^2$ | $N_p\bmod p^4$ | Digit of $p^2$ | Digit of $p^3$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 13 | 10 | 36 | 1,522 | 9 | 0 |
| 149 | 0 | 17,731 | 221,632,584 | 0 | 67 |
| 241 | 0 | 17,111 | 1,091,806,639 | 0 | 78 |
| 2,946,901 | 0 | 7,028,411,929,218 | 52,966,964,832,167,402,233,213,206 | 0 | 2,069,705 |

The nonzero fourth digits show that $N_p\not\equiv1\pmod{p^4}$ at all three primes. Each is explained exactly by the Euler combination $K_p$.

### Run it in the Workbench

1. Start `workbench/Central-Binomial-Workbench.exe`. The native engine is needed for $p=2{,}946{,}901$, because the cutoff exceeds the standalone page's series limit.
2. Open **Experiments**, choose **Vandiver primes: the two Euler lifts at the lower quarter**, and select **Run experiment**.

The setup evaluates $T=\rho_q$ with the general hypergeometric engine, independently of any endpoint shortcut. It then compares $T/(\chi R)$ with `1+p^2*(2*Euler2(p-3)-Euler2(2*p-4))/4`. The table shows inclusive cutoffs 37, 60 and 736,725, coefficients of $p^3$ equal to 67, 78 and 2,069,705, and agreement modulo $p^4$ on every row.

To run the same setup headless from the `workbench` folder:

```powershell
.\Central-Binomial-Workbench.exe -run .\experiments\vandiver-quarter-theorem-3-2.json -output .\vandiver.jsonl
```

The published journal is [verification/records/vandiver.jsonl](verification/records/vandiver.jsonl). Its largest row took 31 seconds, almost all of it spent on the two-digit Euler references, which are power sums of length $p$.

### The same endpoint in O(log p)

Since $E_{p-3}\equiv0$ is known at these primes, the Cosgrave–Dilcher route gives the lower-quarter pair modulo $p^3$ directly:

```sh
python reference/endpoint_shortcuts.py 2946901 quarter quarter -e 3 --euler-residue 0
```

```json
{"sum": 18564080121794235295, "last_term": 23484981449462021458}
```

These are exactly the general engine's 736,726-term sum and last term, reduced modulo $p^3$. Given $K_p\bmod p^2$, Theorem 3.2 is itself an $O(\log p)$ endpoint formula for the next digit: $\rho_q\equiv\left(\tfrac{2}{p}\right)R\,(1+p^2K_p/4)\pmod{p^4}$ and $S=(2q+1)\rho_q$. This reproduces the journal's residues modulo $p^4$. Computing $K_p\bmod p^2$ efficiently at a single very large prime is an open research question (paper, §10).

For an independent check of the theorem at all 609 split primes through 10,000 and at 2,946,901, run `python verification/verify_quarter_lift.py`.

## Quick start on Windows 11

1. Download or clone the repository and open `workbench/`.
2. Double-click `Central-Binomial-Workbench.exe`. It opens the Workbench in your default browser and serves the adjacent HTML page from a local service bound to 127.0.0.1. Keep the console open while you work. No Go or Python installation is needed. The executable is unsigned.
3. For standalone use on any operating system, open `workbench/Central-Binomial-Endpoint-Workbench-Extended.html` directly. Both modes use the same saved setup format. The standalone page has lower input limits.

As a first experiment, open **Modular forms**, select the level-8 form, enter $p=5$ and choose precision $p^4$. Its Fourier coefficient is $-2$, and its ordinary unit root is $373\bmod625$. **Open Kilbourn's comparison experiment** shows that the truncated sum, $123\bmod625$, agrees with both modulo $125$ but with neither modulo $625$.

The [Workbench guide](workbench/README.md) lists the limits for each mode, the expression language and the headless options (`-run`, `-resume`, `-workers`, `-hits-only`, `-min-valuation`).

## Python reference

The [reference implementation](reference/endpoint_shortcuts.py) needs Python 3.10 or later and only the standard library. From the repository root, this evaluates $\sum_{k=0}^{3}\binom{2k}{k}/4^k$ and its last term modulo $13^3$. The two `quarter` arguments select the summand with denominator $4^k$ and the lower-quarter cutoff $m=(p-1)/4$. Here $E_{10}\equiv10\pmod{13}$.

```sh
python reference/endpoint_shortcuts.py 13 quarter quarter -e 3 --euler-residue 10
```

```json
{"sum": 1238, "last_term": 2060}
```

The reference also exposes the deeper precisions in the paper's Appendix A, for example the fifth-power family modulo $p^{13}$ at $m=p^2-1$.

## Repository contents

| Directory | Contents |
| --- | --- |
| [workbench/](workbench/) | Windows x64 executable, standalone HTML, 19 [experiment setups](workbench/experiments/), [Go and browser source](workbench/source/), vendored dependencies, tests and release checksums. |
| [paper/](paper/) | R4 [manuscript PDF](paper/manuscript.pdf), [standalone LaTeX source](paper/manuscript.tex) and [BibTeX database](paper/references.bib). |
| [reference/](reference/) | Standard-library Python implementation of the endpoint shortcuts, a direct-summation verifier and 74 large-prime exact residue pairs. |
| [verification/](verification/) | Independent checks of Theorem 3.2 and the case studies, per-prime records, and an audit of the numbered experiments. |
| [benchmarks/](benchmarks/) | Measurement scripts, C++/NTL controls with upstream notices, and the timing observations used in the paper. |

## Build and verify

To rebuild on Linux or macOS with Go 1.26 or newer, run this from the repository root:

```sh
python3 workbench/source/web/build.py
(cd workbench/source && go test -mod=vendor -buildvcs=false ./... && go build -mod=vendor -buildvcs=false -trimpath -o ../workbench .)
./workbench/workbench -no-browser
```

Open the local address printed by the last command. The [Workbench guide](workbench/README.md) gives the Windows build commands.

To check the arithmetic, run from the repository root:

```sh
python reference/verify.py                    # 1,484 endpoint pairs against direct sums
python verification/verify_quarter_lift.py    # Theorem 3.2 at 609 split primes and 2,946,901
python verification/verify_case_studies.py    # Sun, lower-quarter and Ramanujan rows
python verification/verify_workbench.py       # Kilbourn, Bauer and Vandiver journals
```

The [verification guide](verification/README.md) shows how to rerun the executable against independent formulas. The [benchmark guide](benchmarks/README.md) identifies the engine version behind each timing table.

## The paper

*Central-Binomial Endpoint Shortcuts: Exact evaluation and computational experiments modulo prime powers* ([PDF](paper/manuscript.pdf)) describes the evaluation contract, the endpoint mathematics, the general engine, the checks and the measurements. Besides Theorem 3.2 it contains these case studies:

- the sign of the Euler correction in Sun's Half sum, recovered by relation fitting;
- Ramanujan's sum $\sum_{k=0}^{h}(6k+1)\binom{2k}{k}^3/256^k$, whose discrepancy has valuation exactly 5 at both known Wolstenholme primes, 16,843 and 2,124,679;
- Kilbourn's weight-four supercongruence, which among the 93 ordinary odd primes through 499 agrees modulo $p^4$ with $a_p(f)$ only at $p=3$ and with the unit root $\alpha_p(f)$ only at $p=197$.

To typeset it, run `pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex` three times from `paper/`. Appendix B of R4 refers to the file layout of the original referee supplement. The table above gives the locations in this repository.

## Citation

If you use the Workbench or its results, please cite:

> Jordan, D. (2026). *Central-Binomial Endpoint Shortcuts: Exact evaluation and computational experiments modulo prime powers* (Revision R4, Workbench 2.4.0) [Computer software and manuscript]. GitHub. https://github.com/bbrhuft/central-binomial-endpoint-shortcuts

## Licences

- **Software:** MIT License, see [LICENSE](LICENSE).
- **Paper:** the contents of [paper/](paper/) are licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).
- **Third-party code:** these files keep their own licences.
  - [benchmarks/controls/upstream/](benchmarks/controls/upstream/) contains David Harvey's hypellfrob sources from SageMath 10.8, licensed GPL-2.0-or-later (see [COPYING.txt](benchmarks/controls/upstream/COPYING.txt) and [SOURCE_PROVENANCE.json](benchmarks/controls/upstream/SOURCE_PROVENANCE.json)). They are used only to build the C++ benchmark controls, and binaries built from them fall under the GPL.
  - The Go modules in [workbench/source/vendor/](workbench/source/vendor/) include their licence files: goja and regexp2 (MIT), go-sourcemap and golang.org/x/text (BSD), and google/pprof (Apache-2.0).
  - The Windows executable includes the Go runtime, whose notices are in [Go-LICENSE.txt](workbench/Go-LICENSE.txt) and [Go-PATENTS.txt](workbench/Go-PATENTS.txt).
