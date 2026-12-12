# PC-852 · Critical detector efficiencies for the spin singlet

**Yi Tang** · Beijing Normal University  
[Physics Commons PC-852](https://openrsi.foundation/openrsi-physics/#commons/p/PC-852) · Partial result for expert review

The problem asks for both critical efficiencies with independent losses in the observed nine-cell table, a source on every trial, arbitrary projective spin directions and no postselection. Both unrestricted gaps are still open. No official verdict, priority in the full literature or public acceptance is claimed.

[中文导读](PC-852-zh.pdf) · [Proof and derivations](solution.pdf) · [Full local check](check_output.txt) · [Work log](log.md) · [Audit trail](trace/README.md)

## Main results

In the first row Bob is perfect. The sign of Bob's detected spin is reversed internally, and restored in probability tables. The strict decimal upper bounds are rounded outward from roots of Bell score equations.

| Problem | Local model through at least | Nonlocal from | Earlier interval used for comparison |
|---|---:|---:|---|
| One perfect | 0.616147899036 | 0.624395630124 | [5000/9057, 0.63509207805…] |
| Equal | 0.769362571549 | 0.799219899955 | [10000/14057, √(2/3)] |

The perfect-Bob model has exact Alice efficiency **1000000000000/1622986950963**. Each new lower endpoint uses one setting-independent law on the whole sphere. Each upper bound uses a finite list of settings, a provable local maximum and an outward enclosure of the singlet score. The 77.80% model in Larsson uses planar angle differences. Three mutually orthogonal directions alone preclude representing the whole sphere that way. The earlier intervals pair Pirinen's constructions with Titov's community result and Massar et al.'s inequality, respectively. See sources below.

* If the true one-perfect optimum is θ, the direct construction strictly exceeds 2θ/(1+θ). The separation covers one use of a one-perfect table under external local processing that preserves misses on its lossy side. It assumes no access to the internal hidden variable. The paper gives the exact two-efficiency region for this class.
* Both thresholds are computable reals. Appendices F–K give an explicit error bound from an exact, finite common-menu problem. Its grid is far too large to obtain the displayed bounds in practice. Those bounds use separate, much smaller certificates.
* The two simplest all-direction models give the pairs of achievable efficiencies (5/9, 5/7) and (3/5, 3/4), where the first entry refers to one-perfect and the second to equal efficiencies. The second construction uses just 42 nonzero integer power coefficients in the two nonzonal branches. The third branch is fixed by the correction identity.

## Exact restricted cases

| Alice axes | Bob axes | One perfect | Equal |
|---|---|---:|---:|
| Two orthogonal | All | 1/√2 | 2/(1+√2) |
| The three coordinate axes and four body diagonals | All | 0.6373835250256637… | 0.8145295059949941… |
| The specified 31 icosahedral axes | Same 31 | 0.6315990315938674… | 0.8021016540979656… |

These are optima on the indicated menus. See the paper for the exact formulas and matching certificates. At 80% efficiency on each side, the common 31 axes admit a model, yet adding at most 60 Bob axes proves nonlocality. The short Bell test uses five column orbits and local maximum 113968.

For two Alice settings, any number of Bob settings and arbitrary pre-loss correlations with unbiased binary outputs, put R± = sup_y |c₁(y) ± c₂(y)|/2. With efficiencies a,b, the exact condition is ab(1+R₊+R₋) ≤ a+b. Appendix L gives a five-type model and the matching exclusion test. The worked example on page 6 of the Chinese guide has the exact equal threshold 5/6.

### Direction choices and the short Bell test

For each of the five fixed 31-row Bell matrices, the stated directions globally maximize the spin score over unit vectors of any real dimension. They are unique up to a common isometry. The interval spectral certificates in Appendices M–N establish this property. They leave room to search for stronger inequalities using other coefficients.

The file `compact-91.json` contains the 31 by 91 test in **physical** outcome labels. Normalize every integer triple to unit length and use the coefficients as stored, without reversing Bob again. It achieves an excess between 25.06585679808 and 25.06585679809 over 113968 with the rounded rays. At ideal visibility and 80% efficiency the compact and extended tests still violate their bounds at per-setting angular errors up to 0.37 and 1.41 degrees, respectively. See Appendix O for the joint condition on angular errors and visibility. This is a population score calculation. Finite-sample statistics are separate.

## Reproduce the proof computations

Run from the repository root or the extracted PC-852 directory. Python 3.10+ and a C++17 compiler such as GCC or Clang are sufficient for the full check. The default compiler is `c++`. Set `CXX` to a compiler executable if needed. No network, optimizer, NumPy, Python package installation or LaTeX is required to verify the certificates. The C++ programs are compiled into temporary directories.

```sh
python3 -I -B verify.py --part example
python3 -I -B verify.py --part seven
python3 -I -B verify.py --part directions
python3 -I -B verify.py --part upper
python3 -I -B -u verify.py
```

The last command checks the net constants, two-setting formulas, seven-axis data, five Bell inequalities, direction optima, the expanded 91-axis test, two matching square-menu constructions, the short examples, the full-sphere models, the conservative regional constants and the strict separation. It should end in `PASS`. This is the author's local verification path for an expert-reviewed problem. Its output is stored in `check_output.txt`. The analytic arguments, including the net theorem, require reading the proof.

The slow optional paths retain unscaled integers in the Bernstein subdivisions and change the order of the joint harmonic contractions. Both commands with `--exact-boxes` use Python's standard library only. You may omit `--jobs 3` to run serially.

```sh
python3 -I -B -u verify.py --part one --exact-boxes --jobs 3
python3 -I -B -u verify.py --part joint --exact-boxes --direct-products --jobs 3
python3 -I -B -u recount.py
python3 -I -B test_checks.py
```

`recount.py` needs the C++ compiler. It re-enumerates all five classical bounds using an alternative representation, separate pruning and expanded label payoffs. `test_checks.py` exercises deliberately corrupted small inputs and tests symmetries.

### Small examples and efficiency pairs

```sh
python3 -I -B two.py
python3 -I -B finite_lp.py
python3 -I -B test_menus.py
python3 -I -B region.py 0.80 0.74
python3 -I -B region.py --table
python3 -I -B net_bound.py 0.001
```

`finite_lp.py` uses a rational phase-I simplex on small menus. It verifies the returned law cell by cell or tests the separating functional against each deterministic word. `test_menus.py` compares 240 small LPs with Appendix L. The rational grid generator in `finite_lp.py` illustrates the finite decision step. `net_bound.py` checks constants and reports a sufficient grid size without allocating the huge grid or running that LP.

`region.py` operates on rationals. A result of `undetermined` leaves both possibilities open. The local and nonlocal tests are sufficient. Root equality alone gives no violation. The strongest bounds are certified for the two specific one-parameter problems at the start of this file.

## Simulate the experiment

The simulator needs NumPy. Each trial draws the hidden branch, a single common rotation and sign, and private randomness for click decisions. It reports every trial in the physical nine-cell table, including double misses. No simulation is used to establish a bound.

```sh
python3 -I -B simulate.py --model equal --angle 60 --trials 100000
python3 -I -B simulate.py --model one --angle 180 --trials 100000
python3 -I -B simulate.py --eff 0.80 0.74 --angle 90 --trials 100000
python3 -I -B test_simulation.py
```

Angles are in degrees. The precomputed demo cache is tied to the exact certificate bytes by SHA-256. It contains rounded floating-point data for sampling and is never read by `verify.py`.

Optional numerical checks need NumPy and SciPy. They include an independent quadrature for the ordinary branches, the complete table on 257 relative angles and an interpolation of the exact seven-axis law for arbitrary Bob directions. The last command rewrites the demonstration cache.

```sh
python3 -I -B audit.py example three lower joint
python3 -I -B demo_seven.py
python3 -I -B demo_seven.py --model equal --axis 7 --bob 1 -2 3
python3 -I -B prepare_demo.py
```

## How to inspect the material

| Files | Role |
|---|---|
| `certificates/example.json`, `three.json`, `lower.json`, `joint.json` | Power polynomials, boundaries and rational masses for continuous models |
| `lower.py`, `joint.py`, `harmonics.py`, `bernstein.py`, `boxes.cpp`, `batch.py` | Exact integration enclosures and sign tests on complete domains, with optional independent workers |
| `certificates/one.json`, `extended.json`, `compact.json` | Column seeds and local bounds for the two unrestricted exclusions and the shorter 80% test |
| `certificates/equal.json`, `square_one.json` | Common 31-axis functionals and saturating words |
| `directions.py`, `bell_91.py`, `compact-91.json` | Exact certificate of direction optimality, angular error bounds and the compressed physical-spin test |
| `geometry.py`, `extended.py`, `equal.py`, `square_one.py`, `enumerate.cpp`, `extended.hpp` | Rational intervals, icosahedral symmetry, classical maximization and matching laws |
| `certificates/seven*.json`, `seven.py` | Matching proofs including the continuous Bob menu |
| `paper/` | English LaTeX source, Chinese guide and diagram generators |
| `trace/` | Local verification and diagnostic output plus a redacted technical trace |
| `SHA256SUMS` | SHA-256 checksums of the included files, excluding the manifest itself |

Numerical search experiments mentioned in the log are discovery steps. None are required for reproduction. Their scratch optimizers and binary checkpoints are omitted. The rational certificates fix all data used in the proofs.

To rebuild the English paper, enter `paper/`, run `python3 -B figures.py` with ReportLab installed, then run `pdflatex -halt-on-error solution.tex` twice. The included PDF is ready to read. The separate Chinese generator `python3 -B reading.py` uses ReportLab and macOS STHeiti, Arial and Courier New fonts. Font files are not included. Running the generators changes files, so do integrity checks on a fresh extraction. From the package root use `shasum -a 256 -c SHA256SUMS` on macOS or `sha256sum -c SHA256SUMS` on Linux.

## Sources and acknowledgments

* [Physics Commons PC-852](https://openrsi.foundation/openrsi-physics/#commons/p/PC-852) and [the problem proposal, #235](https://github.com/OpenRSI-Foundation/physics-commons/issues/235). [Participation guide, official source](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/main/join.txt).
* [Gisin and Gisin, quant-ph/9905018](https://arxiv.org/abs/quant-ph/9905018). One-perfect model, exchange and additional silence.
* [Larsson, quant-ph/9901074](https://arxiv.org/pdf/quant-ph/9901074#page=4). The detector patterns use one angular shift per party. See also the [planar comparison by Gisin and Gisin](https://arxiv.org/pdf/quant-ph/9905018#page=4).
* [Pirinen, Local models for the lossy singlet, December 2026](https://github.com/eprnn/one-bit-qubit-simulation/tree/main/editions/singlet-detection-paper-v1). Polynomial correction approach and exact comparison values.
* [Titov, #305](https://github.com/OpenRSI-Foundation/physics-commons/issues/305) and [the one-sided manuscript](https://github.com/DTitovAI/physics-commons-research/blob/352f58fb14d35127609023290225b98d7b72a93b/pc-852-singlet/one-sided.typ). Spin-column technique and the comparison bound with a matching six-axis law.
* [Damböck, #410](https://github.com/OpenRSI-Foundation/physics-commons/issues/410). Enclosure for the particular A44 test.
* [Massar, Pironio, Roland and Gisin, quant-ph/0205130](https://arxiv.org/pdf/quant-ph/0205130#page=8) and [Brunner et al., quant-ph/0702130](https://arxiv.org/pdf/quant-ph/0702130#page=2). Earlier exclusion thresholds.
* [Branciard, arXiv:1010.1178](https://arxiv.org/pdf/1010.1178). Loss-dependent CHSH facets for two settings at each site.
* [Zambrini Cruzeiro, arXiv:2611.37926](https://arxiv.org/pdf/2611.37926). A related number for prepare-and-measure correlations in a different problem.
* [Ziemer with Torres, Modern Real Analysis](https://www.math.purdue.edu/~torresm/pubs/Modern-real-analysis.pdf), Theorems 3.43 and 4.62. Compactness and probability extension.
* [Alon and Naor, Approximating the Cut-Norm via Grothendieck's Inequality](https://web.math.princeton.edu/~nalon/PDFS/cutnorm3.pdf#page=12), Lemma 4.1. Gaussian sign identity.

OpenAI Codex (GPT-6) performed the mathematical derivations, numerical search, verification and writing. [The work log](log.md) documents the process. The [redacted technical trace](trace/README.md) contains selected tool calls and outputs. A complete CLI export is unavailable. The contribution is submitted for expert review. The affiliation identifies the contributor and does not imply institutional endorsement.
