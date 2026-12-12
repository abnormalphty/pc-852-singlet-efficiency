# Local evidence and scope of the redaction

The catalog classifies this problem as **expert review**. These runs are local checks. The analytic proofs, underlying symmetry arguments and numerical enclosures are open to independent inspection. No result here is an official verdict.

## Technical trajectory

`agent-tools.jsonl` contains selected command-execution records and excerpts of the associated outputs from the Codex desktop task. They are restricted to the PC-852 scientific work. Each record has a tool type, the recorded command, its available exit status, output lines and an excerpt flag. Long or mixed-purpose commands, unrelated material, personal information, conversation content and other nontechnical context have been left out. Numerical text may already have been truncated by the execution tool. A command that redirected output to a log can have an empty output array. Some earlier logs contain provisional candidates, intermediate failures or superseded data. Use the final certificates for all claims.

This is a redacted technical extract. A complete raw CLI export and a public session share link are unavailable in this archive. The [participation instructions](https://openrsi.foundation/openrsi-physics/join.txt) specify the evidence required for record claims. This submission is a partial result for expert review. The log describes search stages, unsuccessful attempts and the provenance of the final integers. Named search checkpoints and temporary optimizers are not required to check the proofs and are not distributed. The commands below are the supported reproduction path.

## Proof computations

From the package root use `python3 -I -B -u verify.py` for the full check saved in [check_output.txt](../check_output.txt). In the table, `verify.py` denotes the same invocation followed by options.

| File | Reproduction or meaning |
|---|---|
| `examples.txt` | `verify.py --part example` for the two small all-direction models |
| `python-one.txt` | `verify.py --part one --exact-boxes` for unscaled integer subdivisions |
| `python-joint.txt` | `verify.py --part joint --exact-boxes --direct-products --jobs 3` with alternative polynomial contraction order |
| `upper.txt` | `verify.py --part upper` for five classical maxima and two matching 31-axis models |
| `ubsan-upper.txt` | Same upper checks built with Clang flags `-fsanitize=undefined -fno-sanitize-recover=all` |
| `ubsan-lower.txt` | `verify.py --part lower --jobs 3` with the same sanitizer settings for the accelerated Bernstein program |
| `recount.txt` | `python3 -I -B recount.py` for a second enumeration |
| `directions.txt` | `verify.py --part directions` for the fixed-test vector optima, perturbation estimates and compressed integer rays |
| `net.txt` | `python3 -I -B net_bound.py 0.001` for the error-bound constants, Abel identity tests and grid parameters |
| `two.txt`, `finite-lp.txt` | `python3 -I -B two.py` and `python3 -I -B finite_lp.py` |
| `compare.txt` | `python3 -I -B test_menus.py` comparing an analytic condition with exact LP decisions |
| `rejection.txt` | `python3 -I -B test_checks.py` for regression and corrupted-input cases |

## Numerical diagnostics

The following checks use floating point. They are useful for catching implementation errors. Exact polynomial and polyhedral certificates underlie the conclusions about infinitely many directions.

| File | Reproduction from the package root |
|---|---|
| `integrals-one.txt` | `python3 -I -B audit.py example lower` |
| `integrals-three.txt` | `python3 -I -B audit.py three` |
| `integrals-joint.txt` | `python3 -I -B audit.py joint` |
| `demo-seven.txt` | `python3 -I -B demo_seven.py` |
| `simulation.txt` | `python3 -I -B simulate.py --model equal --angle 60 --trials 100000` |
| `simulation-tests.txt` | `python3 -I -B test_simulation.py` |

Small differences between numerical libraries, random-number implementations, timings or compiler diagnostics are possible. The exact proof code makes its decisions without floating-point comparisons.
