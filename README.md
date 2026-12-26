# Driving a repulsive quadratic trap

Read [the note](proof.pdf) for the model, proposed results and sources. The question concerns the cost of one nonzero trajectory bounded in both directions of time. All trajectories need not be bounded at the threshold. The actuator cost is mean square of the quadrupole force gradient.

## Reproduction

Run `sh run.sh` in this directory and compare with [output.txt](output.txt). Tested using Python 3.12.3, SymPy 1.14.0, NumPy, SciPy and mpmath. The exact programs preceding cross.py check inequalities by rational or symbolic operations. Last decimal places of diagnostics can vary. Use `python3 figure.py` with Matplotlib to redraw [the illustration](band.png). Compile proof.tex with pdfLaTeX and the included PNG, using TeX Live with newtx.

## Exact challenge

Use `python3 -B check.py trial.json`. Supply one object of the form used for individual entries in [examples.json](examples.json). The keys must be exactly

- `k`, `nu` and `budget` as rational strings accepted by Python Fraction. The repulsion lies strictly between 0 and 1/4, the Floquet frequency lies between 0 and 1/2 inclusive, and the challenge budget must equal k.
- `u` and `v` as nonempty arrays of [integer index, positive rational string] entries, without repeated indices within one list. Omitted coefficients vanish. Absolute values of the Fourier coefficients suffice by Section 2.

Success gives a strict counterexample to the proposed global inequality. The printed squared cost is an upper bound on the first bounded motion. The printed direction gives Fourier coefficients for the zero-average drive apart from a common factor. The form can first touch zero as the amplitude increases along this direction. An exact amplitude can be specified by this contact. No exact time integration is needed.

With no argument check.py instead verifies five examples using deliberately higher budgets. None passes challenge mode. The independent polynomial calculation in controls.py checks both sides and 30 rejected records. The two elliptic examples in elliptic.py concern specific physical drives and use a separate, infinite-chain test.

## Diagnostics

- algebra.py checks polynomial positivity, Hessian coefficients and short paths by exact identities.
- cross.py integrates the real system directly at two tolerances, and uses 115-digit arithmetic on finite Fourier matrices for small-parameter and local Hessian checks. These comparisons complement the analytic claims.
- search.py optionally repeats a floating-point trial with 100 starts, using NumPy and SciPy. See search.txt. The printed objective is the left side divided by the right side in the proposed inequality. Rounding and local convergence preclude deciding strict improvement from these numbers alone.
- audit.md and log.md summarize scope and development. actions.jsonl contains selected technical excerpts.

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, checks, programming, graphics and writing.

Original text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
