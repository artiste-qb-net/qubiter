# Porting Qubiter to current Python (3.14)

Notes on the 2025 port (branch `port/py314`). The goal was a **minimal,
faithful port**: fix only what current Python / numpy 2.x / scipy breaks,
preserve the original architecture and style so the code stays recognizable
alongside the published docs and notebooks.

## Environment

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e .
```

Core dependencies (now correctly declared in `pyproject.toml`; the old
`setup.py` under-declared them): numpy, scipy, matplotlib, pandas, IPython,
networkx. The venv used for the port additionally has `openfermion`,
`autograd` and `tensorflow` installed so the `adv_applications` modules and
the TF-backed simulator run — all three work unchanged on Python 3.14
(the TF code is TF2-eager style, still valid on TF 2.22).

When running the test suite headless, set `MPLBACKEND=Agg` — `Plotter.py`
and `ChipCouplingsFitter.py` call `plt.show()`, which blocks forever on an
interactive backend.

## What was broken and how it was fixed

1. **`quantum_CSD_compiler/CS_Decomp.py` imported `cuncsd_sq`** — an
   f2py-wrapped LAPACK `cuncsd.f` (built circa 2019, never on PyPI).
   Replaced with `scipy.linalg.cossin` (scipy >= 1.5), which wraps the same
   LAPACK family natively. Convention note: scipy computes
   `X = U [[C, -S], [S, C]] V^H` whereas Qubiter's multiplexor convention
   (`MultiplexorSEO_writer.mp_mat`) is `[[C, S], [-S, C]]`, so the returned
   `theta` is **negated** before being stored in `central_mats`.
   Verified by the module's own reconstruction test (`err ~ 1e-16`) and by
   the `io_folder` golden diff of all CSD-dependent outputs.

2. **Invalid escape sequences in docstrings** (LaTeX like `\dag`, `\sum`,
   `\cdot`) — a SyntaxWarning since Python 3.12. Six docstrings converted to
   raw strings: `StateVec.py` (3), `OneQubitGate.py` (2),
   `CGateSEO_writer.py` (1).

3. **`run_all_py.py`** invoked a hardcoded `python`; now uses
   `sys.executable`.

4. **Pre-existing upstream bug fixed**: `SEO_MatrixProduct.py` line ~112 did
   `fin = StateVec.get_traditional_st_vec` — the property *object* on the
   class instead of `fin_st_vec.get_traditional_st_vec`. This made
   `prod_arr` an object-array of property objects and crashed every
   `error=` self-check that used it (`CGateSEO_writer`, `MultiplexorSEO_writer`,
   `DiagUnitarySEO_writer`, `SEO_MatrixProduct` itself). Broken since the
   file was written; fixed here because those checks are needed to validate
   the CSD port.

5. **Packaging**: `setup.py` + `requirements.txt` replaced by
   `pyproject.toml` with `requires-python >= 3.10` and optional extras
   (`heavy`, `notebooks`, `dev`).

## Quarantined modules (import-guarded, not ported)

These fail with a clear `ImportError` message only when actually imported,
and are blacklisted in `run_all_py.py`:

- `device_specific/RigettiTools.py`, `adv_applications/MeanHamil_rigetti.py`,
  `adv_applications/StairsDeriv_rigetti.py`,
  `adv_applications/StairsAllDeriv_rigetti.py` — written against **pyquil
  1.x** (`QVMConnection`, `WavefunctionSimulator`), APIs removed in
  pyquil >= 2. Rigetti's QVM cloud ecosystem of that era is effectively
  defunct; porting means a rewrite, not a shim.

Modules guarded but **working** when their optional dependency is installed
(the port venv installs them, so they run in the suite):

- `SEO_simulator_tf.py` (tensorflow 2.22 — code is TF2-eager, works as-is).
- `adv_applications/MeanHamil.py`, `MeanHamilMinimizer.py`,
  `MeanHamil_native.py`, `StairsDeriv*.py` (openfermion 1.8, works as-is).

## Deliberately left alone

- `np.matrix` in `CGateSEO_writer.py` (12 uses) — deprecated since forever
  but still functional in numpy 2.x; converting to `ndarray` would require
  rewriting `*` as `@` and risks changing numerics.
- The star-import architecture (`from qubiter.X import *` chains) — the
  whole package is built on it; untangling it is a refactor, not a port.
- Import-time prints in `OneQubitGate.py` and `setup_autograd.py`.
- `%`-style string formatting (no f-string conversion).
- `run_all_nb.py` (notebook runner) and `classgraph.py` — untouched.

## Verification loop

The historical regression signal: every module has a `main()` harness, and
`qubiter/io_folder/` (fixtures + generated outputs) is committed to git.

```bash
cd qubiter
MPLBACKEND=Agg python run_all_py.py   # every module runs with empty stderr
git diff --stat io_folder             # review regenerated outputs vs goldens
```

Observed golden churn after the port (20 of 236 files), all reviewed:

- **Unseeded-random churn**: several mains (`plexor_test_*`,
  `d_unitary_test_*`, `*_exact_check`) draw `np.random.rand` angles without
  a seed, so their outputs were never reproducible. The `oracular`
  multiplexor's SIGX pattern encodes the *binary digits* of the random
  angles (`write_oracular`), so it changes every run by design.
- **`csd_test_3_eng.txt`**: scipy's `cossin` returns a different but
  equivalent CSD factorization (angles are cleaner: exact `45.000000` vs
  the old `44.999981`; sign/permutation conventions differ and are absorbed
  into the DIAG factors). Verified: CS_Decomp self-test err = 7e-16,
  multiplexor/diag-unitary exact checks ~4e-8, and the fully-expanded
  `csd_test` circuit reconstructs the Fourier matrix to 1.2e-6 once a
  global phase of -11.25° is removed — the *same* phase offset the 2019
  golden file exhibits, i.e. pre-existing behavior, not a port artifact.
- **Translator outputs** (`qbtr2ibm/google/rigetti/penny`): last-ulp float
  differences (e.g. `...374` → `...379`) from numpy 2.x LAPACK, plus one
  stale-golden line-wrap in `qbtr2penny` (the goldens were already out of
  sync with the source at HEAD).
- **Notably unchanged**: all `*_log.txt` simulator outputs are
  byte-identical to the 2019 goldens.
