# A boundary-response test for remote spin memory

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST).
Equal contributions (50% each): supervision and computational resources.
OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof,
software checks and writing.

[Paper](proof.pdf) · [Source](proof.md) · [Tests](check_output.txt) ·
[Work log](log.md) · [Redacted research calls and outputs](trace/actions.jsonl)

Partial result on [PC-90022](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90022),
[proposal #506](https://github.com/OpenRSI-Foundation/physics-commons/issues/506).
Under the positive-memory premise, a clipped response cost below
the unseeded memory suffices to retain a positive bulk memory.
The response iteration uses only unseeded Gram inverses and an
explicit boundary commutator. Theorem 1 also gives a necessary
cost for erasure. Section 5 is an unconditional upper bound.

**Scope:** Neither the positive-memory premise nor the response
condition at general field is proved here. This is an analytic
criterion, not an inference from finite-chain dynamics.

## Diagnostic checks

No official checker. The proof requires no numerical input.
The included diagnostics use Python 3.12, SymPy 1.14.0,
NumPy 2.5.5 and SciPy 1.18.1. Run with assertions enabled.

```sh
python3 -B currents.py
OPENBLAS_NUM_THREADS=1 python3 -B pauli.py
OPENBLAS_NUM_THREADS=1 python3 -B toeplitz.py
OPENBLAS_NUM_THREADS=1 python3 -B controls.py
pandoc proof.md -o proof.pdf -H style.tex -V geometry:margin=23mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

- currents.py uses rational toy fields, computational basis
  matrices, and only magnetization-neutral operators. Both
  Hamiltonians conserve magnetization, so off-block matrix
  elements are orthogonal to this calculation. The smallest
  example also checks a source on the first output-only site.
- pauli.py forms the full odd-to-even matrices independently
  from Pauli multiplication, checks the neutral result, and
  uses the golden frequency with a common phase for 96 tests.
- toeplitz.py checks the local Gram entries and compares
  the limiting formulas with quadrature and a finite section.
- controls.py checks the crossing-bond columns and rejects
  four sign, site and iteration errors.

The last command above rebuilds the paper using Pandoc and TeX Live.
The trace includes failed attempts and corrections, with excerpts
of long sources and mixed operations. Private data, administrative
steps and unrelated work are omitted.
