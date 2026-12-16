# PC-003084 · Coherent transfer above the thermal chaos scale

For each fixed $T>0$, two temperature-scaled qubit families give a specified one-site pair with regulated squared-commutator exponent **$8T>2\pi T$**. The prefactor lies in $[e^{-6}/N,1/N]$. The second window lasts $\sim\log N/(192T)$, yet the signal stays small even outside it. This separates early exponential growth from macroscopic scrambling.

See [PROOF.md](PROOF.md) for the hypotheses, construction, sharp Fourier budget, uniform estimates and relation to conditional chaos bounds.

## Reproduce

Use Python 3.10 or newer with NumPy (no SciPy required) and Lean via Elan. The toolchain file pins Lean 4.35.0; there are no external Lean packages. From this directory:

```sh
python3 -m pip install numpy
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 verify_pc3084.py
lean -j1 Bounds.lean
```

Alternatively, `lake build` builds the Lean library. The direct command always prints the dependency audit. All twelve theorems use only `propext`, `Classical.choice`, `Quot.sound`. The formal scope is the scalar inequalities in §6 of the proof.

## Reference run

Maximum absolute two-root trace discrepancies over nine times per row. Last digits can vary with the linear algebra backend. The script checks both absolute error below $10^{-12}$ and error times normalization below $10^{-9}$.

| Family | Parameter | Spins | Normalization | Maximum absolute error |
|---|---:|---:|---:|---:|
| Elementary | n=1 | 5 | 5 | 9.992007221626409e-16 |
| Elementary | n=1 | 6 | 6 | 4.996003610813204e-16 |
| Elementary | n=1 | 7 | 7 | 3.3306690738754696e-16 |
| Elementary | n=1 | 8 | 8 | 3.3306690738754696e-16 |
| Chebyshev | d=1 | 5 | 5 | 1.9984014443252818e-15 |
| Chebyshev | d=2 | 8 | 8 | 1.1102230246251565e-15 |
| Chebyshev | d=3 | 9 | 65659970 | 2.789279495308411e-18 |

The Chebyshev rows test the finite transfer identity with independent degree and spin count, not the large-size degree rule. The last row rescales only the amplitude. At $N=6561$, the elementary sector sum gives $R_N=0.8963677559177952$ and $C_N(1/(4T))=0.0007583777259578398$.

Maximum sampled $|C_N/(a_N e^{8Tt})-1|$ in 110-digit arithmetic (1,001 points, except the singleton at $d=8$):

| Elementary n | Error | Chebyshev d | Error |
|---:|---:|---:|---:|
| 16 | 6.028346019570e-2 | 8 | 8.560565546846e-2 |
| 256 | 3.898313916384e-3 | 16 | 1.770906703430e-2 |
| 4096 | 2.441105147383e-4 | 32 | 4.695536425153e-3 |
| | | 64 | 4.135014292389e-4 |
| | | 128 | 1.611849689918e-5 |
