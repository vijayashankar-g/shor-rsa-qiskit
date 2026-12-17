# Simulating the circuit fast on an Apple-silicon GPU

No quantum computer today can run a 750,000-CNOT circuit without errors, so the circuits here run on a **state-vector simulator**:
a classical program that keeps all $2^q$ amplitudes of a $q$-qubit state in memory and updates them gate by gate.

## Two simulators, one circuit

| | Qiskit Aer | `shor_gpu.py` |
|---|---|---|
| What it runs | the Qiskit circuit from `shor_qiskit.py`, gate by gate | the same circuit, operation by operation |
| Hardware | CPU (14 cores here) | Apple GPU via [MLX](https://github.com/ml-explore/mlx) |
| 10-bit key, one shot | 188 s | 2.5 s |
| Largest key run here | 10-bit | 13-bit (17.6 min) |

Qiskit Aer's GPU mode needs an NVIDIA card, so it can't use a Mac's GPU. `shor_gpu.py` is a small simulator written for this circuit.

## What makes it fast

It applies exactly the same unitary operations, but groups them the way a GPU likes:

1. **Each QFT is an FFT.** The QFT on the $b$ register is mathematically a discrete Fourier transform of the amplitudes along that register,
   so it's applied with one FFT call instead of about $m^2/2$ controlled-phase gates. The $b$ register is stored as the last array axis so the
   FFT reads contiguous memory (this alone was 5× faster).
2. **Runs of phase gates become one multiply.** A Draper addition is a run of (controlled) phase gates, all diagonal, so consecutive ones are
   merged into one phase per amplitude and applied in a single fused GPU kernel.
3. **The controlled swap of $x$ and $b$** is one transpose of the array instead of $n$ Fredkin gates.
4. **Normalisation factors are skipped.** Every QFT is paired with an inverse QFT inside the same multiplier, so their $\sqrt{M}$ factors cancel.
   Each measurement renormalises the state anyway.

Nothing in the simulator reads $p$ or $q$, computes $a \cdot x \bmod N$ for individual values, or skips the parts of the state that don't matter.
It updates all $2^{2n+3}$ amplitudes at every step.

## How it's checked

[`tests/test_shor_gpu.py`](../tests/test_shor_gpu.py) loads the Qiskit circuit straight from the notebook and checks that:
- one controlled multiplier gives the same output state as Qiskit's `Statevector` simulation, for random input states, for $N = 15, 21, 35$
  (maximum amplitude difference below $10^{-4}$, in single precision);
- the $N = 15$ outcomes are exactly $\{0, 64, 128, 192\}$;
- an 8-bit shot recovers the factors of 143;
- `shor_qiskit.py` builds the same circuit as the notebook.

## Where the wall is

| Key | Qubits | State size (complex64) | Seconds per shot |
|---|---|---|---|
| 10-bit | 23 | 64 MB | 2.5 |
| 11-bit | 25 | 256 MB | 12 |
| 12-bit | 27 | 1 GB | 90 |
| 13-bit | 29 | 4 GB | 1,055 |
| 14-bit | 31 | 16 GB | estimated 1.5–2 hours, and more memory than a 64 GB machine has free for the FFT working space |

Every extra bit adds two qubits, so the state is four times bigger and there are a few more gates: roughly 5–10× more time per bit.
That growth is the reason quantum computers are interesting. The quantum hardware doesn't store these numbers, so it doesn't pay this cost.
