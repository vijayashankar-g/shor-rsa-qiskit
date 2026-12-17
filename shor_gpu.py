"""Fast state-vector simulation of Beauregard's Shor circuit on an Apple-silicon GPU (MLX).

It applies the same circuit that `shor_breaks_rsa.ipynb` builds in Qiskit (2n+3 qubits, one recycled
counting qubit), with three simulator-side shortcuts that don't change the circuit:

  * each QFT / inverse QFT on the b register is applied as one FFT along that axis,
  * runs of phase gates (Draper additions) are diagonal, so they're merged and applied in one pass,
  * the n controlled swaps between x and b are applied as one transpose.

Every operation stays unitary and acts on the full 2^(2n+3) amplitude vector. Nothing reads the
factors or evaluates a*x mod N classically. `tests/test_shor_gpu.py` checks it against Qiskit Aer.

State layout: an array of shape (2, 2, 2^n, 2^(n+1)) for (anc, c, x, b). b is last so each QFT is an FFT
over contiguous memory; from_qiskit / to_qiskit convert to Qiskit's index order.
"""
from __future__ import annotations

import math
import random
import time
from dataclasses import dataclass, field

import mlx.core as mx
import numpy as np

# ── The circuit as a list of operations ──────────────────────────────────────
# ("phase", k, ctrl)   b in the Fourier basis: multiply |j> by exp(2πi k j / M); ctrl = None | "anc" | i (c and x_i)
# ("qft",) / ("iqft",) on b
# ("flip_anc", top)    CNOT from the top qubit of b onto anc, for top = 1; top = 0 is the X·CNOT·X form
# ("swap_xb",)         controlled on c: swap x with the low n qubits of b


def phi_add_mod_ops(c: int, N: int, i: int) -> list[tuple]:
    """Doubly controlled (c, x_i) modular addition of the constant c in the Fourier basis. Beauregard Fig. 5."""
    return [("phase", c, i), ("phase", -N, None), ("iqft",), ("flip_anc", 1), ("qft",),
            ("phase", N, "anc"), ("phase", -c, i), ("iqft",), ("flip_anc", 0), ("qft",), ("phase", c, i)]


def cmult_ops(a: int, N: int, n: int) -> list[tuple]:
    """|c>|x>|b> -> |c>|x>|(b + a·x) mod N> when c = 1. Beauregard Fig. 6."""
    ops = [("qft",)]
    for i in range(n):
        ops += phi_add_mod_ops((a * 2**i) % N, N, i)
    return ops + [("iqft",)]


def inverse(ops: list[tuple]) -> list[tuple]:
    inv = {"qft": ("iqft",), "iqft": ("qft",)}
    out = []
    for op in reversed(ops):
        if op[0] == "phase":
            out.append(("phase", -op[1], op[2]))
        else:
            out.append(inv.get(op[0], op))
    return out


def controlled_ua_ops(a: int, N: int) -> list[tuple]:
    """Controlled |x> -> |a·x mod N>, scratch returned to 0. Beauregard Fig. 7."""
    n = N.bit_length()
    return cmult_ops(a, N, n) + [("swap_xb",)] + inverse(cmult_ops(pow(a, -1, N), N, n))


# ── The simulator ────────────────────────────────────────────────────────────
@mx.compile
def _phase_layer(s, theta_parts, masks):
    "exp(i Σ θ_t·mask_t) · s in one fused GPU kernel."
    theta = theta_parts[0] * masks[0]
    for th, m in zip(theta_parts[1:], masks[1:]):
        theta = theta + th * m
    return s * mx.exp(1j * theta.astype(mx.complex64))


@dataclass
class ShorSim:
    N: int
    n: int = field(init=False)
    M: int = field(init=False)
    X: int = field(init=False)

    def __post_init__(self):
        self.n = self.N.bit_length()
        self.M, self.X = 2 ** (self.n + 1), 2 ** self.n
        self.j = mx.arange(self.M, dtype=mx.int32).reshape(1, 1, 1, self.M)
        xs = np.arange(self.X)
        cmask = np.array([0.0, 1.0], dtype=np.float32).reshape(1, 2, 1, 1)
        self.mask = {None: mx.ones((1, 1, 1, 1), dtype=mx.float32),
                     "anc": mx.array([0.0, 1.0], dtype=mx.float32).reshape(2, 1, 1, 1)}
        for i in range(self.n):                             # c = 1 and x_i = 1
            self.mask[i] = mx.array(cmask * ((xs >> i) & 1).astype(np.float32).reshape(1, 1, self.X, 1))

    @property
    def qubits(self) -> int:
        return 2 * self.n + 3

    # layout (anc, c, x, b): b last, so the QFTs are FFTs over contiguous memory
    def zero_state(self) -> mx.array:
        s = np.zeros((2, 2, self.X, self.M), dtype=np.complex64)
        s[0, 0, 1, 0] = 1.0                                 # x = 1, everything else 0
        return mx.array(s)

    def from_qiskit(self, psi: np.ndarray) -> mx.array:
        "Qiskit statevector (index c + 2x + 2^(n+1) b + 2^(2n+2) anc) -> this layout."
        return mx.array(psi.astype(np.complex64).reshape(2, self.M, self.X, 2).transpose(0, 3, 2, 1))

    def to_qiskit(self, s: mx.array) -> np.ndarray:
        return np.array(s).transpose(0, 3, 2, 1).reshape(-1)

    def _diag(self, s: mx.array, group: list[tuple]) -> mx.array:
        thetas = [(((k % self.M) * self.j) % self.M).astype(mx.float32) * (2 * math.pi / self.M) for _, k, _ in group]
        return _phase_layer(s, thetas, [self.mask[ctrl] for _, _, ctrl in group])

    def _flip_anc(self, s: mx.array, top: int) -> mx.array:
        h = self.M // 2
        lo, hi = s[..., :h], s[..., h:]
        if top:
            hi = mx.stack([hi[1], hi[0]])
        else:
            lo = mx.stack([lo[1], lo[0]])
        return mx.concatenate([lo, hi], axis=-1)

    def _swap_xb(self, s: mx.array) -> mx.array:
        s1 = s[:, 1].reshape(2, self.X, 2, self.X)         # (anc, x, b_top, b_low)
        s1 = mx.swapaxes(s1, 1, 3).reshape(2, self.X, self.M)
        return mx.stack([s[:, 0], s1], axis=1)

    def apply(self, s: mx.array, ops: list[tuple]) -> mx.array:
        group: list[tuple] = []
        for op in ops + [("end",)]:
            if op[0] == "phase":
                group.append(op)
                continue
            if group:
                s = self._diag(s, group); group = []
            # Qiskit's QFT is |j> -> Σ_k e^{+2πi jk/M}|k> / √M = √M · ifft. The √M factors are left out: every
            # QFT is paired with an inverse QFT (fft / √M) inside the same multiplier, so they cancel exactly.
            if op[0] == "qft":
                s = mx.fft.ifft(s, axis=-1)
            elif op[0] == "iqft":
                s = mx.fft.fft(s, axis=-1)
            elif op[0] == "flip_anc":
                s = self._flip_anc(s, op[1])
            elif op[0] == "swap_xb":
                s = self._swap_xb(s)
        mx.eval(s)
        return s

    # one complete run of the semiclassical circuit: returns y = Σ y_k 2^k, like Qiskit's register value
    def shot(self, a: int, rng: random.Random, progress=None) -> int:
        t = 2 * self.n
        s = self.zero_state()
        bits = []
        r2 = 1 / math.sqrt(2)
        for k in range(t):
            s0 = s[:, 0]                                    # c is 0 here (reset after the last measurement)
            s = mx.stack([s0 * r2, s0 * r2], axis=1)        # H on c
            aj = pow(a, 2 ** (t - 1 - k), self.N)
            if aj != 1:
                s = self.apply(s, controlled_ua_ops(aj, self.N))
            theta = -2 * math.pi * sum(bits[l] / 2 ** (k - l + 1) for l in range(k))
            s0, s1 = s[:, 0], s[:, 1] * complex(math.cos(theta), math.sin(theta))
            s0, s1 = (s0 + s1) * r2, (s0 - s1) * r2         # H on c
            p0, p1 = mx.sum(mx.abs(s0) ** 2).item(), mx.sum(mx.abs(s1) ** 2).item()
            bit = int(rng.random() < p1 / (p0 + p1))
            bits.append(bit)
            keep = (s1 if bit else s0) / math.sqrt(p1 if bit else p0)    # measure, then reset c to 0
            s = mx.stack([keep, mx.zeros_like(keep)], axis=1)
            mx.eval(s)
            if progress:
                progress(k + 1, t)
        return sum(b << k for k, b in enumerate(bits))


def gpu_shot(N: int, a: int, seed: int = 7, verbose: bool = True) -> tuple[int, float]:
    sim = ShorSim(N)
    t0 = time.perf_counter()
    pr = (lambda k, t: print(f"\r  round {k}/{t}  {time.perf_counter() - t0:6.1f} s", end="", flush=True)) if verbose else None
    y = sim.shot(a, random.Random(seed), pr)
    if verbose:
        print()
    return y, time.perf_counter() - t0
