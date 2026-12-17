"""Count the gates in one shot of the Shor circuit, and time one GPU shot, for each key size.

    uv run python scripts/circuit_stats.py 8 9 10 11 12      # writes results/circuit_stats.json

Gate counts come from Qiskit: each controlled multiplier is transpiled to CNOT + single-qubit gates
and the rounds are summed (transpiling the whole dynamic circuit at once is much slower).
"""
import json
import random
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from qiskit import transpile  # noqa: E402

import break_rsa  # noqa: E402
import shor_qiskit  # noqa: E402


def first_a(N, seed=7):
    "The first a that break_rsa.py tries with this seed."
    import math
    rng = random.Random(seed)
    while True:
        a = rng.randrange(2, N - 1)
        if math.gcd(a, N) == 1:
            return a


def gate_counts(N, a):
    n, t = N.bit_length(), 2 * N.bit_length()
    cx = total = 0
    for k in range(t):
        aj = pow(a, 2 ** (t - 1 - k), N)
        if aj == 1:
            continue
        ops = transpile(shor_qiskit.controlled_ua(n, aj, N), basis_gates=["cx", "u"], optimization_level=0).count_ops()
        cx += ops.get("cx", 0)
        total += sum(ops.values())
    return cx, total


def main(bits):
    out = Path("results/circuit_stats.json")
    stats = json.loads(out.read_text()) if out.exists() else {}
    for b in bits:
        p, q = break_rsa.KEYS[b]
        N = p * q
        a = first_a(N)
        t0 = time.perf_counter()
        cx, total = gate_counts(N, a)
        row = dict(N=N, bits=b, qubits=2 * b + 3, a=a, rounds=2 * b, cnots=cx, gates=total,
                   count_seconds=round(time.perf_counter() - t0, 1))
        if "--gpu" in sys.argv:
            import shor_gpu
            _, dt = shor_gpu.gpu_shot(N, a, verbose=False)
            row["gpu_seconds_per_shot"] = round(dt, 1)
        stats[str(b)] = row
        print(row, flush=True)
        out.write_text(json.dumps(stats, indent=2))


if __name__ == "__main__":
    main([int(x) for x in sys.argv[1:] if x.isdigit()])
