"""Draw the figures in docs/images from the real circuits and the measured results.

    uv run python scripts/make_figures.py
"""
import json
import sys
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister, transpile  # noqa: E402
from qiskit.circuit.library import QFTGate  # noqa: E402
from qiskit_aer import AerSimulator  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import shor_qiskit  # noqa: E402

IMG = ROOT / "docs/images"
IMG.mkdir(parents=True, exist_ok=True)
PURPLE, BLUE, GREY = "#7c3aed", "#2563eb", "#94a3b8"
plt.rcParams.update({"font.size": 12, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 160})


def save(fig, name):
    fig.savefig(IMG / name, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", IMG / name)


def box(n, label):
    return QuantumCircuit(n, name=label).to_gate()      # empty labelled box, for drawing only


def textbook_n15():
    "The full order-finding circuit for N = 15, a = 7 (×a mod 15 is a bit rotation)."
    def mult(a):
        U = QuantumCircuit(4, name=f"×{a} mod 15")
        if a in (2, 13): U.swap(2, 3); U.swap(1, 2); U.swap(0, 1)
        if a in (7, 8):  U.swap(0, 1); U.swap(1, 2); U.swap(2, 3)
        if a in (4, 11): U.swap(1, 3); U.swap(0, 2)
        if a in (7, 11, 13, 14): U.x(range(4))
        return U
    t = 8
    qc = QuantumCircuit(QuantumRegister(t, "count"), QuantumRegister(4, "work"), ClassicalRegister(t, "y"))
    qc.h(range(t)); qc.x(t)
    for j in range(t):
        aj = pow(7, 2**j, 15)
        if aj != 1:
            qc.append(mult(aj).to_gate(label=f"×{aj}").control(1), [j] + list(range(t, t + 4)))
    qc.append(QFTGate(t).inverse(), range(t)); qc.measure(range(t), range(t))
    return qc


def one_round(N, a, k):
    "Round k of the semiclassical circuit that break_rsa.py runs, with the controlled multiplier as one box."
    n, t = N.bit_length(), 2 * N.bit_length()
    c, x, b, anc = shor_qiskit.registers(n)
    y = ClassicalRegister(t, "y")
    qc = QuantumCircuit(c, x, b, anc, y)
    aj = pow(a, 2 ** (t - 1 - k), N)
    qc.reset(c[0]); qc.h(c[0])
    qc.append(box(2 * n + 2, f"×{aj} mod {N}").control(1), [c[0]] + list(x) + list(b) + [anc[0]])
    qc.append(box(1, "phase fix\nfrom earlier y"), [c[0]])     # the if_test corrections, drawn as one box
    qc.h(c[0]); qc.measure(c[0], y[k])
    return qc


def modular_adder():
    "Gate-level view of one Beauregard modular adder (adds 5 mod 11 on a 5-qubit register), the building block inside every box."
    m = 5
    c = QuantumRegister(2, "ctrl"); b = QuantumRegister(m, "b"); anc = QuantumRegister(1, "anc")
    qc = QuantumCircuit(c, b, anc)
    shor_qiskit.phi_add_mod(qc, list(b), anc[0], 5, 11, c[0], c[1])
    return qc


def main():
    fig = textbook_n15().draw("mpl", fold=-1, scale=0.8); save(fig, "shor_circuit_n15.png")

    counts = AerSimulator(seed_simulator=7).run(transpile(textbook_n15(), AerSimulator()), shots=2048).result().get_counts()
    counts = {int(k, 2): v / 2048 for k, v in counts.items()}
    fig, ax = plt.subplots(figsize=(9, 3.6))
    ax.bar(list(counts), list(counts.values()), width=3, color=PURPLE)
    for yv, pv in counts.items():
        ax.annotate(f"y = {yv}\n{yv}/256 = {Fraction(yv, 256)}", (yv, pv), textcoords="offset points", xytext=(5, 2), fontsize=10)
    ax.set_xlim(-8, 262); ax.set_ylim(0, 0.36); ax.set_xlabel("measured y"); ax.set_ylabel("probability")
    ax.set_title("N = 15, a = 7: four sharp peaks at 256 · s/4, so the period is r = 4")
    save(fig, "histogram_n15.png")

    res = json.loads((ROOT / "results/rsa_13bit.json").read_text())
    fig = one_round(res["N"], res["shots"][-1]["a"], 5).draw("mpl", fold=-1, scale=0.75); save(fig, "one_round_n8137.png")
    fig = modular_adder().draw("mpl", fold=-1, scale=0.6); save(fig, "modular_adder.png")

    stats = json.loads((ROOT / "results/circuit_stats.json").read_text())
    rows = sorted(stats.values(), key=lambda s: s["bits"])
    bits = [s["bits"] for s in rows]
    gpu = {s["bits"]: s.get("gpu_seconds_per_shot") for s in rows}
    gpu[13] = res["attack_seconds"]
    aer = {8: 10, 9: 38, 10: 188}                       # measured: Qiskit Aer, 14 CPU threads, one shot
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))
    axes[0].plot(bits, [s["qubits"] for s in rows], "o-", color=PURPLE)
    axes[0].set_title("Qubits: 2n + 3"); axes[0].set_xlabel("bits of N")
    axes[1].plot(bits, [s["cnots"] / 1e6 for s in rows], "o-", color=PURPLE)
    axes[1].set_title("CNOT gates per shot (millions)"); axes[1].set_xlabel("bits of N")
    axes[2].semilogy(list(aer), list(aer.values()), "s--", color=GREY, label="Qiskit Aer, 14 CPU cores")
    axes[2].semilogy([b for b in bits if gpu.get(b)], [gpu[b] for b in bits if gpu.get(b)], "o-", color=BLUE, label="GPU simulator (M4 Pro)")
    axes[2].set_title("Seconds per shot on a Mac mini (log scale)"); axes[2].set_xlabel("bits of N"); axes[2].legend(fontsize=10)
    fig.suptitle("Gates grow polynomially. Simulation time grows exponentially, because a simulator stores 2^qubits amplitudes.", fontsize=13)
    plt.tight_layout(); save(fig, "scaling.png")


if __name__ == "__main__":
    main()
