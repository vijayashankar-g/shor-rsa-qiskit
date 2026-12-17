"""Shor's algorithm in Qiskit: Beauregard's 2n+3-qubit circuit (the same code as the notebook, §4-§5).

Draper adder → modular adder → controlled modular multiplier → order finding with one recycled
counting qubit (semiclassical inverse QFT). Built only from N and a; the factors are never used.
"""
import math

import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister
from qiskit.circuit.library import QFTGate


def phi_add(qc, b, c, ctrls=()):
    "Draper: add the constant c to register b (already in the Fourier basis). Optionally controlled."
    m = len(b)
    for k in range(m):
        ang = math.remainder(2 * np.pi * c * 2**k / 2**m, 2 * np.pi)
        if abs(ang) < 1e-12:
            continue
        if not ctrls:         qc.p(ang, b[k])
        elif len(ctrls) == 1: qc.cp(ang, ctrls[0], b[k])
        else:                 qc.mcp(ang, list(ctrls), b[k])


def phi_add_mod(qc, b, anc, c, N, c1, c2):
    "Doubly controlled Φ(b) → Φ((b + c) mod N), for b, c < N. Beauregard Fig. 5."
    m = len(b)
    qft, iqft = QFTGate(m), QFTGate(m).inverse()
    phi_add(qc, b, c, (c1, c2))
    phi_add(qc, b, -N)
    qc.append(iqft, b); qc.cx(b[m - 1], anc); qc.append(qft, b)
    phi_add(qc, b, N, (anc,))
    phi_add(qc, b, -c, (c1, c2))
    qc.append(iqft, b); qc.x(b[m - 1]); qc.cx(b[m - 1], anc); qc.x(b[m - 1]); qc.append(qft, b)
    phi_add(qc, b, c, (c1, c2))


def registers(n):
    return (QuantumRegister(1, "c"), QuantumRegister(n, "x"), QuantumRegister(n + 1, "b"), QuantumRegister(1, "anc"))


def cmult_mod(n, a, N):
    "|c>|x>|b> → |c>|x>|(b + a·x) mod N> when c = 1. Beauregard Fig. 6."
    c, x, b, anc = registers(n)
    qc = QuantumCircuit(c, x, b, anc)
    qc.append(QFTGate(n + 1), b)
    for i in range(n):
        phi_add_mod(qc, b, anc[0], (a * 2**i) % N, N, c[0], x[i])
    qc.append(QFTGate(n + 1).inverse(), b)
    return qc


def controlled_ua(n, a, N):
    "Genuine controlled |x> → |a·x mod N>, scratch qubits returned to 0. Beauregard Fig. 7."
    c, x, b, anc = registers(n)
    qc = QuantumCircuit(c, x, b, anc)
    qc.compose(cmult_mod(n, a, N), qc.qubits, inplace=True)
    for i in range(n):
        qc.cswap(c[0], x[i], b[i])
    qc.compose(cmult_mod(n, pow(a, -1, N), N).inverse(), qc.qubits, inplace=True)
    return qc


def shor_circuit(N, a):
    "Order finding: 2n+3 qubits, one recycled counting qubit, t = 2n rounds."
    n, t = N.bit_length(), 2 * N.bit_length()
    c, x, b, anc = registers(n)
    y = ClassicalRegister(t, "y")
    qc = QuantumCircuit(c, x, b, anc, y)
    qc.x(x[0])
    for k in range(t):
        qc.reset(c[0]); qc.h(c[0])
        aj = pow(a, 2**(t - 1 - k), N)
        if aj != 1:
            qc.compose(controlled_ua(n, aj, N), qc.qubits, inplace=True)
        for l in range(k):
            with qc.if_test((y[l], 1)):
                qc.p(-2 * np.pi / 2**(k - l + 1), c[0])
        qc.h(c[0]); qc.measure(c[0], y[k])
    return qc
