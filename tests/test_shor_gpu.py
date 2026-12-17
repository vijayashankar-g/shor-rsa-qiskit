"""The GPU simulator must reproduce the notebook's Qiskit circuit exactly.

The Qiskit builders are loaded straight from shor_breaks_rsa.ipynb, so the test compares against
the circuit readers actually see.
"""
import json
import math
import random
from pathlib import Path

import numpy as np
import pytest

mx = pytest.importorskip("mlx.core")
import shor_gpu  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def nb():
    ns: dict = {}
    exec("import math, numpy as np\nfrom fractions import Fraction\n"
         "from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister\n"
         "from qiskit.circuit.library import QFTGate", ns)
    cells = json.loads((ROOT / "shor_breaks_rsa.ipynb").read_text())["cells"]
    for c in cells:
        src = "".join(c["source"])
        if c["cell_type"] == "code" and any(f"def {f}(" in src for f in
                                            ("order_from_measurement", "phi_add", "shor_circuit")):
            exec(src.split("\n# The idea")[0].split("\nqc15")[0], ns)
    return ns


@pytest.mark.parametrize("N,a", [(21, 2), (35, 3), (15, 7)])
def test_controlled_multiplier_matches_qiskit(nb, N, a):
    from qiskit.quantum_info import Statevector
    n = N.bit_length()
    rng = np.random.default_rng(N)
    psi = rng.normal(size=2 ** (2 * n + 3)) + 1j * rng.normal(size=2 ** (2 * n + 3))
    psi /= np.linalg.norm(psi)
    want = Statevector(psi).evolve(nb["controlled_ua"](n, a, N)).data
    sim = shor_gpu.ShorSim(N)
    got = sim.to_qiskit(sim.apply(sim.from_qiskit(psi), shor_gpu.controlled_ua_ops(a, N)))
    assert np.max(np.abs(got - want)) < 1e-4


def test_n15_peaks_are_exact():
    sim = shor_gpu.ShorSim(15)
    rng = random.Random(1)
    ys = {sim.shot(7, rng) for _ in range(40)}
    assert ys <= {0, 64, 128, 192} and len(ys) == 4


def test_factors_143(nb):
    sim = shor_gpu.ShorSim(143)
    y = sim.shot(2, random.Random(3))
    r = nb["order_from_measurement"](y, 16, 2, 143)
    assert nb["factors_from_order"](2, r, 143) == (11, 13)


def test_module_matches_notebook(nb):
    from qiskit.quantum_info import Statevector
    import shor_qiskit
    rng = np.random.default_rng(0)
    psi = rng.normal(size=2**13) + 1j * rng.normal(size=2**13)
    psi = Statevector(psi / np.linalg.norm(psi))
    assert psi.evolve(shor_qiskit.controlled_ua(5, 2, 21)).equiv(psi.evolve(nb["controlled_ua"](5, 2, 21)))
