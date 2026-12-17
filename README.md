# Breaking RSA with Shor's algorithm

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/vijayashankar-g/shor-rsa-qiskit/blob/main/shor_breaks_rsa.ipynb)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

This repository runs Shor's algorithm as a real quantum circuit and uses it to break small RSA keys end to end:
public key in, private key and decrypted message out. You can run it yourself in a browser.

The biggest key broken here is **13 bits**, with a **29-qubit** circuit that has **750,976 CNOT gates** per run.
It took **17.6 minutes** on a Mac mini, simulated on the GPU:

```text
Eve sees: N = 8137, e = 65537, ciphertext = [2254, 2609, 4765, 5136, 8028, 5136, ...]
Shor's algorithm: 29-qubit circuit, 26 measurement rounds per shot, backend = gpu
  a =  2654  shot 1: y =   3390870  y/2^26 ≈     67/1326  r =  1326  factors found  [1055.4 s]

period r = 1326 → N = 8137 = 79 × 103 → d = 4157
decrypted: 'SHIP PQ FIRST'
```

The algorithm and circuit are published work (Shor 1994, Beauregard 2003). This repository is a complete, runnable implementation of them.

**This is a toy key.** Real RSA keys are 2048 bits. Nobody can break those today, on a simulator or on real quantum hardware.
The point is to see exactly *how* a quantum computer would do it, and why RSA has a deadline (see [What this means](#what-this-means)).

---

## The whole attack on one page

![Shor's algorithm, step by step, with the numbers from the 13-bit run](docs/images/flow.png)

Only **step 2** needs a quantum computer. Everything else is school-level arithmetic that a laptop does in microseconds.
Shor's contribution (1994) was to show that *factoring* can be turned into *finding a period*, and that a quantum computer can find periods efficiently.

```mermaid
flowchart TD
    A["Public key: N, e"] --> B["Pick a random a<br/>with gcd(a, N) = 1"]
    B --> C["QUANTUM: find the period r of a^x mod N<br/>(phase estimation + quantum Fourier transform)"]
    C --> D["Classical: continued fractions turn the measurement y into r"]
    D --> E{"r even and<br/>a^(r/2) ≠ −1 mod N?"}
    E -- "no: pick another a" --> B
    E -- yes --> F["p, q = gcd(a^(r/2) ± 1, N)"]
    F --> G["d = e⁻¹ mod (p−1)(q−1)"]
    G --> H["Decrypt the message"]
    classDef quantum fill:#f5f3ff,stroke:#7c3aed,stroke-width:2px;
    class C quantum;
```

## How it works, in five ideas

You don't need any quantum background. Each idea is explained properly in [docs/how-shor-works.md](docs/how-shor-works.md).

**1. RSA's security is one hard problem.** Anyone can see the public key $N = p \times q$. If you can split $N$ into $p$ and $q$,
you can compute the private key $d = e^{-1} \bmod (p-1)(q-1)$ and read everything. For a 2048-bit $N$, the best classical algorithm
(the general number field sieve) would need longer than the age of the universe.

**2. Factoring can be turned into finding a period.** Pick any $a$ and look at $a^1, a^2, a^3, \dots \bmod N$. The sequence repeats
with some period $r$, so $a^r \equiv 1 \pmod N$. Rearranging gives

$$(a^{r/2} - 1)(a^{r/2} + 1) \equiv 0 \pmod N,$$

so $N$ shares a factor with $a^{r/2} - 1$ or $a^{r/2} + 1$, and one $\gcd$ finds it. Example with $N = 15$, $a = 7$:
the powers go $7, 4, 13, 1, 7, 4, \dots$ so $r = 4$, and $\gcd(7^2 - 1, 15) = 3$, $\gcd(7^2 + 1, 15) = 5$.

**3. Finding the period is the hard part.** For a 2048-bit $N$ the period can be almost as large as $N$ itself. Listing powers until they repeat
would take about $2^{2048}$ steps, and no known classical shortcut is better than factoring directly.

**4. A quantum computer finds periods by interference.** With $t$ qubits in superposition, the circuit computes $a^x \bmod N$ for every $x$ from $0$ to $2^t - 1$
in one pass. A quantum Fourier transform (the quantum version of the FFT that finds the beat in a piece of music) makes the outcomes that
match the period add up and the rest cancel. Measuring gives a number $y$ close to a multiple of $2^t / r$:

$$\frac{y}{2^t} \approx \frac{s}{r} \quad \text{for some whole number } s.$$

![Measured outcomes for N = 15](docs/images/histogram_n15.png)

**5. Continued fractions recover $r$.** The fraction $y / 2^t$ is a very good approximation of $s / r$, and the continued-fraction algorithm
finds the simplest fraction close to it. In the 13-bit run: $3{,}390{,}870 / 2^{26} \approx 67/1326$, so $r = 1326$.

## The circuit

The circuit follows Beauregard (2003). It's built only from $N$ and $a$; nothing in it uses $p$ or $q$. Many online demos skip this and
hard-code the answer into the circuit (see [the note on shortcuts](docs/the-circuit.md#a-note-on-shortcuts)). For an $n$-bit $N$:

| Register | Qubits | Job |
|---|---|---|
| `c` | 1 | the counting qubit, measured and reused $2n$ times |
| `x` | $n$ | holds $a^x \bmod N$ in superposition |
| `b` | $n + 1$ | scratch space for the arithmetic, returned to 0 |
| `anc` | 1 | overflow flag for modular addition |

That's $2n + 3$ qubits in total. One round of the 13-bit circuit looks like this; the big box is one controlled multiplication by $a^{2^j} \bmod N$:

![One round of the 29-qubit circuit](docs/images/one_round_n8137.png)

Each box is built from 26 modular adders, and each modular adder looks like this at gate level
(controlled phase rotations, quantum Fourier transforms and one CNOT into the overflow qubit):

![A Beauregard modular adder at gate level](docs/images/modular_adder.png)

Details: [docs/the-circuit.md](docs/the-circuit.md).

## Results on a Mac mini (Apple M4 Pro, 14 CPU cores, 20-core GPU, 64 GB)

| Key | $N$ | Qubits | CNOTs per shot | Qiskit Aer, 14 CPU cores | GPU simulator |
|---|---|---|---|---|---|
| 8-bit | 143 = 11 × 13 | 19 | 132,780 | 10 s | 0.1 s |
| 9-bit | 437 = 19 × 23 | 21 | 204,570 | 38 s | 0.5 s |
| 10-bit | 899 = 29 × 31 | 23 | 292,264 | 188 s | 2.5 s |
| 11-bit | 1961 = 37 × 53 | 25 | 414,636 | | 12 s |
| 12-bit | 4087 = 61 × 67 | 27 | 561,150 | | 90 s |
| 13-bit | 8137 = 79 × 103 | 29 | 750,976 | | **17.6 min** |

A **shot** is one complete run of the circuit, giving one measured $y$. In every run above, one shot was enough to recover $r$.

![Qubits, gates and simulation time by key size](docs/images/scaling.png)

The gate count grows slowly (polynomially). The simulation time grows about 5× per extra bit because a classical computer has to store
$2^{\text{qubits}}$ numbers: 29 qubits is 4 GB, and 31 qubits would be 16 GB plus working space. **That wall belongs to the simulator, not to the algorithm.**
A real quantum computer doesn't store those numbers. Its limit is noise.

How the GPU simulator gets a 75× speedup over Qiskit Aer while running the same circuit, and how it's checked against Qiskit:
[docs/fast-simulation.md](docs/fast-simulation.md).

## Run it yourself

**In a browser (nothing to install):** open the notebook in [Google Colab](https://colab.research.google.com/github/vijayashankar-g/shor-rsa-qiskit/blob/main/shor_breaks_rsa.ipynb)
and choose *Runtime → Run all*. The default 8-bit key takes a minute or two on Colab's free tier.

**On your machine** (Python 3.11+, [uv](https://docs.astral.sh/uv/)):

```bash
git clone https://github.com/vijayashankar-g/shor-rsa-qiskit.git
cd shor-rsa-qiskit
uv sync                                          # or: pip install -r requirements.txt
uv run jupyter lab shor_breaks_rsa.ipynb          # the tutorial

uv run python break_rsa.py --bits 8 --backend aer   # Qiskit Aer on the CPU, any OS
uv run python break_rsa.py --bits 12                 # GPU simulator, Apple-silicon Macs
uv run python break_rsa.py --bits 13                 # ~17 min on an M4 Pro; needs ~16 GB free memory
uv run pytest                                        # GPU simulator vs Qiskit
```

## What's in this repository

```text
shor-rsa-qiskit/
├── shor_breaks_rsa.ipynb      Start here: the tutorial, from RSA to the decrypted message (Colab-ready)
├── break_rsa.py               The whole attack from the command line; writes results/rsa_<bits>bit.json
├── shor_qiskit.py             The quantum circuit in Qiskit (Beauregard, 2n+3 qubits)
├── shor_gpu.py                A fast simulator of the same circuit for Apple-silicon GPUs (MLX)
├── docs/
│   ├── how-shor-works.md      The math, step by step, with worked examples
│   ├── the-circuit.md         Adder → modular adder → multiplier → order finding
│   ├── fast-simulation.md     How the GPU simulator works and how it's verified
│   └── images/                Diagrams used in the docs
├── results/                   Measured runs (JSON) and gate counts
├── scripts/                   Benchmark and figure scripts
└── tests/                     Checks the GPU simulator against Qiskit
```

## What this means

- **The algorithm works**, and the circuit scales polynomially. The limit in this repo is the simulator.
- **RSA-2048 needs a large, error-corrected quantum computer.** The current estimate is fewer than a million noisy physical qubits running for under a week
  ([Gidney 2025](https://arxiv.org/abs/2505.15917)), down from 20 million in 2019. Today's machines have around a thousand noisy qubits and can't run circuits this long.
- **The risk starts before that machine exists.** Encrypted traffic recorded today can be decrypted later ("harvest now, decrypt later").
  Elliptic-curve cryptography falls to a variant of the same algorithm.
- **The replacements are ready.** NIST standardised ML-KEM (FIPS 203) for key exchange and ML-DSA (FIPS 204) and SLH-DSA (FIPS 205) for signatures in 2024.
  NIST IR 8547 deprecates RSA and ECC after 2030 and disallows them after 2035. Most browsers already use hybrid post-quantum key exchange.

## Sources

- P. W. Shor, *Polynomial-Time Algorithms for Prime Factorization and Discrete Logarithms on a Quantum Computer*, SIAM J. Comput. 26(5), 1997. [arXiv:quant-ph/9508027](https://arxiv.org/abs/quant-ph/9508027)
- S. Beauregard, *Circuit for Shor's algorithm using 2n+3 qubits*, 2003. [arXiv:quant-ph/0205095](https://arxiv.org/abs/quant-ph/0205095)
- T. G. Draper, *Addition on a Quantum Computer*, 2000. [arXiv:quant-ph/0008033](https://arxiv.org/abs/quant-ph/0008033)
- R. B. Griffiths, C.-S. Niu, *Semiclassical Fourier Transform for Quantum Computation*, PRL 76, 1996. [arXiv:quant-ph/9511007](https://arxiv.org/abs/quant-ph/9511007)
- J. A. Smolin, G. Smith, A. Vargo, *Oversimplifying quantum factoring*, Nature 499, 2013. [arXiv:1301.7007](https://arxiv.org/abs/1301.7007)
- C. Gidney, *How to factor 2048 bit RSA integers with less than a million noisy qubits*, 2025. [arXiv:2505.15917](https://arxiv.org/abs/2505.15917)
- NIST IR 8547, *Transition to Post-Quantum Cryptography Standards*. [csrc.nist.gov/pubs/ir/8547/final](https://csrc.nist.gov/pubs/ir/8547/final)

## License

MIT, see [LICENSE](LICENSE). Written by Vijay Ganesan.
