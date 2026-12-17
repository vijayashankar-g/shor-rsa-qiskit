# How the circuit is built

The quantum step of Shor's algorithm needs one operation: **multiply a register by a constant, modulo N, controlled by a qubit**.

$$C\text{-}U_a : \quad |1\rangle|x\rangle \to |1\rangle|a \cdot x \bmod N\rangle, \qquad |0\rangle|x\rangle \to |0\rangle|x\rangle$$

Everything else (Hadamards, the Fourier transform, measurement) is small. This page builds $C\text{-}U_a$ from the ground up, following
Beauregard (2003). The code is in [`shor_qiskit.py`](../shor_qiskit.py) and §4 of the notebook.

## The layers

```mermaid
flowchart LR
    A["Draper adder<br/>add a constant<br/>(phase gates)"] --> B["Modular adder<br/>(b + c) mod N<br/>(5 adders, 4 QFTs, 1 flag qubit)"]
    B --> C["Controlled multiplier<br/>b + a·x mod N<br/>(n modular adders)"]
    C --> D["C-U_a<br/>x → a·x mod N<br/>(multiply, swap, un-multiply)"]
    D --> E["Order finding<br/>2n rounds of C-U<br/>+ measurement"]
```

### 1. Adding a constant with phases (Draper 2000)

Apply a quantum Fourier transform (QFT) to a register $b$ of $m$ qubits. In this "Fourier basis", adding a known constant $c$ is just a
rotation of each qubit:

$$\text{qubit } k \text{ gets the phase } \exp\!\left(2\pi i \cdot \frac{c \cdot 2^k}{2^m}\right)$$

No carries and no extra qubits: $m$ phase gates, each optionally controlled by other qubits. An inverse QFT brings the register back.

### 2. Adding modulo N

To get $(b + c) \bmod N$ for $b, c < N$, the circuit
1. adds $c$, then subtracts $N$;
2. checks whether the result went negative (its top bit is 1) and copies that into a flag qubit `anc`;
3. adds $N$ back if the flag is set;
4. **uncomputes the flag**: subtracts $c$, checks the sign again and flips `anc` back to 0, then adds $c$ again.

Step 4 matters. A quantum circuit has to leave scratch qubits exactly as it found them, or they stay entangled with the answer and ruin the interference.

![A Beauregard modular adder at gate level](images/modular_adder.png)

### 3. Multiplying

Write $x$ in binary: $x = \sum_i x_i 2^i$. Then

$$a \cdot x \bmod N = \sum_i x_i \cdot (a \cdot 2^i \bmod N) \bmod N$$

So the multiplier is $n$ modular additions of the constants $a \cdot 2^i \bmod N$, each controlled by bit $x_i$ and by the counting qubit.
The constants are computed classically from the public $N$ and $a$.

### 4. Multiplying in place

The multiplier leaves $x$ alone and writes $a \cdot x$ into $b$. To get $|a x\rangle$ in $x$ and $0$ in $b$:
1. $b \leftarrow b + a \cdot x \bmod N$
2. swap $x$ and $b$
3. $b \leftarrow b - a^{-1} \cdot x \bmod N$ (the inverse of a multiplier by $a^{-1} \bmod N$), which sets $b$ back to 0.

$a^{-1} \bmod N$ comes from the extended Euclidean algorithm, again using only public values.

### 5. Order finding

Round $k$ (of $t = 2n$) resets the counting qubit, applies a Hadamard, applies $C\text{-}U$ with $a^{2^{t-1-k}} \bmod N$ (computed classically by
repeated squaring), corrects its phase based on the bits already measured, applies a Hadamard and measures. One round of the 13-bit circuit:

![One round of the 29-qubit circuit](images/one_round_n8137.png)

## Size

| | 8-bit | 10-bit | 13-bit | RSA-2048 |
|---|---|---|---|---|
| Qubits ($2n + 3$) | 19 | 23 | 29 | 4,099 logical |
| Modular adders per shot ($4n^2$) | 256 | 400 | 676 | ~16.8 million |
| CNOTs per shot (measured) | 132,780 | 292,264 | 750,976 | |

Gate counts come from [`scripts/circuit_stats.py`](../scripts/circuit_stats.py) (Qiskit, transpiled to CNOT and single-qubit gates).
With the exact QFT used here the gate count grows like $n^4$; an approximate QFT brings it to about $n^3 \log n$. Gidney (2025) uses far more
efficient arithmetic, which is how RSA-2048 gets to under a million physical qubits.

## A note on shortcuts

Some published demonstrations "factor" larger numbers with very few qubits. They usually do one of two things:
- build the multiplier as a lookup table from all values of $a \cdot x \bmod N$, which needs more classical work than just factoring $N$; or
- choose $a$ (or the circuit) using the known factors.

Smolin, Smith and Vargo (2013) showed that with that kind of hindsight, one qubit and a coin flip "factor" any number. The circuit here
uses only $N$, $a$ and constants computed from them, which is why it costs hundreds of thousands of gates.

Next: [how the simulation is made fast](fast-simulation.md).
