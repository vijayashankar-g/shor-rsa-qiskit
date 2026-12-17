# How Shor's algorithm breaks RSA

This page explains the whole attack with as little quantum mechanics as possible. If you can follow modular arithmetic
("clock arithmetic"), you can follow all of it. The notebook runs every step.

## 1. RSA in one minute

| Step | Formula | Toy example |
|---|---|---|
| Pick two secret primes | $p, q$ | $p = 11,\ q = 13$ |
| Publish the modulus | $N = p \cdot q$ | $N = 143$ |
| Publish an exponent | $e$, with $\gcd(e, (p-1)(q-1)) = 1$ | $e = 65537$ |
| Keep the private exponent | $d = e^{-1} \bmod (p-1)(q-1)$ | $d = 113$ |
| Encrypt a number $m < N$ | $c = m^e \bmod N$ | $\text{“S”} = 83 \to 83^{65537} \bmod 143 = 96$ |
| Decrypt | $m = c^d \bmod N$ | |

Computing $d$ needs $(p-1)(q-1)$, and that needs $p$ and $q$. **Whoever can factor $N$ can compute $d$.** That's the only thing standing
between an attacker and the plaintext.

## 2. Why factoring is hard for a normal computer

The obvious method, trying every divisor up to $\sqrt N$, takes about $2^{n/2}$ steps for an $n$-bit number. Every extra bit makes it
about 1.4 times slower. The best known method, the general number field sieve, is much faster but still grows faster than any polynomial:

$$\exp\!\left( (64/9)^{1/3} (\ln N)^{1/3} (\ln \ln N)^{2/3} \right)$$

The largest RSA number factored in public is RSA-250 (829 bits, 2020), which took about 2,700 CPU-core-years. RSA-2048 is far beyond that.

## 3. Shor's trick: turn factoring into finding a period

Pick a random $a$ between 2 and $N-2$. (If $\gcd(a, N) > 1$ you got lucky and already have a factor.) Compute the powers of $a$ modulo $N$:

$$a^0, a^1, a^2, \dots \pmod N$$

There are only $N$ possible remainders, so the sequence must repeat. Because $\gcd(a, N) = 1$ it returns to 1, and the smallest $r > 0$ with

$$a^r \equiv 1 \pmod N$$

is called the **order** (or **period**) of $a$. If $r$ is even, write $a^r - 1$ as a difference of squares:

$$a^r - 1 = (a^{r/2} - 1)(a^{r/2} + 1) \equiv 0 \pmod N$$

So $N$ divides the product. If $N$ doesn't divide either bracket on its own (that is, $a^{r/2} \not\equiv -1$), then each bracket contains
one of the prime factors, and a greatest-common-divisor computation pulls it out:

$$p = \gcd(a^{r/2} - 1,\ N), \qquad q = \gcd(a^{r/2} + 1,\ N)$$

$\gcd$ is Euclid's algorithm: fast even for 2048-bit numbers.

**Worked example, N = 15, a = 7.**

| $x$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| $7^x \bmod 15$ | 1 | 7 | 4 | 13 | **1** | 7 | 4 |

The period is $r = 4$. $7^2 = 49$, $\gcd(48, 15) = 3$ and $\gcd(50, 15) = 5$. So $15 = 3 \times 5$.

**When it fails.** If $r$ is odd, or $a^{r/2} \equiv -1 \pmod N$, this $a$ doesn't help, so pick another. For $N = pq$ at least half of all
$a$ work, so a few tries are enough. In the 13-bit run the first $a$ worked.

**Why this doesn't help a normal computer.** For a 2048-bit $N$, $r$ can be almost as large as $N$. Listing powers until they repeat is
even slower than trial division. Shor's insight was that this specific problem, finding a period, is exactly what a quantum computer is good at.

## 4. The quantum part: finding the period

This is the one step that needs a quantum computer. Here's what happens, in plain terms first and then with the formula.

**Plain terms.**
1. **Superposition.** A register of $t$ qubits can hold all numbers $0 \dots 2^t - 1$ at once, each with an *amplitude* (a complex number;
   its squared size is the probability of measuring that number).
2. **Compute in superposition.** The circuit multiplies by $a$ under the control of each qubit, which leaves the work register holding
   $a^x \bmod N$ alongside every $x$. One pass through the circuit computes all of them.
3. **Interference.** You can't read all the values: a measurement returns just one. But the values repeat with period $r$, and a
   **quantum Fourier transform** (the quantum version of the FFT that finds the frequency in a sound wave) makes the amplitudes of
   outcomes that fit the period reinforce each other and the rest cancel out.
4. **Measure.** The result is a number $y$ that sits near a multiple of $2^t / r$.

**The formula.** With $t = 2n$ counting qubits, the measured value $y$ satisfies, with high probability,

$$\left| \frac{y}{2^t} - \frac{s}{r} \right| \le \frac{1}{2^{t+1}}$$

for a random whole number $s$ between $0$ and $r-1$. When $r$ divides $2^t$ the peaks are exact. For $N = 15$ and $t = 8$ the outcomes are
$0, 64, 128, 192$, which are $256 \cdot s/4$:

![Measured outcomes for N = 15](images/histogram_n15.png)

**Why $t = 2n$?** Two different fractions with denominators below $N$ differ by at least $1/N^2$. With $2^t \ge N^2$ the measurement is
precise enough to single out the right fraction.

**One recycled counting qubit.** The textbook circuit has $t$ counting qubits. This repo uses the semiclassical version
(Griffiths and Niu 1996): one counting qubit is measured and reset $t$ times, and each measurement result adjusts a phase in the later rounds.
The output distribution is identical, and the circuit needs $2n + 3$ qubits instead of about $4n$.

## 5. Back to classical: continued fractions

The measurement gives $y / 2^t$, a fraction close to $s / r$. The continued-fraction algorithm writes a number as

$$\frac{y}{2^t} = a_0 + \cfrac{1}{a_1 + \cfrac{1}{a_2 + \cdots}}$$

and cutting it off early gives the best simple fractions that approximate it (the *convergents*). The first convergent with a
denominator below $N$ that's close enough is $s / r$ in lowest terms.

**From the 13-bit run:** $y = 3{,}390{,}870$ and $2^{26} = 67{,}108{,}864$.

$$\frac{3{,}390{,}870}{67{,}108{,}864} = 0.050528\ldots \approx \frac{67}{1326}$$

Check: $2654^{1326} \bmod 8137 = 1$, so $r = 1326$. If $s$ and $r$ share a factor, the fraction comes out in lowest terms with a smaller
denominator; the code then tries small multiples of it.

## 6. Finishing the job

From $r = 1326$: $h = 2654^{663} \bmod 8137 = 4739$, then $\gcd(4738, 8137) = 103$ and $\gcd(4740, 8137) = 79$.
Then $d = 65537^{-1} \bmod (78 \cdot 102) = 4157$, and $c^d \bmod N$ decrypts every block: `SHIP PQ FIRST`.

## 7. What each step costs

| Step | Who does it | Cost for an $n$-bit $N$ |
|---|---|---|
| Pick $a$, check $\gcd$ | classical | microseconds |
| Find the period $r$ | **quantum** | $2n + 3$ qubits, about $n^3$ to $n^4$ gates |
| Continued fractions | classical | microseconds |
| $\gcd(a^{r/2} \pm 1, N)$ | classical | microseconds |
| Private key, decrypt | classical | microseconds |

For RSA-2048 the quantum step would need 4,099 *perfect* qubits with this construction. Real qubits make errors, so they need error correction,
and the current best estimate is under a million physical qubits for under a week (Gidney 2025).

Next: [how the circuit is built](the-circuit.md).
