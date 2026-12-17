"""Break a toy RSA key end to end with Shor's algorithm.

    uv run python break_rsa.py --bits 10                 # GPU simulator (Apple silicon)
    uv run python break_rsa.py --bits 8 --backend aer    # Qiskit Aer on the CPU

Alice makes a key and encrypts a message. Eve gets only (N, e, ciphertext), runs Shor's algorithm
(random a → quantum order finding → continued fractions → gcd), rebuilds the private key and decrypts.
Results are written to results/rsa_<bits>bit.json.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import platform
import random
import subprocess
import time
from fractions import Fraction
from pathlib import Path

# Alice's toy keys: two primes of similar size, N with exactly `bits` bits
KEYS = {8: (11, 13), 9: (19, 23), 10: (29, 31), 11: (37, 53), 12: (61, 67), 13: (79, 103)}
E = 65537                                   # the public exponent real RSA uses


def order_from_measurement(y: int, t: int, a: int, N: int, max_multiple: int = 16) -> int | None:
    """Continued fractions of y/2^t → denominator d → smallest k·d with a^(k·d) = 1 mod N."""
    if y == 0:
        return None
    d = Fraction(y, 2**t).limit_denominator(N - 1).denominator
    return next((k * d for k in range(1, max_multiple + 1) if pow(a, k * d, N) == 1), None)


def factors_from_order(a: int, r: int | None, N: int) -> tuple[int, int] | None:
    if r is None or r % 2:
        return None
    h = pow(a, r // 2, N)
    if h == N - 1:
        return None
    g = next((g for g in (math.gcd(h - 1, N), math.gcd(h + 1, N)) if 1 < g < N), None)
    return tuple(sorted((g, N // g))) if g else None


def machine() -> dict:
    info = {"os": platform.platform(), "cpu_cores": os.cpu_count()}
    try:
        info["chip"] = subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True).stdout.strip()
        info["ram_gb"] = int(subprocess.run(["sysctl", "-n", "hw.memsize"], capture_output=True, text=True).stdout) // 2**30
        sp = subprocess.run(["system_profiler", "SPDisplaysDataType"], capture_output=True, text=True).stdout
        info["gpu_cores"] = next((int(l.split(":")[1]) for l in sp.splitlines() if "Total Number of Cores" in l), None)
    except (OSError, ValueError):
        pass
    return info


def make_shot(backend: str, N: int):
    """Return shot(a, rng) -> y for the chosen simulator."""
    n = N.bit_length()
    if backend == "gpu":
        import shor_gpu
        sim = shor_gpu.ShorSim(N)

        def shot(a, rng):
            t0 = time.perf_counter()
            return sim.shot(a, rng, lambda k, t: print(f"\r    round {k:>2}/{t}  {time.perf_counter() - t0:7.1f} s", end="", flush=True))
        return shot

    import shor_qiskit
    from qiskit import transpile
    from qiskit_aer import AerSimulator
    aer, cache = AerSimulator(), {}

    def shot(a, rng):
        if a not in cache:
            cache[a] = transpile(shor_qiskit.shor_circuit(N, a), aer, optimization_level=0)
        mem = aer.run(cache[a], shots=1, memory=True, seed_simulator=rng.randrange(2**31)).result().get_memory()
        return int(mem[0], 2)
    return shot


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bits", type=int, default=8, choices=sorted(KEYS))
    ap.add_argument("--backend", choices=["gpu", "aer"], default="gpu")
    ap.add_argument("--message", default="SHIP PQ FIRST")
    ap.add_argument("--seed", type=int, default=7)
    args = ap.parse_args()

    # ── Alice ──
    p, q = KEYS[args.bits]
    N, phi = p * q, (p - 1) * (q - 1)
    d = pow(E, -1, phi)
    # With a toy N, a character can share a factor with N by chance, and then gcd(c, N) gives the key away without
    # any quantum computer. With 2048-bit keys that chance is negligible; here Alice just checks.
    assert all(math.gcd(ord(ch), N) == 1 for ch in args.message), "choose a message whose characters share no factor with N"
    ciphertext = [pow(ord(ch), E, N) for ch in args.message]
    print(f"Alice: N = {N} ({N.bit_length()}-bit), e = {E}, message encrypted one character per block")
    print(f"Eve sees: N = {N}, e = {E}, ciphertext = {ciphertext}\n")
    del p, q, phi, d                        # Eve's code below never sees them

    # ── Eve ──
    n, t = N.bit_length(), 2 * N.bit_length()
    print(f"Shor's algorithm: {2 * n + 3}-qubit circuit, {t} measurement rounds per shot, backend = {args.backend}")
    rng = random.Random(args.seed)
    shot = make_shot(args.backend, N)
    log, tried, factors = [], set(), None
    t_start = time.perf_counter()
    while not factors:
        a = rng.randrange(2, N - 1)
        if a in tried or math.gcd(a, N) > 1:
            continue                        # a lucky gcd would factor N classically; skip so the quantum part does the work
        tried.add(a)
        dens = []
        for s in range(3):
            t0 = time.perf_counter()
            y = shot(a, rng)
            dt = time.perf_counter() - t0
            r = order_from_measurement(y, t, a, N)
            if r is None and dens:          # combine with earlier shots of the same a: lcm of denominators
                d0 = Fraction(y, 2**t).limit_denominator(N - 1).denominator
                r = next((m for m in (math.lcm(d0, x) for x in dens) if m < N and pow(a, m, N) == 1), None)
            dens.append(Fraction(y, 2**t).limit_denominator(N - 1).denominator)
            factors = factors_from_order(a, r, N)
            why = ("factors found" if factors else "no period from this y" if r is None
                   else "odd period, new a" if r % 2 else "a^(r/2) = -1 mod N, new a")
            print(f"\r  a = {a:>5}  shot {s + 1}: y = {y:>9}  y/2^{t} ≈ {str(Fraction(y, 2**t).limit_denominator(N - 1)):>11}"
                  f"  r = {str(r):>5}  {why}  [{dt:.1f} s]")
            log.append(dict(a=a, y=y, r=r, outcome=why, seconds=round(dt, 1)))
            if factors or r is not None:
                break
    attack_s = time.perf_counter() - t_start

    p_found, q_found = factors
    d_found = pow(E, -1, (p_found - 1) * (q_found - 1))
    plain = "".join(chr(pow(c, d_found, N)) for c in ciphertext)
    print(f"\nperiod r = {r} → N = {N} = {p_found} × {q_found} → d = {d_found}")
    print(f"decrypted: {plain!r}")
    print(f"total: {attack_s:.0f} s ({attack_s / 60:.1f} min), {len(log)} shot(s), {len(tried)} value(s) of a")

    out = Path("results") / f"rsa_{n}bit.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(dict(
        N=N, bits=n, e=E, qubits=2 * n + 3, rounds_per_shot=t, backend=args.backend, seed=args.seed,
        message=args.message, ciphertext=ciphertext, shots=log, period=r, factors=factors, d=d_found,
        decrypted=plain, attack_seconds=round(attack_s, 1), machine=machine(),
        when=time.strftime("%Y-%m-%d %H:%M %Z")), indent=2))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
