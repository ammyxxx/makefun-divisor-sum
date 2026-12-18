# SPDX-License-Identifier: MIT
"""Self-tests for ../main.py.  Run:  python3 tests/run_tests.py [--perf]

Correctness checks use independent methods (brute-force divisor
enumeration, trial-division factorisation, and factorisations verified
by multiplying back and testing each factor with a separate
Miller-Rabin implementation using the first twelve prime bases).
--perf additionally times worst-case-shaped batches of 128 values.
"""

import math
import os
import random
import subprocess
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import main  # noqa: E402

MAX_X = 4611686018427387903  # 2**62 - 1


def brute_sigma(n):
    return sum(d for d in range(1, n + 1) if n % d == 0)


def trial_factorize(n):
    factors = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            factors[d] = factors.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        factors[n] = factors.get(n, 0) + 1
    return factors


def sigma_from_factors(factors):
    result = 1
    for p, e in factors.items():
        result *= (p ** (e + 1) - 1) // (p - 1)
    return result


def is_prime_ref(n):
    """Independent deterministic Miller-Rabin for n < 2**64."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def check_factorization(n, factors):
    """Verify a claimed factorisation, then compare sigma."""
    product = 1
    for p, e in factors.items():
        assert is_prime_ref(p), f"{p} claimed prime but is not"
        product *= p ** e
    assert product == n, f"factors multiply to {product}, not {n}"
    expected = sigma_from_factors(factors)
    got = main.sigma(n)
    assert got == expected, f"sigma({n}) = {got}, expected {expected}"


def test_small_bruteforce():
    for n in range(2, 501):
        assert main.sigma(n) == brute_sigma(n), n
    # Known values.
    assert main.sigma(6) == 12
    assert main.sigma(12) == 28
    assert main.sigma(28) == 56
    assert main.sigma(496) == 992


def test_random_vs_trial_division():
    rng = random.Random(20261218)
    for _ in range(300):
        n = rng.randrange(2, 10 ** 7)
        assert main.sigma(n) == sigma_from_factors(trial_factorize(n)), n
    # Smooth / highly composite shapes.
    for _ in range(100):
        n = 1
        for p in (2, 3, 5, 7, 11, 13):
            n *= p ** rng.randrange(0, 8)
            if n > MAX_X:
                break
        if 2 <= n <= MAX_X:
            assert main.sigma(n) == sigma_from_factors(trial_factorize(n)), n


def test_large_known():
    # Mersenne prime 2**61 - 1.
    p61 = 2305843009213693951
    check_factorization(p61, {p61: 1})
    # Largest allowed input, 2**62 - 1 = (2**31 - 1)(2**31 + 1).
    check_factorization(MAX_X, {3: 1, 715827883: 1, 2147483647: 1})
    # Square of the Mersenne prime 2**31 - 1.
    check_factorization(2147483647 ** 2, {2147483647: 2})
    # Prime powers.
    check_factorization(2 ** 61, {2: 61})
    check_factorization(3 ** 38, {3: 38})
    check_factorization(1000003 ** 3, {1000003: 3})
    check_factorization(999999937 ** 2, {999999937: 2})
    # Balanced semiprime from two ~31-bit primes.
    check_factorization(2147483647 * 2147483629,
                        {2147483647: 1, 2147483629: 1})
    # Unbalanced semiprime: small factor, large prime cofactor.
    check_factorization(1009 * 2305843009213693951,
                        {1009: 1, 2305843009213693951: 1})
    # Three ~20-bit primes.
    check_factorization(999983 * 999979 * 999961,
                        {999983: 1, 999979: 1, 999961: 1})
    # Carmichael numbers and strong pseudoprimes to small bases.
    for n in (561, 1105, 41041, 3215031751, 3825123056546413051):
        assert not main.is_prime(n), n
        assert main.sigma(n) == sigma_from_factors(trial_factorize(n)) \
            if n < 10 ** 7 else main.sigma(n) > n + 1


def test_random_large_constructed():
    rng = random.Random(987654321)

    def rand_prime(bits):
        while True:
            x = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
            if is_prime_ref(x):
                return x

    for _ in range(40):
        p, q = rand_prime(31), rand_prime(31)
        factors = {p: 1}
        factors[q] = factors.get(q, 0) + 1
        check_factorization(p * q, factors)
    for _ in range(20):
        p = rand_prime(62)
        check_factorization(p, {p: 1})
    for _ in range(20):
        p = rand_prime(20)
        check_factorization(p ** 3, {p: 3})


def test_stdin_stdout():
    values = [2, 6, 12, 2305843009213693951, MAX_X, 2 ** 61]
    payload = f"{len(values)}\n" + "\n".join(map(str, values)) + "\n"
    here = os.path.dirname(os.path.abspath(__file__))
    proc = subprocess.run(
        [sys.executable, os.path.join(here, "..", "main.py")],
        input=payload, capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stderr
    got = [int(line) for line in proc.stdout.split()]
    expected = [main.sigma(v) for v in values]
    assert got == expected, (got, expected)
    # N = 1 edge case.
    proc = subprocess.run(
        [sys.executable, os.path.join(here, "..", "main.py")],
        input="1\n2\n", capture_output=True, text=True, timeout=60)
    assert proc.stdout == "3\n", repr(proc.stdout)


def smooth_batch(rng):
    values = []
    while len(values) < 128:
        v = (2 ** rng.randrange(20, 40) * 3 ** rng.randrange(0, 15)
             * 5 ** rng.randrange(0, 8) * 7 ** rng.randrange(0, 6))
        if v <= MAX_X:
            values.append(v)
    return values


def perf():
    rng = random.Random(424242)

    def rand_prime(bits):
        while True:
            x = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
            if is_prime_ref(x):
                return x

    batches = {
        "128 balanced semiprimes (~31-bit factors)":
            [rand_prime(31) * rand_prime(31) for _ in range(128)],
        "128 primes (~62-bit)":
            [rand_prime(62) for _ in range(128)],
        "128 prime squares (~31-bit prime)":
            [rand_prime(31) ** 2 for _ in range(128)],
        "128 smooth composites": smooth_batch(rng),
        "128 unbalanced semiprimes (20-bit x 42-bit)":
            [rand_prime(20) * rand_prime(42) for _ in range(128)],
    }
    for name, values in batches.items():
        values = [v for v in values if v <= MAX_X]
        start = time.perf_counter()
        out = main.solve(values)
        elapsed = time.perf_counter() - start
        assert len(out) == len(values)
        print(f"{name}: n={len(values)}  {elapsed:.3f}s  "
              f"({elapsed / len(values) * 1000:.2f} ms/value)")


if __name__ == "__main__":
    test_small_bruteforce()
    print("small brute-force: ok")
    test_random_vs_trial_division()
    print("random vs trial division: ok")
    test_large_known()
    print("large known cases: ok")
    test_random_large_constructed()
    print("random large constructed: ok")
    test_stdin_stdout()
    print("stdin/stdout: ok")
    if "--perf" in sys.argv:
        perf()
    print("all tests passed")
