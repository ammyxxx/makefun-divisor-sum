# SPDX-License-Identifier: MIT
"""Divisor Sum Sprint.

Input (stdin):
    N
    X_1
    ...
    X_N
with 1 <= N <= 128 and 2 <= X_i <= 4611686018427387903 (< 2**62).

Output: for each X_i, the sum of all its positive divisors, one per line.

Method (standard library only):
  1. Trial division by the primes <= 1000.  When there are enough input
     values, a single gcd against the primorial (product of those primes)
     first screens out numbers with no small factor, which is cheaper in
     C than a Python loop over 168 primes.
  2. Perfect-square check via math.isqrt (catches squares of large
     primes, which Pollard's rho would otherwise need ~sqrt(p) steps for).
  3. Deterministic Miller-Rabin for 64-bit integers
     (bases 2, 7, 61 below 4,759,123,141; Jim Sinclair's 7 bases below
     2**64).  The modular exponentiations run in C via built-in pow().
  4. Remaining hard composites: Pollard's p-1 in stages
     (B = 1000, 3000, 10000; each stage is one C-level pow() with the
     ratio of successive lcm(1..B) exponents, and solved numbers exit
     before paying for later stages) interleaved with Brent's variant of
     Pollard's rho (batched gcd, batch 128).  Rho phases run first up to
     a small radius so unbalanced semiprimes with a small factor are
     split before any p-1 work is spent on them; rho state is resumed,
     never restarted, after a p-1 stage.
  5. sigma from the prime factorisation: prod (p**(e+1) - 1) // (p - 1).

Repeated input values are answered from a cache.
"""

import math
import sys
from math import gcd, isqrt

_SMALL_LIMIT = 1000


def _sieve(limit):
    """All primes <= limit (bytearray sieve of Eratosthenes)."""
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            start = i * i
            bs[start:limit + 1:i] = b"\x00" * ((limit - start) // i + 1)
    return [i for i in range(2, limit + 1) if bs[i]]


_SMALL_PRIMES = _sieve(_SMALL_LIMIT)

# Product of the primes <= 1000, built lazily and only when there are
# enough values for the gcd screening to pay for its construction.
_PRIMORIAL = None

# Deterministic Miller-Rabin bases for n < 2**64 (Jim Sinclair).
_MR_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
# Deterministic for n < 4,759,123,141 (covers every cofactor that a
# balanced semiprime below 2**62 can split into).
_MR_BASES_SMALL = (2, 7, 61)
_MR_SMALL_LIMIT = 4759123141


def is_prime(n):
    """Deterministic primality test for n < 2**64."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    return _is_prime_screened(n)


def _is_prime_screened(n):
    """Miller-Rabin core; caller guarantees no prime factor <= 37."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    bases = _MR_BASES_SMALL if n < _MR_SMALL_LIMIT else _MR_BASES_64
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


# --------------------------------------------------------------------------
# Pollard p-1, staged.  _P1_RATIOS[i] is lcm(1..B_i) / lcm(1..B_{i-1})
# for B = (1000, 3000, 10000), so keeping a running value a and applying
# a = pow(a, ratio, n) stage by stage costs, in total, one exponentiation
# with a ~14447-bit exponent -- but numbers solved at an early stage
# never pay for the later ones.  Built lazily on first use so that
# prime/smooth-only inputs never pay the construction cost.
# --------------------------------------------------------------------------

_P1_BOUNDS = (1000, 3000, 10000)
_P1_RATIOS = None


def _p1_ratios():
    global _P1_RATIOS
    if _P1_RATIOS is None:
        primes = _sieve(_P1_BOUNDS[-1])
        ratios = []
        prev = 1
        for bound in _P1_BOUNDS:
            e = 1
            for p in primes:
                if p > bound:
                    break
                q = p
                while q * p <= bound:
                    q *= p
                e *= q
            ratios.append(e // prev)
            prev = e
        _P1_RATIOS = ratios
    return _P1_RATIOS


# --------------------------------------------------------------------------
# Brent's variant of Pollard's rho, one doubling phase at a time so the
# driver can interleave p-1 stages and resume rho where it left off.
# --------------------------------------------------------------------------

_RHO_BATCH = 128


def _rho_phase(n, y, r, c):
    """Run one Brent phase of radius r.

    Returns (g, y, x, ys): g == 1 means no factor found yet; 1 < g < n
    is a proper factor; g == n means the batched product hit both
    factors and the caller should backtrack from ys against x.
    """
    x = y
    for _ in range(r):
        y = (y * y + c) % n
    g = 1
    q = 1
    k = 0
    ys = y
    while k < r and g == 1:
        ys = y
        m = _RHO_BATCH if _RHO_BATCH < r - k else r - k
        for _ in range(m):
            y = (y * y + c) % n
            q = q * (x - y) % n
        g = gcd(q, n)
        k += m
    return g, y, x, ys


def _rho_backtrack(n, x, ys, c):
    """Replay the final batch step by step to isolate one factor.

    Returns a proper factor, or n if both factors collide on the same
    step (the caller then restarts rho with a different polynomial).
    """
    g = 1
    while g == 1:
        ys = (ys * ys + c) % n
        g = gcd(x - ys, n)
    return g


def _find_factor(n):
    """A proper factor of n.

    Precondition: n is composite, has no prime factor <= 1000, and is
    not a perfect square (the caller checks those cheaper cases first).
    """
    # (rho radius to reach before the stage, p-1 stage index).  Larger
    # n can afford deeper p-1 stages because rho's expected cost grows
    # like n**1/4; small n is split by rho alone.
    bits = n.bit_length()
    if bits > 56:
        schedule = ((128, 0), (512, 1), (2048, 2))
    elif bits > 48:
        schedule = ((128, 0), (512, 1))
    elif bits > 44:
        schedule = ((128, 0),)
    else:
        schedule = ()

    c = 1
    y = 2
    r = 1
    a = 2            # running p-1 base value
    p1_dead = False  # a reached 1 mod n: later stages cannot help
    idx = 0

    while True:
        if idx < len(schedule):
            limit, stage = schedule[idx]
            idx += 1
            while r <= limit:
                g, y, x, ys = _rho_phase(n, y, r, c)
                r <<= 1
                if g == 1:
                    continue
                if g < n:
                    return g
                g = _rho_backtrack(n, x, ys, c)
                if g < n:
                    return g
                # Pathological polynomial for this n: restart rho.
                c += 1
                y = 2
                r = 1
                break
            if not p1_dead:
                a = pow(a, _p1_ratios()[stage], n)
                g = gcd(a - 1, n)
                if 1 < g < n:
                    return g
                if g == n:
                    p1_dead = True
            continue

        # Schedule exhausted: plain Brent rho until it splits n.
        g, y, x, ys = _rho_phase(n, y, r, c)
        r <<= 1
        if g == 1:
            if r > 1 << 22:
                # Far beyond the expected collision radius for a factor
                # below 2**31; assume a bad polynomial and restart.
                c += 1
                y = 2
                r = 1
            continue
        if g < n:
            return g
        g = _rho_backtrack(n, x, ys, c)
        if g < n:
            return g
        c += 1
        y = 2
        r = 1


def _factorize(n):
    """Prime factorisation of n as {prime: exponent}."""
    factors = {}
    # Stack of (value, exponent multiplier).  The multiplier lets a
    # perfect square push its root once with doubled exponents instead
    # of factoring the same root twice.
    stack = [(n, 1)]
    primorial = _PRIMORIAL
    while stack:
        m, mult = stack.pop()
        if m == 1:
            continue
        # Trial division by small primes, unless the primorial gcd
        # proves there is no small factor to find.
        if primorial is None or gcd(m, primorial) != 1:
            for p in _SMALL_PRIMES:
                if m % p == 0:
                    e = 0
                    while m % p == 0:
                        m //= p
                        e += 1
                    factors[p] = factors.get(p, 0) + e * mult
                    if m == 1:
                        break
            if m == 1:
                continue
            if m <= _SMALL_LIMIT * _SMALL_LIMIT:
                # No prime factor <= 1000 remains, and a composite
                # m <= 1000**2 would need one: m is prime.
                factors[m] = factors.get(m, 0) + mult
                continue
        # Perfect square?  isqrt is C and far cheaper than rho on a
        # squared large prime.
        root = isqrt(m)
        if root * root == m:
            stack.append((root, mult * 2))
            continue
        # m has no prime factor <= 1000 at this point (trial division
        # ran, or the primorial gcd proved there was none to find).
        if _is_prime_screened(m):
            factors[m] = factors.get(m, 0) + mult
            continue
        d = _find_factor(m)
        stack.append((d, mult))
        stack.append((m // d, mult))
    return factors


def sigma(n):
    """Sum of all positive divisors of n (n >= 1)."""
    result = 1
    for p, e in _factorize(n).items():
        if e == 1:
            result *= p + 1
        else:
            result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def solve(values):
    """sigma(x) for each x in values, with a cache for repeats."""
    global _PRIMORIAL
    if _PRIMORIAL is None and len(values) >= 16:
        primorial = 1
        for p in _SMALL_PRIMES:
            primorial *= p
        _PRIMORIAL = primorial
    cache = {}
    out = []
    for x in values:
        s = cache.get(x)
        if s is None:
            s = sigma(x)
            cache[x] = s
        out.append(s)
    return out


def main():
    data = sys.stdin.buffer.read().split()
    if not data:
        return
    n = int(data[0])
    values = [int(tok) for tok in data[1:1 + n]]
    sys.stdout.write("\n".join(map(str, solve(values))))
    if values:
        sys.stdout.write("\n")


if __name__ == "__main__":
    main()
