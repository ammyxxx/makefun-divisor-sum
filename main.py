import os
from math import gcd

SMALL = []
_sieve = bytearray(b"\x01") * 1000
for _i in range(2, 1000):
    if _sieve[_i]:
        SMALL.append(_i)
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])

BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
PRIMORIAL = 1
for _p in SMALL:
    if _p > 47:
        break
    PRIMORIAL *= _p


def is_prime(n):
    if n < 2:
        return False
    if gcd(n, PRIMORIAL) != 1:
        return n in SMALL
    if n < 2500:
        return True
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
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


def pollard(n):
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    result = 1
    n = x
    for p in SMALL:
        if p > 100 or p * p > n:
            break
        if n % p == 0:
            term = 1
            power = 1
            while n % p == 0:
                n //= p
                power *= p
                term += power
            result *= term
            if n == 1:
                return result
    if n == 1:
        return result
    if is_prime(n):
        return result * (n + 1)
    rest = {}
    factor(n, rest)
    for p, e in rest.items():
        result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read().split()
    nums = [int(v) for v in data[1:]]
    cache = {}
    lines = []
    for x in nums:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        lines.append(str(v))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
