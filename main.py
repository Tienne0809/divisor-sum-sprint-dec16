"""Divisor sum sprint: sigma(X) for up to 128 integers below 2^62.

Strategy, tuned for least CPU time in pure Python 3.13:
  * one C-speed gcd against the primorial of the primes below 1000 tells
    whether any small factor exists; only then are they divided out;
  * deterministic Miller-Rabin (the seven bases that decide every
    integer below 2^64, fewer for smaller ranges);
  * a perfect-square check, so prime squares never reach rho;
  * Pollard-Brent rho with batched gcd; once the search proves the
    smallest factor is large, a Fermat sweep (close factors) and a
    Pollard p-1 stage (smooth p-1, exponentiated in C by pow) get a
    chance to split the number before rho grinds on.
Reads /input/<id>.in, writes /output/<id>.out.
"""
from math import gcd, isqrt
from os import listdir

# Sieve the primes below 1000 and their product (the primorial).
_B = bytearray(b"\x01") * 1000
_B[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _B[_i]:
        _B[_i * _i:: _i] = b"\x00" * len(_B[_i * _i:: _i])
SMALL = [i for i in range(1000) if _B[i]]
PRIMORIAL = 1
for _p in SMALL:
    PRIMORIAL *= _p
del _B, _i, _p

# Deterministic Miller-Rabin base sets by range (strict upper bounds).
_TIERS = (
    (2047, (2,)),
    (1373653, (2, 3)),
    (25326001, (2, 3, 5)),
    (3215031751, (2, 3, 5, 7)),
    (4759123141, (2, 7, 61)),
    (2152302898747, (2, 3, 5, 7, 11)),
    (3474749660383, (2, 3, 5, 7, 11, 13)),
    (341550071728321, (2, 3, 5, 7, 11, 13, 17)),
)
_BASES64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for bound, bases in _TIERS:
        if n < bound:
            break
    else:
        bases = _BASES64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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


_PM1_CHUNKS = None


def _pm1_chunks():
    """Exponents for Pollard p-1: prime powers up to 12000, in chunks
    of about 2000 bits so a hit exits early and rarely overshoots."""
    global _PM1_CHUNKS
    if _PM1_CHUNKS is not None:
        return _PM1_CHUNKS
    limit = 12000
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, 110):
        if bs[i]:
            bs[i * i:: i] = b"\x00" * len(bs[i * i:: i])
    chunks = []
    e = 1
    for p in range(2, limit + 1):
        if not bs[p]:
            continue
        q = p
        while q * p <= limit:
            q *= p
        e *= q
        if e.bit_length() >= 2000:
            chunks.append(e)
            e = 1
    if e > 1:
        chunks.append(e)
    _PM1_CHUNKS = chunks
    return chunks


def _pm1(n):
    a = 2
    for e in _pm1_chunks():
        a = pow(a, e, n)
        g = gcd(a - 1, n)
        if g == n:
            return None
        if g > 1:
            return g
    return None


def _fermat(n, tries=256):
    a = isqrt(n) + 1
    for _ in range(tries):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2:
            return a - b
        a += 1
    return None


def rho(n):
    """Pollard-Brent; returns a nontrivial factor of composite n."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        helped = False
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = r - k
                if step > 128:
                    step = 128
                for _ in range(step):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += step
            r <<= 1
            if r == 2048 and not helped:
                # Smallest factor is past ~2^19: try the cheap splitters
                # that pow() and isqrt() run in C before rho grinds on.
                helped = True
                d = _fermat(n)
                if d is not None and 1 < d < n:
                    return d
                d = _pm1(n)
                if d is not None:
                    return d
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def sigma(n):
    counts = {}
    stack = [n]
    _gcd, _is_prime, _isqrt, _rho = gcd, is_prime, isqrt, rho
    _small, _primorial = SMALL, PRIMORIAL
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if _gcd(m, _primorial) > 1:
            for p in _small:
                if p * p > m:
                    break
                if m % p == 0:
                    e = 0
                    while m % p == 0:
                        m //= p
                        e += 1
                    counts[p] = counts.get(p, 0) + e
                    if m == 1:
                        break
            if m == 1:
                continue
        if _is_prime(m):
            counts[m] = counts.get(m, 0) + 1
            continue
        root = _isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        d = _rho(m)
        stack.append(d)
        stack.append(m // d)
    total = 1
    for p, e in counts.items():
        if e == 1:
            total *= p + 1
        else:
            total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    try:
        name = listdir("/input")[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read().split()
        out_path = "/output/" + (name[:-3] if name.endswith(".in") else name) + ".out"
    except (FileNotFoundError, IndexError):
        import sys
        data = sys.stdin.buffer.read().split()
        out_path = None
    if not data:
        return
    nums = [int(tok) for tok in data[1:1 + int(data[0])]]
    cache = {}
    lines = []
    for x in nums:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        lines.append(str(v))
    text = "\n".join(lines) + "\n"
    if out_path is None:
        import sys
        sys.stdout.write(text)
    else:
        with open(out_path, "w") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()
