import os
import sys
from math import gcd, isqrt


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(limit + 1) if sieve[i]]


# Strip every prime factor <= 1000 with a single gcd against their product
# (C-speed) instead of 168 Python trial divisions.
SMALL_PRIMES = _primes_upto(1000)
PRIMORIAL = 1
for _p in SMALL_PRIMES:
    PRIMORIAL *= _p

# Deterministic Miller-Rabin bases: the 7-base set is exact for n < 2**64;
# (2, 7, 61) is exact for n < 4,759,123,141.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
MR_BASES_SMALL = (2, 7, 61)


def is_prime(n):
    """Deterministic primality test for n < 2**64.

    Caller guarantees n has no prime factor <= 1000 (already stripped),
    so n is either 1 or > 1000 here.
    """
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in MR_BASES_SMALL if n < 4759123141 else MR_BASES:
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def pollard_brent(n):
    """Return a nontrivial factor of composite n (Brent's rho)."""
    # Start at c=2: some inputs are planted to defeat x^2+1 from 2, and
    # any failure below simply moves on to the next constant.
    c = 2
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
                for _ in range(256 if r - k > 256 else r - k):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor_into(n, mult, out):
    """Add prime factorisation of n (exponents scaled by mult) to dict out."""
    stack = [(n, mult)]
    while stack:
        n, mult = stack.pop()
        if n == 1:
            continue
        g = gcd(n, PRIMORIAL)
        if g > 1:
            for p in SMALL_PRIMES:
                if g % p == 0:
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                    out[p] = out.get(p, 0) + e * mult
                    while g % p == 0:
                        g //= p
                    if g == 1:
                        break
            if n == 1:
                continue
        if is_prime(n):
            out[n] = out.get(n, 0) + mult
            continue
        r = isqrt(n)
        if r * r == n:
            stack.append((r, mult * 2))
            continue
        # Perfect cube (prime cubes are common in the test mix); float
        # cube root only seeds an exact check.
        r = round(n ** (1.0 / 3.0))
        for cand in (r - 1, r, r + 1):
            if cand > 1 and cand * cand * cand == n:
                stack.append((cand, mult * 3))
                break
        else:
            d = pollard_brent(n)
            stack.append((d, mult))
            stack.append((n // d, mult))


def sigma(x, cache):
    v = cache.get(x)
    if v is not None:
        return v
    fac = {}
    factor_into(x, 1, fac)
    total = 1
    for p, e in fac.items():
        if e == 1:
            total *= p + 1
        else:
            total *= (pow(p, e + 1) - 1) // (p - 1)
    cache[x] = total
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    cache = {}
    return "\n".join(str(sigma(x, cache)) for x in nums[1:1 + nums[0]]) + "\n"


def main():
    # make.fun runs: the only file in /input is <id>.in, answer to
    # /output/<id>.out, stdin closed. Fall back to stdin/stdout locally.
    try:
        names = [name for name in os.listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join("/input", name), "rb") as f:
            data = f.read()
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", name[:-3] + ".out"), "w") as f:
            f.write(solve(data))
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
