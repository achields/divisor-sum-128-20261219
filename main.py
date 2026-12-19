"""Sum of divisors for up to 128 integers below 2^62.

Grader contract: read the one file /input/<id>.in, write
/output/<id>.out.  With no such file (local testing) the same
format is read from stdin and answered on stdout:
line 1 is N, then N lines each hold one X; output line i is
sigma(X), the sum of all positive divisors of X.

Factorisation is recursive and collects a flat list of prime
factors (with multiplicity); sigma is then the product over each
distinct prime p with exponent e of (p^(e+1) - 1) / (p - 1).
Small factors are stripped by trial division, primality is decided
by a deterministic Miller-Rabin test valid below 2^64, perfect
squares and cubes are reduced to their root, hard composites are
split with Pollard's rho (Brent cycle search, batched gcd), and
repeated inputs are answered from a cache.  All choices
are deterministic functions of the input, so repeated runs agree
byte for byte.
"""

import os
import sys
from math import gcd, isqrt


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i, ok in enumerate(sieve) if ok]


TRIAL_PRIMES = _primes_upto(100)
# Seven bases that decide primality for every n < 2^64.
WITNESSES = (325, 2, 9375, 28178, 450775, 9780504, 1795265022)


def prime_test(n):
    """True iff odd n > 2 is prime (exact for n < 2^64)."""
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in WITNESSES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho_split(n):
    """One nontrivial divisor of composite odd n, via Brent's rho."""
    attempt = 0
    while True:
        attempt += 1
        c = attempt
        y = 1 + attempt
        span = 1
        prod = 1
        g = 1
        anchor = saved = 0
        while g == 1:
            anchor = y
            for _ in range(span):
                y = (y * y + c) % n
            done = 0
            while done < span and g == 1:
                saved = y
                take = min(64, span - done)
                for _ in range(take):
                    y = (y * y + c) % n
                    prod = prod * (anchor - y) % n
                g = gcd(prod, n)
                done += 64
            span *= 2
            if span > 1 << 23:
                g = n
                break
        if g == n:
            while True:
                saved = (saved * saved + c) % n
                g = gcd(anchor - saved, n)
                if g > 1:
                    break
        if 1 < g < n:
            return g
        # This constant/start closed without a factor; try the next.


def collect(n, out):
    """Append the prime factors of n (with multiplicity) to out."""
    if n == 1:
        return
    root = isqrt(n)
    if root * root == n:
        mark = len(out)
        collect(root, out)
        out.extend(out[mark:])  # the root's factors, twice over
        return
    if prime_test(n):
        out.append(n)
        return
    # Perfect cube: rho would need ~n^(1/6) steps to expose a
    # prime cube's factor, while a float cube root corrected by
    # exact checks finds the root at once.
    r = round(n ** (1.0 / 3.0))
    while (r + 1) ** 3 <= n:
        r += 1
    while r ** 3 > n:
        r -= 1
    if r > 1 and r * r * r == n:
        mark = len(out)
        collect(r, out)
        chunk = out[mark:]
        out.extend(chunk)
        out.extend(chunk)  # root's factors three times in total
        return
    d = rho_split(n)
    collect(d, out)
    collect(n // d, out)


def divisor_sum(x):
    n = x
    factors = []
    for p in TRIAL_PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            factors.append(p)
            n //= p
        if n == 1:
            break
    collect(n, factors)
    factors.sort()
    total = 1
    i = 0
    while i < len(factors):
        p = factors[i]
        e = 0
        while i < len(factors) and factors[i] == p:
            i += 1
            e += 1
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def run(raw):
    values = [int(tok) for tok in raw.split()]
    if not values:
        return ""
    seen = {}
    answers = []
    for x in values[1:1 + values[0]]:
        if x not in seen:
            seen[x] = str(divisor_sum(x))
        answers.append(seen[x])
    return "\n".join(answers) + "\n"


def main():
    try:
        entries = sorted(e for e in os.listdir("/input") if e.endswith(".in"))
    except OSError:
        entries = []
    if entries:
        name = entries[0]
        with open(os.path.join("/input", name), "rb") as fh:
            text = run(fh.read())
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
