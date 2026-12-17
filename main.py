import os
import sys
from math import gcd, isqrt, prod

# Deterministic Miller-Rabin bases for n < 2^64, plus smaller sets that
# are proven sufficient below the thresholds used in is_prime().
BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
BASES_MID = (2, 3, 5, 7, 11, 13)
BASES_SMALL = (2, 3, 5, 7, 11)
BASES_TINY = (2, 7, 61)
PRIMES_UNDER_64 = frozenset(
    (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61)
)


def build_chunks(limit=1000):
    """Group the primes from 53 up to `limit` into chunks whose product
    stays below 2^62, so one gcd per chunk tests many small primes at
    once. Returns a list of (chunk_product, tuple_of_primes). Built
    lazily: prime-only runs never pay for it."""
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    chunks = []
    product = 1
    group = []
    for p in range(53, limit + 1):
        if not sieve[p]:
            continue
        if product * p >= 1 << 62:
            chunks.append((product, tuple(group)))
            product = 1
            group = []
        product *= p
        group.append(p)
    if group:
        chunks.append((product, tuple(group)))
    return chunks


FIRST_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
FIRST_PRODUCT = prod(FIRST_PRIMES)
REST_CHUNKS = None


def rest_chunks():
    """The stripping chunks for primes 53..1000, built on first use."""
    global REST_CHUNKS
    if REST_CHUNKS is None:
        REST_CHUNKS = build_chunks()
    return REST_CHUNKS


def is_prime(n):
    """Exact primality for n < 2^64 (deterministic Miller-Rabin)."""
    if n < 64:
        return n in PRIMES_UNDER_64
    if gcd(n, FIRST_PRODUCT) != 1:
        return False
    if n < 4759123141:
        bases = BASES_TINY
    elif n < 2152302898747:
        bases = BASES_SMALL
    elif n < 3474749660383:
        bases = BASES_MID
    else:
        bases = BASES_BIG
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def rho(n):
    """Brent's Pollard rho. Returns a proper factor of composite n.
    Deterministic: polynomial x^2 + c with c = 1, 2, 3, ... on retry."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = 0
        ys = 0
        while g == 1 and r <= 1 << 21:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                batch = r - k
                if batch > 128:
                    batch = 128
                for _ in range(batch):
                    y = (y * y + c) % n
                    diff = x - y
                    if diff < 0:
                        diff = -diff
                    q = q * diff % n
                g = gcd(q, n)
                k += batch
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                diff = x - ys
                if diff < 0:
                    diff = -diff
                g = gcd(diff, n)
        if 1 < g < n:
            return g
        c += 1


def extract(m, g, primes, factors):
    """Divide every prime in `primes` that divides g out of m,
    recording exponents in `factors`. Returns the reduced m."""
    for p in primes:
        if g % p:
            continue
        e = 0
        while m % p == 0:
            m //= p
            e += 1
        if e:
            factors[p] = factors.get(p, 0) + e
            if m == 1:
                break
    return m


def sigma(x):
    """Sum of all positive divisors of x (1 <= x < 2^62)."""
    if x < 2:
        return 1
    factors = {}
    g = gcd(x, FIRST_PRODUCT)
    if g == 1:
        if is_prime(x):
            return x + 1
        m = x
    else:
        m = extract(x, g, FIRST_PRIMES, factors)
        if m == 1:
            return sigma_from(factors)
        if is_prime(m):
            factors[m] = factors.get(m, 0) + 1
            return sigma_from(factors)
    # m is composite with no prime factor below 53: strip the remaining
    # small primes (up to 1000) by chunk gcds before resorting to rho.
    for product, primes in rest_chunks():
        if m == 1:
            break
        if primes[0] * primes[0] > m:
            break
        g = gcd(m, product)
        if g != 1:
            m = extract(m, g, primes, factors)
    # Factor what is left with a stack of (value, exponent multiplier).
    stack = [(m, 1)] if m > 1 else []
    while stack:
        n, mult = stack.pop()
        if n == 1:
            continue
        root = isqrt(n)
        if root * root == n:
            stack.append((root, mult * 2))
            continue
        if is_prime(n):
            factors[n] = factors.get(n, 0) + mult
            continue
        d = rho(n)
        stack.append((d, mult))
        stack.append((n // d, mult))
    return sigma_from(factors)


def sigma_from(factors):
    total = 1
    for p, e in factors.items():
        if e == 1:
            total *= p + 1
        else:
            total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    data = None
    out_path = None
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
            out_path = os.path.join(out_dir, name[:-3] + ".out")
            break
    if data is None:
        data = sys.stdin.buffer.read()
    values = data.split()
    answers = []
    memo = {}
    if values:
        count = int(values[0])
        for token in values[1:1 + count]:
            x = int(token)
            result = memo.get(x)
            if result is None:
                result = sigma(x)
                memo[x] = result
            answers.append(str(result))
    text = "\n".join(answers)
    if text:
        text += "\n"
    if out_path is None:
        sys.stdout.write(text)
    else:
        with open(out_path, "w") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()
