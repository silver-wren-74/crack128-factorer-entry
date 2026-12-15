import os
from math import gcd, isqrt, prod

# primes below 1000, sieved once at start
_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
PRIMES = [i for i in range(1000) if _sieve[i]]
PRIMORIAL = prod(PRIMES)
del _sieve, _i

# Tuned on the practice cases: one gcd per 32 packed iterations, and
# components packed 16 at a time (all-in-one makes M ~3500 bits, so
# every big-int multiply pays for components that finish early).
BLOCK = 32
PACK = 16


def is_prime(n):
    """Deterministic Miller-Rabin; n is coprime to all primes < 1000."""
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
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


def strip_small(n, out):
    """Divide out every prime factor < 1000 via one primorial gcd."""
    g = gcd(n, PRIMORIAL)
    if g == 1:
        return n
    for p in PRIMES:
        if g == 1:
            break
        if p * p > g:
            # every smaller prime was tested: g itself is prime
            while n % g == 0:
                out.append(g)
                n //= g
            break
        if g % p == 0:
            while n % p == 0:
                out.append(p)
                n //= p
            while g % p == 0:
                g //= p
    return n


def pollard_brent_solo(n, c=1):
    """Return a nontrivial factor of composite n (single-number Brent)."""
    while True:
        y = 2
        r = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                for _ in range(min(BLOCK, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += BLOCK
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def packed_factors(pool, results):
    """Find one nontrivial factor for each (n, idx) in pool.

    All components are packed into one modulus M = product of the n_i.
    Iterating Y = Y*Y + c (mod M) advances the Pollard sequence modulo
    every n_i at once, because n_i divides M, so Y mod n_i follows the
    same recurrence.  One gcd(Q, M) per block therefore tests every
    component; finished components are divided out of M (residues of
    the rest are preserved by reducing Y and X modulo the new M).
    Returns a list of (n, idx, factor).
    """
    comps = [n for n, _ in pool]
    idxs = [i for _, i in pool]
    found = []
    c = 1
    M = prod(comps)
    Y = 2 % M
    r = 1
    while comps:
        X = Y
        for _ in range(r):
            Y = (Y * Y + c) % M
        k = 0
        while k < r and comps:
            block = BLOCK if r - k > BLOCK else r - k
            YS = Y
            Q = 1
            for _ in range(block):
                Y = (Y * Y + c) % M
                Q = Q * (X - Y) % M
            k += block
            if gcd(Q, M) == 1:
                continue
            # at least one component hit: extract per component
            keep_n = []
            keep_i = []
            for n, idx in zip(comps, idxs):
                g = gcd(Q % n, n)
                if g == 1:
                    keep_n.append(n)
                    keep_i.append(idx)
                    continue
                if g == n:
                    # both factors collided inside this block: replay it
                    y = YS % n
                    xn = X % n
                    g = 1
                    while g == 1:
                        y = (y * y + c) % n
                        g = gcd(xn - y, n)
                    if g == n:
                        g = pollard_brent_solo(n, c + 1)
                found.append((n, idx, g))
            comps, idxs = keep_n, keep_i
            if comps:
                M = prod(comps)
                Y %= M
                X %= M
        r <<= 1
        if r > 1 << 24:
            # astronomically unlucky polynomial: finish solo, fresh c
            for n, idx in zip(comps, idxs):
                found.append((n, idx, pollard_brent_solo(n, c + 1)))
            break
    return found


def classify(n, idx, results, pool):
    n = strip_small(n, results[idx])
    if n == 1:
        return
    # n is coprime to every prime < 1000, so below 1009**2 it must be
    # prime (1009 is the smallest prime >= 1000).
    if n < 1018081 or is_prime(n):
        results[idx].append(n)
        return
    r = isqrt(n)
    if r * r == n:
        classify(r, idx, results, pool)
        classify(r, idx, results, pool)
        return
    pool.append((n, idx))


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    nums = [int(t) for t in data[1:]]
    results = [[] for _ in nums]
    pool = []
    for idx, n in enumerate(nums):
        classify(n, idx, results, pool)
    while pool:
        if len(pool) <= PACK:
            batches = [pool]
        else:
            # Ascending: small components (usually the quickest to
            # crack) share a modulus, so M shrinks early and the big
            # hard components do not pay full-width multiplies.
            ordered = sorted(pool)
            batches = [ordered[i : i + PACK] for i in range(0, len(ordered), PACK)]
        pool = []
        for batch in batches:
            for n, idx, f in packed_factors(batch, results):
                classify(f, idx, results, pool)
                classify(n // f, idx, results, pool)
    lines = [" ".join(map(str, sorted(out))) for out in results]
    os.makedirs(out_dir, exist_ok=True)
    base = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(out_dir, base + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


main()
