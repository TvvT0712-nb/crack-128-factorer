"""Oracle tests for main.py: every answer must multiply back to the
input, be non-decreasing, and consist of primes (checked with an
independent deterministic Miller-Rabin for < 2^64, the seven-base set).
Constructed cases know their factors by construction.
"""

import math
import random

import main


def is_prime_mr7(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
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


def check(numbers):
    answers = main.factor_all(numbers)
    assert len(answers) == len(numbers)
    for n, answer in zip(numbers, answers):
        factors = list(map(int, answer.split()))
        assert math.prod(factors) == n, (n, answer)
        assert factors == sorted(factors), (n, answer)
        assert all(is_prime_mr7(f) for f in factors), (n, answer)
    return answers


def rand_prime(bits, rng):
    while True:
        x = rng.getrandbits(bits) | 1 | (1 << (bits - 1))
        if is_prime_mr7(x):
            return x


def run():
    # Edges and named traps: small, even, prime powers, Carmichael
    # numbers, strong pseudoprimes to small base sets, range top.
    edges = [
        2, 3, 4, 5, 6, 8, 9, 27, 32, 360, 561, 1105, 1729, 2047,
        1373653, 25326001, 3215031751, 2152302898747, 3474749660383,
        341550071728321, 3825123056546413051,
        2**61, 3**39, 2**62 - 1, 2**62 - 2, 4611686018427387847,
        2305843009213693951, 999999937**2, 1000003**3, 4294967297,
        1000000016000000063, 3336036681641257441,
    ]
    check(edges)
    # Duplicates and singletons.
    check([360, 360, 999999937, 360])
    check([2])
    check([4611686018427387847])

    rng = random.Random(20261215)
    constructed = []
    for _ in range(30):  # hard semiprimes
        constructed.append(rand_prime(31, rng) * rand_prime(31, rng))
    for _ in range(30):  # small prime times large prime
        constructed.append(rand_prime(rng.randint(10, 30), rng)
                           * rand_prime(31, rng))
    for _ in range(30):  # three / four medium primes
        n = 1
        for _ in range(rng.randint(3, 4)):
            n *= rand_prime(rng.randint(12, 20), rng)
        constructed.append(n)
    for _ in range(20):  # prime powers and p^2 q
        p = rand_prime(rng.randint(11, 30), rng)
        constructed.append(p * p)
        constructed.append(p * p * rand_prime(20, rng))
    for _ in range(20):  # smooth
        n = 1
        while n < 2**55:
            n *= rng.choice([2, 3, 5, 7, 11, 13, 17, 19, 23, 29])
        constructed.append(n)
    for _ in range(20):  # large primes
        constructed.append(rand_prime(rng.randint(40, 62), rng))
    constructed = [n for n in constructed if 2 <= n <= 2**62 - 1]
    check(constructed)

    # Uniform random draws: oracle is multiply-back + primality.
    check([rng.randint(2, 2**62 - 1) for _ in range(128)])
    check([rng.randint(2, 10**6) for _ in range(128)])
    print("all oracle tests passed:",
          len(edges) + len(constructed) + 128 + 128 + 6, "numbers")


if __name__ == "__main__":
    run()
