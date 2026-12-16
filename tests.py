"""Oracle tests: answers multiply back, are sorted, and are prime
(independent deterministic Miller-Rabin, seven-base set for < 2^64).
"""
import math
import random

import main


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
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


def check(numbers):
    answers = main.factor_all(numbers)
    assert len(answers) == len(numbers)
    for n, answer in zip(numbers, answers):
        factors = list(map(int, answer.split()))
        assert math.prod(factors) == n, (n, answer)
        assert factors == sorted(factors), (n, answer)
        assert all(is_prime(f) for f in factors), (n, answer)


def rand_prime(bits, rng):
    while True:
        x = rng.getrandbits(bits) | 1 | (1 << (bits - 1))
        if is_prime(x):
            return x


def run():
    edges = [
        2, 3, 4, 5, 6, 8, 9, 27, 32, 360, 561, 1105, 1729, 2047,
        1373653, 25326001, 3215031751, 2152302898747, 3474749660383,
        341550071728321, 3825123056546413051,
        2**61, 3**39, 2**62 - 1, 2**62 - 2, 4611686018427387847,
        2305843009213693951, 999999937**2, 1000003**3, 4294967297,
        1000000016000000063, 999999937, 1000000007 * 1000000009,
        9999999967 * 9999999967 % (2**62), 65537 * 4294967291,
    ]
    edges = [n for n in edges if 2 <= n <= 2**62 - 1]
    check(edges)
    check([360, 360, 999999937, 360])
    check([2])
    rng = random.Random(20261216)
    built = []
    for _ in range(24):
        built.append(rand_prime(31, rng) * rand_prime(31, rng))
    for _ in range(24):
        built.append(rand_prime(rng.randint(10, 30), rng) * rand_prime(31, rng))
    for _ in range(24):
        n = 1
        for _ in range(rng.randint(3, 4)):
            n *= rand_prime(rng.randint(12, 20), rng)
        built.append(n)
    for _ in range(16):
        p = rand_prime(rng.randint(11, 30), rng)
        built.append(p * p)
        built.append(p * p * rand_prime(20, rng))
    for _ in range(16):
        n = 1
        while n < 2**55:
            n *= rng.choice([2, 3, 5, 7, 11, 13, 17, 19, 23, 29])
        built.append(n)
    for _ in range(16):
        built.append(rand_prime(rng.randint(40, 62), rng))
    # Close-factor semiprimes (Fermat territory) and p-1 smooth primes.
    for _ in range(8):
        p = rand_prime(30, rng)
        q = p + rng.choice([2, 4, 6, 10, 100])
        while not is_prime(q):
            q += 2
        built.append(p * q)
    built = [n for n in built if 2 <= n <= 2**62 - 1]
    check(built)
    check([rng.randint(2, 2**62 - 1) for _ in range(128)])
    check([rng.randint(2, 10**6) for _ in range(128)])
    print("all oracle tests passed:", len(edges) + len(built) + 256 + 5)


if __name__ == "__main__":
    run()
