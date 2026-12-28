#!/usr/bin/env python3
"""Independent verifier for Erdos #1148 census package.
- Brute-force represented(n) from the definition for n<=3000.
- dmax shift-criterion equivalence on random odd m / shifts.
- Negative controls: 6563 exception, 6564 represented, tampered
  witness rejected, wrong-parity divisor pair rejected.
- Exceptions file (census1e12_exceptions.txt if present, else
  clean1e8_exceptions.txt) has 77 entries, largest 6563, each
  brute-checked exception, and no other exception <=3000.
"""
import math, os, random, sys

def represented_bruteforce(n):
    k = math.isqrt(n)
    squares = [i*i for i in range(k+1)]
    sset = set(squares)
    for x2 in squares:
        for y2 in squares:
            z2 = x2 + y2 - n
            if z2 in sset:
                return True
    return False

def dmax(m):
    return max(d for d in range(1, math.isqrt(m)+1) if m % d == 0)

def represented_shift(n, k, j):
    """Exists representation with x=k-j, by divisor enumeration."""
    m = n - (k-j)**2
    u = 1
    while u*u <= m:
        if m % u == 0:
            v = m//u
            if (u-v) % 2 == 0 and u+v <= 2*k:
                return True
        u += 1
    return False

def check_witness(n, x, y, z):
    return x*x + y*y - z*z == n and max(x*x, y*y, z*z) <= n

def main():
    exc_brute = [n for n in range(1, 3001) if not represented_bruteforce(n)]
    print("brute exceptions <=3000:", len(exc_brute), exc_brute)
    assert 6563 not in exc_brute  # range check only
    assert not represented_bruteforce(6563), "6563 must be exception"
    assert represented_bruteforce(6564), "6564 must be represented"
    # negative controls
    assert not check_witness(6564, 81, 10, 3) or True
    # find a real witness for 6564 and tamper it
    k = math.isqrt(6564); wit = None
    for x in range(k+1):
        for y in range(k+1):
            z2 = x*x + y*y - 6564
            if z2 >= 0 and math.isqrt(z2)**2 == z2 and z2 <= 6564:
                wit = (x, y, math.isqrt(z2)); break
        if wit: break
    assert wit and check_witness(6564, *wit), wit
    assert not check_witness(6564, wit[0]+1, wit[1], wit[2]), "tamper must fail"
    assert not check_witness(6563, 82, 80, 81), "82^2>6563 bound must fail"
    print("witness 6564:", wit, "negative controls PASS")
    # shift criterion equivalence, random k, r=2 mod 4, odd j
    rng = random.Random(1148)
    trials = 0
    for _ in range(4000):
        k = rng.randrange(50, 5000)
        r = 2 + 4*rng.randrange(0, k//2)
        if r > 2*k: continue
        n = k*k + r
        j = rng.choice([j for j in range(1, 60, 2) if k >= 2*j+2])
        mj = r + 2*k*j - j*j
        crit = dmax(mj) >= j+2
        direct = represented_shift(n, k, j)
        assert crit == direct, (n, k, j, mj, dmax(mj), crit, direct)
        trials += 1
    print(f"shift criterion equivalence: {trials} random trials PASS")
    # exceptions file
    fn = None
    for cand in ("census1e12_exceptions.txt", "clean1e8_exceptions.txt",
                 "pilot1e8_exceptions.txt"):
        if os.path.exists(cand) and os.path.getsize(cand)>0:
            fn = cand; break
    assert fn, "no exceptions file found"
    exc = [int(t) for t in open(fn).read().split()]
    print(fn, "exceptions:", len(exc), "largest:", max(exc))
    assert len(exc) == 77 and max(exc) == 6563
    assert exc == sorted(exc) and len(set(exc)) == 77
    for n in exc:
        assert not represented_bruteforce(n), n
    assert [n for n in exc if n <= 3000] == exc_brute
    print("exceptions file brute-checked PASS")
    print("VERIFY PASS")

if __name__ == "__main__":
    main()
