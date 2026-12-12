from os import environ, listdir, _exit
from itertools import compress, accumulate

# Tunables, set by measurement.
NARROW = 4500       # a cluster of fewer numbers than this is sieved partially, then tested
# Cost model (microseconds) for merging neighbouring segments into one sieved cluster.
FULL_FIXED = 2200   # full sieve: fixed cost per cluster ...
FULL_PER = 0.0042   # ... plus this per number
NARROW_PER = 0.53   # partial sieve + strong-probable-prime tests: per number
NARROW_B = 2000     # partial sieve bound for narrow clusters
MR_BASES = (2, 3, 5, 7, 11)   # strong-probable-prime bases: exact for every n < 2,152,302,898,747

# Odd-only pre-sieve pattern for 3, 5, 7, 11, 13: index j <-> number 2j+1.
PER = 15015
_t = bytearray([1]) * PER
for _p in (3, 5, 7, 11, 13):
    _t[_p // 2::_p] = bytes(len(range(_p // 2, PER, _p)))
PAT = bytes(_t)
TOP = 1000003       # primes.bin lists every odd prime up to here, as half-gaps


def isqrt(x):
    r = int(x ** 0.5)
    while r * r > x:
        r -= 1
    while (r + 1) * (r + 1) <= x:
        r += 1
    return r


def bisect_right(a, x, lo=0, hi=None):
    if hi is None:
        hi = len(a)
    while lo < hi:
        mid = (lo + hi) >> 1
        if x < a[mid]:
            hi = mid
        else:
            lo = mid + 1
    return lo


def cost(w):
    return FULL_FIXED + FULL_PER * w if w >= NARROW else NARROW_PER * w


def strong_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    m = n - 1
    for a in MR_BASES:
        x = pow(a, d, n)
        if x == 1 or x == m:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == m:
                break
        else:
            return False
    return True


def main():
    ind = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    outd = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = sorted(f for f in listdir(ind) if not f.startswith("."))
    name = names[0]
    for f in names:
        if f.endswith(".in"):
            name = f
            break
    with open(ind + "/" + name, "rb") as fh:
        vals = list(map(int, fh.read().split()))
    rngs = list(zip(vals[0::2], vals[1::2]))

    # Primes needed: up to sqrt of the largest b above TOP, up to the largest b at or below TOP.
    need = NARROW_B
    for a, b in rngs:
        if a <= TOP:
            x = b if b < TOP else TOP
            if x > need:
                need = x
        if b > TOP:
            x = isqrt(b)
            if x > need:
                need = x
    with open(__file__.rpartition("/")[0] + "/primes.bin", "rb") as fh:
        gaps = fh.read()
    # pi(x) < 1.25506 x / ln x (Rosser-Schoenfeld); (bit_length - 1) * 0.693 <= ln x
    kmax = int(1.25506 * need / ((need.bit_length() - 1) * 0.693)) + 2
    if kmax < len(gaps):
        gaps = gaps[:kmax]
    H = list(accumulate(gaps, initial=1))   # H[i] = (p+1)/2 for P[i]
    P = list(accumulate(gaps.translate(bytes(range(0, 256, 2)) * 2), initial=1))   # P[0] = 1, P[1] = 3, 5, 7, 11, ...

    # Distinct ranges only (answers reused for repeats).
    uniq = list(dict.fromkeys(rngs))
    ans = {}
    segs = []  # (lo, hi, key): the part of each range above TOP
    for r in uniq:
        a, b = r
        c = 0
        if a <= TOP:
            m = b if b < TOP else TOP
            # primes <= m minus primes <= a-1 (P[0] = 1 stands in for the prime 2)
            c = (bisect_right(P, m) if m >= 2 else 0) - (bisect_right(P, a - 1) if a >= 3 else 0)
        ans[r] = c
        if b > TOP:
            segs.append((a if a > TOP else TOP + 1, b, r))
    if segs:
        segs.sort()
        clusters = []
        cur = [segs[0][0], segs[0][1], [segs[0]]]
        for sg in segs[1:]:
            w1 = cur[1] - cur[0] + 1
            w2 = sg[1] - sg[0] + 1
            wm = (sg[1] if sg[1] > cur[1] else cur[1]) - cur[0] + 1
            if cost(wm) <= cost(w1) + cost(w2):
                if sg[1] > cur[1]:
                    cur[1] = sg[1]
                cur[2].append(sg)
            else:
                clusters.append(cur)
                cur = [sg[0], sg[1], [sg]]
        clusters.append(cur)

        for lo, hi, members in clusters:
            lo |= 1
            if not hi & 1:
                hi -= 1
            if hi < lo:
                continue
            n = (hi - lo) // 2 + 1
            k = (lo // 2) % PER
            buf = bytearray((PAT * ((n + k) // PER + 1))[k:k + n])
            c = -lo
            full = hi - lo >= NARROW
            # sieving primes P[6 : kk] (P[1..5] = 3..13 are in PAT)
            kk = bisect_right(P, isqrt(hi) if full else NARROW_B)
            ks = bisect_right(P, n, 6, kk)
            # p <= n/3: slice assignment; (n/3, n/2]: 2 or 3 hits; (n/2, n]: 1 or 2 hits; > n: 0 or 1 hit
            k3 = bisect_right(P, n // 3, 6, ks)
            k2 = bisect_right(P, n // 2, k3, ks)
            if k3 > 6:
                z = bytes(n)
                for h, p in zip(H[6:k3], P[6:k3]):
                    s = c * h % p
                    buf[s::p] = z[s::p]
            for h, p in zip(H[k3:k2], P[k3:k2]):
                s = c * h % p
                buf[s] = 0
                s += p
                buf[s] = 0
                s += p
                if s < n:
                    buf[s] = 0
            for h, p in zip(H[k2:ks], P[k2:ks]):
                s = c * h % p
                buf[s] = 0
                s += p
                if s < n:
                    buf[s] = 0
            # (n, w]: at most one odd multiple in range
            w = hi - lo
            kw = bisect_right(P, w, ks, kk)
            for h, p in zip(H[ks:kw], P[ks:kw]):
                s = c * h % p
                if s < n:
                    buf[s] = 0
            # > w: most primes have no multiple in range at all; test that first
            for p in P[kw:kk]:
                r = c % p          # lo + r is the first multiple of p at or after lo
                if r <= w:
                    if r & 1:      # lo + r is even: the odd multiple is p further on
                        r += p
                        if r > w:
                            continue
                    buf[r >> 1] = 0
            if not full and kk < len(P) and P[kk] * P[kk] <= hi:
                for i in compress(range(n), buf):
                    if not strong_prime(lo + i + i):
                        buf[i] = 0
            for a, b, key in members:
                a |= 1
                if not b & 1:
                    b -= 1
                if b >= a:
                    ans[key] += buf.count(1, (a - lo) // 2, (b - lo) // 2 + 1)

    out = "\n".join([str(ans[r]) for r in rngs]) + "\n"
    oid = name[:-3] if name.endswith(".in") else name
    with open(outd + "/" + oid + ".out", "w") as fh:
        fh.write(out)
    _exit(0)   # output is written and closed: skip freeing the tables and interpreter teardown


main()
