#!/usr/bin/env python3
"""Column ascents of row-permuted cyclic Latin squares and directed difference profiles on Z_n.

For a permutation pi = (pi_1, ..., pi_n) of Z_n = {0, ..., n-1}, L_pi is the Latin square with entries
L_pi(i, c) = (pi_i + c) mod n; k_c is the number of ascents in column c read downwards, and
Sigma(L_pi) = sum_c k_c. Reading pi as a Hamiltonian path on the ring Z_n, its directed differences
delta_j = pi_{j+1} - pi_j (mod n) give the profile M_pi (how often each delta occurs) and
D_n(m) = #{pi : M_pi = m}. Everything is recomputed here by exhaustive enumeration and compared with
the stated values; each line is PASS or FAIL and the exit status is 0 iff all pass.
Python 3.8 or later, standard library only.

    python3 cyclic_sequencing_counts.py          # all checks
    python3 cyclic_sequencing_counts.py --quick  # smaller ranges
"""
import sys
import time
from itertools import permutations, product
from math import comb, factorial, gcd

RESULTS = []
T0 = time.time()


def check(name, ok, detail=''):
    RESULTS.append(bool(ok))
    print(('PASS' if ok else 'FAIL') + '  ' + name + (('   [' + detail + ']') if detail else ''), flush=True)


def section(title):
    print('\n== ' + title + '  (%.1f s)' % (time.time() - T0), flush=True)


# ---------------------------------------------------------------- the basic statistics

def column_ascents(p, n):
    return [sum(1 for i in range(n - 1) if (p[i + 1] + c) % n > (p[i] + c) % n) for c in range(n)]


def diffs(p, n):
    return [(p[j + 1] - p[j]) % n for j in range(n - 1)]


def profile(p, n):
    m = [0] * (n - 1)
    for d in diffs(p, n):
        m[d - 1] += 1
    return tuple(m)


def asc(p):
    return sum(1 for i in range(len(p) - 1) if p[i + 1] > p[i])


def path_profiles(n):
    """D_n(m) for every profile m, from the Hamiltonian paths of Z_n starting at 0 (times n, translations)."""
    counts = {}
    if n == 1:
        return {(): 1}
    m = [0] * (n - 1)
    used = [False] * n
    used[0] = True

    def rec(x, k):
        if k == n:
            t = tuple(m)
            counts[t] = counts.get(t, 0) + 1
            return
        for y in range(n):
            if not used[y]:
                used[y] = True
                m[(y - x) % n - 1] += 1
                rec(y, k + 1)
                m[(y - x) % n - 1] -= 1
                used[y] = False

    rec(0, 1)
    return {k: v * n for k, v in counts.items()}


def sigma_of_profile(m, n):
    return n * (n - 1) - sum((d + 1) * c for d, c in enumerate(m))


def tc_row(D, n):
    row = [0] * ((n - 1) ** 2 + 1)
    for m, c in D.items():
        row[sigma_of_profile(m, n)] += c
    return row[n - 1:]


def realize(m, n):
    """Does some Hamiltonian path of Z_n have profile m (tuple indexed by delta - 1)?"""
    left = list(m)
    used = [False] * n
    used[0] = True

    def rec(x, k):
        if k == n:
            return True
        for d in range(1, n):
            if left[d - 1]:
                y = (x + d) % n
                if not used[y]:
                    used[y] = True
                    left[d - 1] -= 1
                    if rec(y, k + 1):
                        return True
                    left[d - 1] += 1
                    used[y] = False
        return False

    return rec(0, 1)


def count_realize(m, n):
    left = list(m)
    used = [False] * n
    used[0] = True
    cnt = 0

    def rec(x, k):
        nonlocal cnt
        if k == n:
            cnt += 1
            return
        for d in range(1, n):
            if left[d - 1]:
                y = (x + d) % n
                if not used[y]:
                    used[y] = True
                    left[d - 1] -= 1
                    rec(y, k + 1)
                    left[d - 1] += 1
                    used[y] = False

    rec(0, 1)
    return cnt * n


def balanced(eps, n):
    m = [0] * (n - 1)
    for l in range(1, len(eps) + 1):
        m[l - 1] = 1 + eps[l - 1]
        m[n - l - 1] = 1 - eps[l - 1]
    if n % 2 == 0:
        m[n // 2 - 1] = 1
    return tuple(m)


def endpoint_ok(m, n):
    return sum((d + 1) * c for d, c in enumerate(m)) % n != 0


# ---------------------------------------------------------------- endpoint-refined Eulerian numbers

def eulerian(n, k):
    """Number of permutations of n with k ascents."""
    if n == 0:
        return 1 if k == 0 else 0
    return sum((-1) ** i * comb(n + 1, i) * (k + 1 - i) ** n for i in range(k + 2))


def E_enum(n):
    E = {}
    for p in permutations(range(n)):
        key = (asc(p), p[0], p[-1])
        E[key] = E.get(key, 0) + 1
    return E


def E_recursive(nmax):
    """E[n][(j, a, b)] by the insertion recursion."""
    E = {1: {(0, 0, 0): 1}}
    for n in range(2, nmax + 1):
        M = n - 1
        prev, cur = E[n - 1], {}
        for j in range(n):
            for a in range(n):
                for b in range(n):
                    if a == b:
                        continue
                    if a < M and b < M:
                        v = j * prev.get((j, a, b), 0) + (n - 1 - j) * prev.get((j - 1, a, b), 0)
                    elif a == M:
                        v = sum(prev.get((j, a2, b), 0) for a2 in range(M))
                    else:
                        v = sum(prev.get((j - 1, a, b2), 0) for b2 in range(M))
                    if v:
                        cur[(j, a, b)] = v
        E[n] = cur
    return E


def N_explicit(n, i, a, b):
    if i == 0:
        return 1 if (a, b) == (n - 1, 0) else 0
    p, q = min(a, b), n - 1 - max(a, b)
    c, s = max(0, a - b - 1), max(0, b - a - 1)
    return sum((-1) ** l * comb(i - 1, l) * (i - l) ** (p + q) * (i + 1 - l) ** c * (i - 1 - l) ** s for l in range(i))


def E_explicit(n, j, a, b):
    return sum((-1) ** (j - i) * comb(n - 1 - i, j - i) * N_explicit(n, i, a, b) for i in range(j + 1))


def tc_row_explicit(n):
    row = [0] * ((n - 1) ** 2 + 1)
    for j in range(n):
        for a in range(n):
            for b in range(n):
                if a != b or n == 1:
                    s = n * j + a - b
                    v = E_explicit(n, j, a, b) if n > 1 else 1
                    if v:
                        row[s] += v
    return row[n - 1:]


# ---------------------------------------------------------------- Latin squares of small order

def latin_squares(n):
    perms = list(permutations(range(n)))
    out = []

    def rec(rows):
        if len(rows) == n:
            out.append(rows[:])
            return
        for p in perms:
            if all(all(p[c] != r[c] for c in range(n)) for r in rows):
                rows.append(p)
                rec(rows)
                rows.pop()

    rec([])
    return out


def square_ascents(L):
    n = len(L)
    return [sum(1 for i in range(n - 1) if L[i + 1][c] > L[i][c]) for c in range(n)]


# ---------------------------------------------------------------- stated values

TC_ROWS = {
    1: [1], 2: [2], 3: [3, 0, 3], 4: [4, 0, 4, 8, 4, 0, 4],
    5: [5, 0, 5, 10, 20, 20, 0, 20, 20, 10, 5, 0, 5],
    6: [6, 0, 6, 12, 24, 48, 66, 0, 66, 84, 96, 84, 66, 0, 66, 48, 24, 12, 6, 0, 6],
    7: [7, 0, 7, 14, 28, 56, 112, 182, 0, 182, 252, 336, 420, 462, 462, 0, 462, 462, 420, 336, 252, 182, 0, 182, 112,
        56, 28, 14, 7, 0, 7],
    8: [8, 0, 8, 16, 32, 64, 128, 256, 456, 0, 456, 656, 928, 1280, 1696, 2096, 2416, 0, 2416, 2736, 2976, 3072, 2976,
        2736, 2416, 0, 2416, 2096, 1696, 1280, 928, 656, 456, 0, 456, 256, 128, 64, 32, 16, 8, 0, 8],
    9: [9, 0, 9, 18, 36, 72, 144, 288, 576, 1080, 0, 1080, 1584, 2304, 3312, 4680, 6444, 8514, 10719, 0, 10719, 12924,
        15264, 17568, 19584, 21024, 21744, 21744, 0, 21744, 21744, 21024, 19584, 17568, 15264, 12924, 10719, 0, 10719,
        8514, 6444, 4680, 3312, 2304, 1584, 1080, 0, 1080, 576, 288, 144, 72, 36, 18, 9, 0, 9],
    10: [10, 0, 10, 20, 40, 80, 160, 320, 640, 1280, 2470, 0, 2470, 3660, 5400, 7920, 11520, 16560, 23400, 32220, 42930,
         0, 42930, 53640, 66240, 80640, 96480, 113040, 129240, 143940, 156190, 0, 156190, 168440, 178240, 184640, 186880,
         184640, 178240, 168440, 156190, 0, 156190, 143940, 129240, 113040, 96480, 80640, 66240, 53640, 42930, 0, 42930,
         32220, 23400, 16560, 11520, 7920, 5400, 3660, 2470, 0, 2470, 1280, 640, 320, 160, 80, 40, 20, 10, 0, 10],
}
T_ROWS = {3: [6, 0, 6], 4: [24, 0, 24, 480, 24, 0, 24],
          5: [120, 0, 120, 7440, 16680, 32880, 46800, 32880, 16680, 7440, 120, 0, 120]}
R_N = [1, 1, 2, 5, 16, 59, 234, 979, 4258, 18119, 75050, 301666]
SEQ = {2: 2, 4: 8, 6: 24, 8: 192, 10: 2880, 12: 46272, 14: 1250592}
BAL = {3: (3, 1, 2), 4: (3, 2, 1), 5: (9, 1, 8), 6: (9, 0, 7), 7: (27, 3, 18), 8: (27, 8, 19), 9: (81, 9, 72),
       10: (81, 0, 81), 11: (243, 23, 220), 12: (243, 42, 201), 13: (729, 57, 672), 14: (729, 0, 729),
       15: (2187, 145, 2042), 16: (2187, 278, 1909)}
EXCEPTIONS = {6: {(1, 1), (-1, -1)}, 7: {(1, 1, 0), (0, 1, -1), (-1, 0, 1), (-1, -1, 0), (0, -1, 1), (1, 0, -1)}}
DBAL = {5: {5: 4, 10: 4}, 6: {0: 2, 6: 2, 12: 2, 24: 1, 36: 2}, 7: {0: 6, 14: 6, 28: 6, 42: 6},
        8: {32: 2, 48: 4, 96: 6, 128: 2, 144: 4, 192: 1}}
D4 = {(0, 0, 3): 4, (0, 2, 1): 4, (1, 1, 1): 8, (1, 2, 0): 4, (3, 0, 0): 4}
D5 = {(0, 0, 0, 4): 5, (0, 0, 2, 2): 5, (0, 1, 1, 2): 10, (0, 0, 4, 0): 5, (0, 2, 0, 2): 5, (1, 0, 1, 2): 10,
      (0, 2, 1, 1): 10, (1, 0, 2, 1): 10, (1, 1, 2, 0): 10, (1, 2, 0, 1): 10, (0, 4, 0, 0): 5, (2, 0, 2, 0): 5,
      (2, 1, 0, 1): 10, (2, 1, 1, 0): 10, (2, 2, 0, 0): 5, (4, 0, 0, 0): 5}
D6_GROUPED = {5: (1, 6), 7: (1, 6), 8: (1, 12), 9: (3, 24), 10: (3, 48), 11: (4, 66), 13: (7, 66), 14: (6, 84),
              15: (7, 96), 16: (6, 84), 17: (7, 66), 19: (4, 66), 20: (3, 48), 21: (3, 24), 22: (1, 12), 23: (1, 6),
              25: (1, 6)}
LEC_TABLE = {4: [((0, 1, 1, 1), 1, 6), ((1, 1, 1, 2), 1, 6), ((1, 1, 1, 3), 0, 6), ((0, 2, 2, 2), 0, 6),
                 ((1, 2, 2, 2), 1, 6), ((2, 2, 2, 3), 1, 6), ((0, 1, 2, 3), 0, 2), ((1, 1, 2, 2), 2, 64)],
             5: [((0, 1, 1, 1, 1), 1, 24), ((1, 1, 1, 1, 2), 1, 24), ((1, 1, 1, 1, 3), 0, 48),
                 ((1, 2, 2, 2, 2), 4, 2784), ((2, 2, 2, 2, 2), 0, 6480)]}


def distinct_arrangements(ms):
    return set(permutations(ms))


# ---------------------------------------------------------------- main

def main(quick=False):
    del RESULTS[:]
    NPERM = 7 if quick else 8       # all n! permutations
    NPATH = 8 if quick else 11      # Hamiltonian paths from 0
    NBAL = 11 if quick else 14      # balanced profiles
    NSEQ = 10 if quick else 12      # sequencings

    section('Sigma(L_pi) from the column ascents')
    ok1 = ok2 = True
    for n in range(1, NPERM + 1):
        for p in permutations(range(n)):
            s = sum(column_ascents(p, n))
            ok1 &= s == n * (n - 1) - sum(diffs(p, n))
            ok2 &= s == n * asc(p) + p[0] - p[-1]
    check('Sigma = n(n-1) - sum of the directed differences, every permutation, n <= %d' % NPERM, ok1)
    check('Sigma = n asc(pi) + pi(1) - pi(n), every permutation, n <= %d' % NPERM, ok2)

    section('Directed difference profiles: D_n(m), the rows T_n^c and the support sizes R_n')
    ok = True
    for n in range(1, NPERM + 1):
        fib = {}
        for p in permutations(range(n)):
            k = profile(p, n)
            fib[k] = fib.get(k, 0) + 1
        ok &= all(v % n == 0 for v in fib.values()) and fib == path_profiles(n)
    check('n divides every fibre D_n(m), and the counts from all n! permutations agree with paths from 0, n <= %d' % NPERM, ok)
    D = {}
    for n in range(1, NPATH + 1):
        t = time.time()
        D[n] = path_profiles(n)
        row = tc_row(D[n], n)
        if n in TC_ROWS:
            check('n = %2d: the row T_n^c(n-1), ..., T_n^c((n-1)^2)' % n, row == TC_ROWS[n], '%.1f s' % (time.time() - t))
    Rs = [len(D[n]) for n in range(1, NPATH + 1)]
    check('R_n = %s for n <= %d' % (R_N[:NPATH], NPATH), Rs == R_N[:NPATH], 'computed %s' % Rs)
    print('      (%s not rerun here)' % ('R_9 to R_12 are' if quick else 'R_12 = 301666 is'))
    ok_sym = ok_mass = ok_bd = ok_mod = True
    for n in range(1, NPATH + 1):
        row = tc_row(D[n], n)
        ok_sym &= row == row[::-1]
        ok_mass &= sum(row) == factorial(n) == sum(D[n].values())
        ok_mod &= all(v % n == 0 for v in row)
        if n >= 3:
            full = [0] * (n - 1) + row
            ok_bd &= full[n - 1] == n and full[n] == 0 and full[n + 1] == n
    check('T_n^c(m) = T_n^c(n(n-1) - m) and n | T_n^c(m), n <= %d' % NPATH, ok_sym and ok_mod)
    check('sum_m T_n^c(m) = sum_m D_n(m) = n!, n <= %d' % NPATH, ok_mass)
    check('T_n^c(n-1) = n, T_n^c(n) = 0, T_n^c(n+1) = n, 3 <= n <= %d' % NPATH, ok_bd)
    ok = True
    for n in range(2, NPATH + 1):
        for u in range(1, n):
            if gcd(u, n) != 1:
                continue
            for m, c in D[n].items():
                m2 = [0] * (n - 1)
                for d in range(1, n):
                    m2[(u * d) % n - 1] += m[d - 1]
                ok &= D[n].get(tuple(m2), 0) == c
    check('D_n is invariant under multiplication of the differences by a unit of Z_n, n <= %d' % NPATH, ok)
    ok = True
    for n in range(2, NPATH + 1):
        for m in D[n]:
            s = sum((d + 1) * c for d, c in enumerate(m))
            ok &= s % n != 0
            for q in range(2, n + 1):
                if n % q == 0:
                    ok &= sum(m[d - 1] for d in range(1, n) if d % q == 0) <= n - q
            g = n
            for d in range(1, n):
                if m[d - 1]:
                    g = gcd(g, d)
            ok &= g == 1
    check('every realizable profile meets the endpoint congruence, the coset bound and generation, n <= %d' % NPATH, ok)
    check('the nonzero D_4 and D_5 profiles are the listed ones', D[4] == D4 and D[5] == D5)
    grp = {}
    for m, c in D[6].items():
        s = sigma_of_profile(m, 6)
        a, b = grp.get(s, (0, 0))
        grp[s] = (a + 1, b + c)
    check('n = 6: the 59 profiles grouped by Sigma', grp == D6_GROUPED and sum(a for a, _ in grp.values()) == 59)

    section('Exact fibres: one step size, and two step sizes')
    ok = True
    for n in range(2, NPATH + 1):
        for dl in range(1, n):
            m = [0] * (n - 1)
            m[dl - 1] = n - 1
            ok &= D[n].get(tuple(m), 0) == (n if gcd(dl, n) == 1 else 0)
    check('D_n((n-1) e_delta) = n if gcd(delta, n) = 1 and 0 otherwise, n <= %d' % NPATH, ok)
    ok, cnt = True, 0
    for n in range(2, NPATH + 1):
        for a in range(1, n):
            d = gcd(a, n)
            if d < 2:
                continue
            for b in range(1, n):
                if b == a:
                    continue
                m = [0] * (n - 1)
                m[a - 1] = n - d
                m[b - 1] += d - 1
                e = b % d
                cnt += 1
                ok &= D[n].get(tuple(m), 0) == (n if gcd(e, d) == 1 else 0)
    check('D_n(m) with m_a = n - d, m_b = d - 1 (d = gcd(a, n) >= 2): n if gcd(b mod d, d) = 1, else 0', ok,
          '%d pairs (a, b), n <= %d' % (cnt, NPATH))

    section('Sequencings: the all-ones profile')
    seq = {}
    for n in range(2, NSEQ + 1):
        seq[n] = count_realize(tuple([1] * (n - 1)), n)
    ev = {n: seq[n] for n in seq if n % 2 == 0}
    check('D_n(1, ..., 1) = %s for even n <= %d (OEIS A141598)' % ([SEQ[n] for n in sorted(ev)], NSEQ),
          all(ev[n] == SEQ[n] for n in ev), 'computed %s' % [ev[n] for n in sorted(ev)])
    check('divided by n: 1, 2, 4, 24, 288, 3856 (OEIS A141599)',
          [ev[n] // n for n in sorted(ev)] == [1, 2, 4, 24, 288, 3856][:len(ev)])
    check('D_n(1, ..., 1) = 0 for odd n <= %d' % NSEQ, all(seq[n] == 0 for n in seq if n % 2))
    print('      (%s not rerun here)' % ('n = 12, 46272, and n = 14, 1250592, are' if quick else 'n = 14, 1250592, is'))

    section('Balanced profiles')
    for n in range(3, NBAL + 1):
        t = time.time()
        h = (n - 1) // 2
        Z = real = 0
        exc = set()
        values = {}
        for eps in product((-1, 0, 1), repeat=h):
            m = balanced(eps, n)
            if not endpoint_ok(m, n):
                Z += 1
                continue
            if realize(m, n):
                real += 1
            else:
                exc.add(eps)
            if n in DBAL:
                v = count_realize(m, n)
                values[v] = values.get(v, 0) + 1
        ok = (3 ** h, Z, real) == BAL[n] and exc == EXCEPTIONS.get(n, set())
        check('n = %2d: 3^h = %d, Z_n = %d, realizable %d, exceptions %s'
              % (n, BAL[n][0], BAL[n][1], BAL[n][2], sorted(EXCEPTIONS.get(n, [])) or 'none'), ok,
              'computed %d, %d, %d, %.1f s' % (3 ** h, Z, real, time.time() - t))
        if n in DBAL:
            check('n = %d: the values of D_n on the balanced profiles with the endpoint congruence' % n, values == DBAL[n],
                  str(sorted(values.items())))
    print('      (n = %d to 16 are not rerun here; n = 15 was checked once separately)' % (NBAL + 1) if NBAL < 14
          else '      (n = 15 and 16 are not rerun here; n = 15 was checked once separately)')
    # balanced-sum lemma
    ok = True
    for n in range(3, 17):
        h = (n - 1) // 2
        for eps in product((-1, 0, 1), repeat=h):
            m = balanced(eps, n)
            lhs = sum((d + 1) * c for d, c in enumerate(m)) % n
            rhs = (2 * sum((l + 1) * e for l, e in enumerate(eps)) + (n // 2 if n % 2 == 0 else 0)) % n
            ok &= lhs == rhs
    check('sum delta m_delta = 2 sum l eps_l (+ n/2 for even n) mod n on balanced profiles, n <= 16', ok)
    # Williams orderings with signs
    ws = []
    for n in (5, 7, 9, 11) if quick else (5, 7, 9, 11, 13):
        c = 0
        for signs in product((1, -1), repeat=n - 1):
            x, seen = 0, {0}
            for j, sg in enumerate(signs, 1):
                x = (x + sg * j) % n
                if x in seen:
                    break
                seen.add(x)
            else:
                c += 1
        ws.append(c)
    check('steps +-1, +-2, ..., +-(n-1): %s of the sign patterns give a Hamiltonian path' % [2, 4, 2, 6, 2][:len(ws)],
          ws == [2, 4, 2, 6, 2][:len(ws)])
    bad = all(len({sum(o[:i + 1]) % 5 for i in range(3)} | {0}) < 4 for o in set(permutations((2, 3, 3))))
    check('in Z_5 no ordering of 2, 3, 3 has distinct nonzero partial sums', bad)

    section('Column-ascent vectors (cyclic family against all Latin squares)')
    lec = {}
    for n in (4, 5, 6):
        cnt = {}
        for p in permutations(range(n)):
            k = tuple(column_ascents(p, n))
            cnt[k] = cnt.get(k, 0) + 1
        lec[n] = cnt
    ok = all(lec[n].get(ms, 0) == v for n in (4, 5) for ms, v, _ in LEC_TABLE[n])
    check('n = 4, 5: the cyclic counts of the table (at the arrangement listed)', ok)
    ok = all(lec[n].get(k[1:] + k[:1], 0) == c for n in lec for k, c in lec[n].items())
    ok &= all(lec[n].get(k, 0) == c for n in lec for k, c in lec[n].items() for k in [k[i:] + k[:i] for i in range(n)])
    check('the cyclic counts are invariant under cyclic shifts of the column vector, n = 4, 5, 6', ok)
    odd = [(n, ms) for n in (4, 5) for ms, v, _ in LEC_TABLE[n] if len({lec[n].get(k, 0) for k in distinct_arrangements(ms)}) > 1]
    print('INFO  multisets of the table whose arrangements do not all have the same cyclic count: %s; e.g. n = 4: '
          '(1,1,2,2) -> %d, (1,2,1,2) -> %d' % (odd, lec[4].get((1, 1, 2, 2), 0), lec[4].get((1, 2, 1, 2), 0)))
    check('n = 6: (3,3,3,4,4,4) occurs 4 times and (3,4,3,4,3,4) never', lec[6].get((3, 3, 3, 4, 4, 4), 0) == 4
          and lec[6].get((3, 4, 3, 4, 3, 4), 0) == 0)
    orders = (3, 4) if quick else (3, 4, 5)
    for n in orders:
        t = time.time()
        Ls = latin_squares(n)
        row = [0] * ((n - 1) ** 2 + 1)
        full = {}
        for L in Ls:
            k = tuple(square_ascents(L))
            row[sum(k)] += 1
            full[k] = full.get(k, 0) + 1
        check('n = %d: the row T_n(m) over all %d Latin squares' % (n, len(Ls)), row[n - 1:] == T_ROWS[n],
              '%.1f s' % (time.time() - t))
        if n in LEC_TABLE:
            check('n = %d: the full counts of the table' % n,
                  all(all(full.get(k, 0) == w for k in distinct_arrangements(ms)) for ms, _, w in LEC_TABLE[n]))
    if quick:
        print('      (n = 5, all 161280 Latin squares: full run only)')

    section('Endpoint-refined Eulerian numbers E(n, j, a, b)')
    NE = 6 if quick else 8
    ER = E_recursive(NE)
    ok_rec = ok_exp = True
    for n in range(1, NE + 1):
        En = E_enum(n)
        ok_rec &= {k: v for k, v in ER[n].items() if v} == En
        if n >= 2:
            ok_exp &= all(E_explicit(n, j, a, b) == En.get((j, a, b), 0)
                          for j in range(n) for a in range(n) for b in range(n) if a != b)
    check('the insertion recursion agrees with enumeration, n <= %d' % NE, ok_rec)
    check('the explicit inclusion-exclusion formula agrees with enumeration, 2 <= n <= %d' % NE, ok_exp)
    ok = True
    for n in range(2, NE + 1):
        for j in range(n):
            F0 = sum(ER[n].get((j, 0, b), 0) for b in range(n))
            F1 = sum(ER[n].get((j, n - 1, b), 0) for b in range(n))
            ok &= F0 == (eulerian(n - 1, j - 1) if j >= 1 else 0) and F1 == eulerian(n - 1, j)
    check('F(n, j, 0) = A(n-1, j-1) and F(n, j, n-1) = A(n-1, j) (Eulerian numbers), n <= %d' % NE, ok)
    ok = True
    for n in range(2, NPERM + 1):
        res = {}
        for p in permutations(range(n)):
            r = (n * asc(p) + p[0] - p[-1]) % n
            res[r] = res.get(r, 0) + 1
        ok &= 0 not in res and all(res.get(k) == factorial(n) // (n - 1) for k in range(1, n))
    check('exactly n!/(n-1) permutations have Sigma = k (mod n) for each k != 0, none for k = 0, n <= %d' % NPERM, ok)
    ok = all(tc_row_explicit(n) == TC_ROWS[n] for n in range(2, 11))
    check('the explicit formula reproduces every row T_n^c for 2 <= n <= 10', ok)

    el = time.time() - T0
    print('\n%d checks, %d passed, %d failed, %.0f s' % (len(RESULTS), sum(RESULTS), len(RESULTS) - sum(RESULTS), el))
    return all(RESULTS)


if __name__ == '__main__':
    sys.exit(0 if main('--quick' in sys.argv) else 1)
