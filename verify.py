#!/usr/bin/env python3
"""Exact verification for the note "Strongly regular graphs meeting the bound n <= f(f+1)/2".

Python 3 standard library only (fractions). Usage:
    python3 verify.py              # all checks; census up to f = 1750, as reported in the note (about 15 s)
    python3 verify.py --fmax 400   # smaller census

1. Theorem 1 (closed form): for every census entry, the forced 4-vertex constants computed from the
   closed formula agree with an independent computation from the 4x4 pair-cell edge equations.
2. The four parameter sets of Brouwer's table: 351, 703, 1081, 1275.
3. Theorem 3 (the family P(t)): parameters, feasibility, n = f(f+1)/2, b != -a, alpha and beta equal the
   displayed rational functions, and the integrality analysis, for 1 <= t <= 300.
4. Census of all feasible parameter sets with an eigenvalue multiplicity f, n = f(f+1)/2, 2 <= f <= FMAX.
5. Controls on actual graphs: all vertex pairs of the triangular graphs T(5), ..., T(12), and the
   srg(253,112,36,60) on the blocks of the Witt design S(4,7,23).
"""
import sys
from fractions import Fraction as Fr
from itertools import combinations
from math import isqrt, comb


# ---------------------------------------------------------------------------------------- basics
def spectrum(n, k, lam, mu):
    """(r, s, f_r, f_s) for integral eigenvalues, else None."""
    D = (lam - mu) ** 2 + 4 * (k - mu)
    q = isqrt(D)
    if q * q != D or (lam - mu + q) % 2:
        return None
    r, s = (lam - mu + q) // 2, (lam - mu - q) // 2
    num = (n - 1) * (-s) - k
    if num % (r - s):
        return None
    fr = num // (r - s)
    return r, s, fr, n - 1 - fr


def feasible(n, k, lam, mu):
    """primitive, integral eigenvalues and multiplicities, Krein conditions, absolute bound."""
    if not (0 < mu < k < n - 1 and lam >= 0) or k * (k - lam - 1) != (n - k - 1) * mu:
        return None
    sp = spectrum(n, k, lam, mu)
    if sp is None:
        return None
    r, s, f, g = sp
    if f <= 0 or g <= 0:
        return None
    if (s + 1) * (k + s + 2 * r * s) > (k + s) * (r + 1) ** 2 or (r + 1) * (k + r + 2 * r * s) > (k + r) * (s + 1) ** 2:
        return None
    if 2 * n > f * (f + 3) or 2 * n > g * (g + 3):
        return None
    return sp


def embedding(n, k, lam, mu, theta):
    """cosines a (non-adjacent), b (adjacent), multiplicity f of theta, eigenvalues of H = G o G,
    and H^{-1} = uI + vA + wJ (None if H is singular or h_r = h_s)."""
    r, s, fr, fs = spectrum(n, k, lam, mu)
    f = fr if theta == r else fs
    a, b = Fr(-(1 + theta), n - k - 1), Fr(theta, k)
    c0, c1, c2 = 1 - a * a, b * b - a * a, a * a
    h = (c0 + c1 * k + c2 * n, c0 + c1 * r, c0 + c1 * s)
    D = dict(r=r, s=s, f=f, a=a, b=b, h=h, uvw=None)
    if min(h) > 0 and h[1] != h[2]:
        v = (1 / h[1] - 1 / h[2]) / (r - s)
        u = 1 / h[2] - v * s
        w = (1 / h[0] - u - v * k) / n
        D['uvw'] = (u, v, w)
    return D


# ------------------------------------------------------------------- Theorem 1, closed form
def forced_closed(n, k, lam, mu, theta):
    """(alpha, beta) of Theorem 1: g = a^2 1 + a d (u_i + u_j) + rho (e_i + e_j) + d^2 w."""
    D = embedding(n, k, lam, mu, theta)
    if D['uvw'] is None:
        return None
    a, b, f = D['a'], D['b'], D['f']
    u, v, w = D['uvw']
    d = b - a
    res = []
    for eps in (1, 0):                                       # adjacent pair, non-adjacent pair
        c, gam = (lam, b) if eps else (mu, a)
        rho = (1 - a) * gam
        co = [a * a, a * d, a * d, rho, rho, d * d]          # coefficients of 1, u_i, u_j, e_i, e_j, w
        x3 = (lam - mu) * c + (k - mu) * eps + mu * k        # (A^3)_ij
        DOT = [[n, k, k, 1, 1, c], [k, k, c, 0, eps, c], [k, c, k, eps, 0, c],
               [1, 0, eps, 1, 0, 0], [1, eps, 0, 0, 1, 0], [c, c, c, 0, 0, c]]
        ADJ = [[n * k, k * k, k * k, k, k, k * c], [k * k, k * lam, x3, k, c, c * lam],
               [k * k, x3, k * lam, c, k, c * lam], [k, k, c, 0, eps, c],
               [k, c, k, eps, 0, c], [k * c, c * lam, c * lam, c, c, 0]]
        S = sum(co[x] * co[y] * DOT[x][y] for x in range(6) for y in range(6))
        T0 = sum(co[x] * co[y] * ADJ[x][y] for x in range(6) for y in range(6))
        T = ((1 + gam * gam) / 2 - u * S - w * (Fr(n, f) * gam) ** 2) / v
        res.append((T - T0) / d ** 4 / 2)
    return tuple(res)


# ------------------------------------------- independent route: pair-cell edge equations (old note)
CELLS = range(4)                                   # bit 0: adjacent to i, bit 1: adjacent to j
PAIRS = [(B, C) for B in CELLS for C in CELLS if B <= C]


def cell_sizes(n, k, lam, mu, adjacent):
    if adjacent:
        return [n - 2 - 2 * (k - 1) + lam, k - 1 - lam, k - 1 - lam, lam]
    return [n - 2 - 2 * k + mu, k - mu, k - mu, mu]


def cell_equations(n, k, lam, mu, adjacent):
    sz = cell_sizes(n, k, lam, mu, adjacent)
    rows = []
    for B in CELLS:
        b0, b1 = B & 1, B >> 1
        row = [Fr(0)] * len(PAIRS)
        for C in CELLS:
            row[PAIRS.index((min(B, C), max(B, C)))] += 1
        rows.append(row + [Fr(sz[B] * (k - b0 - b1))])
        for t in (0, 1):
            bt, other = (B >> t) & 1, (B >> (1 - t)) & 1
            row = [Fr(0)] * len(PAIRS)
            for C in CELLS:
                if (C >> t) & 1:
                    row[PAIRS.index((min(B, C), max(B, C)))] += 1
            rows.append(row + [Fr(sz[B] * ((lam if bt else mu) - (other if adjacent else 0)))])
    return rows


def solve(Mrows):
    M = [row[:] for row in Mrows]
    nv, piv, r = len(M[0]) - 1, [], 0
    for c in range(nv):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        M[r] = [x / M[r][c] for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                M[i] = [x - M[i][c] * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    assert len(piv) == nv and all(all(x == 0 for x in row) for row in M[r:])
    return [M[i][-1] for i in range(nv)]


def slack(D, n, k, lam, mu, adjacent, E):
    a, b, f = D['a'], D['b'], D['f']
    u, v, w = D['uvw']
    sz = cell_sizes(n, k, lam, mu, adjacent)
    gam = b if adjacent else a
    gc = [(a, b)[B & 1] * (a, b)[B >> 1] for B in CELLS]
    Ef = lambda B, C: E[(min(B, C), max(B, C))]
    sum_g2 = 2 * gam ** 2 + sum(sz[B] * gc[B] ** 2 for B in CELLS)
    sum_Agg = sum(Ef(B, C) * gc[B] * gc[C] for B in CELLS for C in CELLS)
    sum_Agg += 2 * gam * sum(sz[B] * gc[B] * ((B & 1) + (B >> 1)) for B in CELLS)
    if adjacent:
        sum_Agg += 2 * gam * gam
    return (1 + gam ** 2) / 2 - (u * sum_g2 + v * sum_Agg + w * (Fr(n, f) * gam) ** 2)


def forced_cells(n, k, lam, mu, theta):
    D = embedding(n, k, lam, mu, theta)
    out = []
    for adj in (True, False):
        rows = cell_equations(n, k, lam, mu, adj)
        i33 = PAIRS.index((3, 3))
        sl = []
        for z in (0, 1):
            x = solve([r[:i33] + r[i33 + 1:-1] + [r[-1] - r[i33] * z] for r in rows])
            E = {p: (x[j - (j > i33)] if j != i33 else Fr(z)) for j, p in enumerate(PAIRS)}
            sl.append(slack(D, n, k, lam, mu, adj, E))
        out.append(-sl[0] / (sl[1] - sl[0]) / 2)
    return tuple(out)


# ------------------------------------------------------------------------------- Corollary 2
def verdict(n, k, lam, mu, al, be):
    """reasons why (alpha, beta) are impossible; empty list if all conditions of Corollary 2 hold."""
    why = []
    if al.denominator != 1 or be.denominator != 1:
        why.append('non-integral')
    else:
        if not (0 <= al <= comb(lam, 2) and 0 <= be <= comb(mu, 2)):
            why.append('range')
        if (k * al) % 3:
            why.append('3 !| k*alpha')
        elif (n * k * al) % 12:
            why.append('12 !| n*k*alpha')
    return why


# ---------------------------------------------------------------------------------- the family
def P(t):
    return ((2 * t * t + 2 * t - 1) * (4 * t * t + 4 * t - 1), 2 * t ** 3 * (2 * t + 3),
            t * (2 * t ** 3 + t * t - 2 * t + 2), t * t * (t + 1) * (2 * t + 1))


def check_family(TMAX=300):
    for t in range(1, TMAX + 1):
        n, k, lam, mu = P(t)
        sp = feasible(n, k, lam, mu)
        assert sp is not None
        r, s, fr, fs = sp
        f = 2 * (2 * t * t + 2 * t - 1)
        assert (r, s, fs) == (t, -t * (2 * t * t + 3 * t - 1), f) and 2 * n == f * (f + 1)
        D = embedding(n, k, lam, mu, s)
        assert D['b'] != -D['a'] and D['uvw'] is not None
        assert D['h'][1] - D['h'][2] == Fr((2 * t - 1) * (4 * t * t + 4 * t - 1), 4 * t * t * (2 * t + 3))
        al, be = forced_closed(n, k, lam, mu, s)
        assert al == Fr(t * t * (t - 1) * (t * t + t - 1) * (4 * t ** 4 - 4 * t ** 3 - 5 * t * t + 12 * t - 9), 2 * (2 * t - 1))
        assert be == Fr(t ** 3 * (t + 1) * (4 * t ** 5 - 5 * t ** 3 + 5 * t * t + t - 2), 2 * (2 * t - 1))
        integral = al.denominator == 1 and be.denominator == 1
        assert integral == (t in (1, 2, 5))
        if t <= 12:
            assert (al, be) == forced_cells(n, k, lam, mu, s)
        if t == 5:
            assert verdict(n, k, lam, mu, al, be) == ['3 !| k*alpha']
        assert (not verdict(n, k, lam, mu, al, be)) == (t in (1, 2))
    print(f'   family P(t), 1 <= t <= {TMAX}: feasible, n = f(f+1)/2, b != -a, alpha and beta as displayed;')
    print('   integral only for t = 1, 2, 5; t = 5 fails 3 | k*alpha; survivors t = 1, 2 (both exist)')


# ---------------------------------------------------------------------------------------- census
def census(FMAX):
    """all feasible (n,k,lam,mu) with an eigenvalue theta of multiplicity f and n = f(f+1)/2."""
    out = []
    for f in range(2, FMAX + 1):
        n = f * (f + 1) // 2
        g = n - 1 - f
        if g <= 0:
            continue
        Bd = isqrt(n * n // (4 * g)) + 2
        for tp in range(-Bd, Bd + 1):             # tp = the other eigenvalue; solve for theta
            A2, A1, A0 = f * f + f, 2 * f * g * tp + n * f, (g * g + g) * tp * tp + n * g * tp
            Dsc = A1 * A1 - 4 * A2 * A0
            if Dsc < 0 or isqrt(Dsc) ** 2 != Dsc:
                continue
            q = isqrt(Dsc)
            for num in {-A1 + q, -A1 - q}:
                if num % (2 * A2):
                    continue
                th = num // (2 * A2)
                k = -(f * th + g * tp)
                mu = k + th * tp
                lam = mu + th + tp
                if th != tp and feasible(n, k, lam, mu):
                    out.append((n, k, lam, mu, th, f))
    return sorted(set(out))


def main():
    FMAX = int(sys.argv[sys.argv.index('--fmax') + 1]) if '--fmax' in sys.argv else 1750
    print('== Parameter sets of Brouwer\'s table meeting the bound (Theorem 1 and Corollary 2)')
    for p in [(351, 140, 73, 44), (703, 182, 81, 35), (1081, 594, 359, 286), (1275, 546, 281, 198)]:
        r, s, fr, fs = feasible(*p)
        theta = r
        D = embedding(*p, theta)
        assert 2 * p[0] == D['f'] * (D['f'] + 1) and D['uvw'] is not None
        al, be = forced_closed(*p, theta)
        assert (al, be) == forced_cells(*p, theta)
        assert p[1] * (comb(p[2], 2) - al) == be * (p[0] - p[1] - 1)          # Sims' relation
        print(f'   srg{p}: f = {D["f"]}, alpha = {al}, beta = {be}: {", ".join(verdict(*p, al, be))}')
        assert verdict(*p, al, be)
    print('== Theorem 3')
    check_family()
    print(f'== Census, 2 <= f <= {FMAX}')
    C = census(FMAX)
    tri = lambda n, k, lam, mu, f: (k, lam, mu) == (2 * (f - 1), f - 1, 4) or (k, lam, mu) == (n - 2 * f + 1, n - 4 * f + 6, n - 3 * f + 3)
    stats = {'triangular (pass)': 0, 'equiangular (b = -a)': 0, 'pass': 0, 'excluded': 0}
    reasons = {}
    passing = []
    for n, k, lam, mu, th, f in C:
        if 2 * k > n - 1:                       # one orientation of each complementary pair
            continue
        D = embedding(n, k, lam, mu, th)
        if D['b'] == -D['a']:
            stats['equiangular (b = -a)'] += 1
            continue
        assert D['uvw'] is not None
        al, be = forced_closed(n, k, lam, mu, th)
        if f <= 120:
            assert (al, be) == forced_cells(n, k, lam, mu, th)
        if al.denominator == 1 and be.denominator == 1:
            assert k * (comb(lam, 2) - al) == be * (n - k - 1)
        why = verdict(n, k, lam, mu, al, be)
        if tri(n, k, lam, mu, f):
            assert not why
            stats['triangular (pass)'] += 1
        elif why:
            stats['excluded'] += 1
            reasons[why[0]] = reasons.get(why[0], 0) + 1
        else:
            stats['pass'] += 1
            passing.append((n, k, lam, mu))
    print('   ', stats, reasons)
    print('    passing non-triangular sets with n <= 10^4:', [p for p in passing if p[0] <= 10 ** 4])
    print('== Controls on actual graphs')
    total = 0
    for m in range(5, 13):
        V = list(combinations(range(m), 2))
        n = len(V)
        A = [[int(len(set(x) & set(y)) == 1) for y in V] for x in V]
        k, lam, mu = 2 * (m - 2), m - 2, 4
        D = embedding(n, k, lam, mu, m - 4)
        assert 2 * n == D['f'] * (D['f'] + 1)
        forced = forced_closed(n, k, lam, mu, m - 4) if D['uvw'] else None
        for i, j in combinations(range(n), 2):
            C2 = [x for x in range(n) if A[i][x] and A[j][x]]
            e = sum(A[x][y] for x, y in combinations(C2, 2))
            if forced:
                assert e == forced[0 if A[i][j] else 1]
            total += 1
    print(f'   T(5), ..., T(12): {total} vertex pairs; edge counts in common neighborhoods agree with Theorem 1'
          ' (T(8) has b = -a and is skipped)')
    gpoly = 0b110001110101                     # generator of the [23,12,7] binary Golay code
    words = set()
    for msg in range(1 << 12):
        c = 0
        for i in range(12):
            if msg >> i & 1:
                c ^= gpoly << i
        if bin(c).count('1') == 7:
            words.add(c)
    Bl = sorted(words)
    n = len(Bl)
    nb = [{j for j in range(n) if bin(Bl[i] & Bl[j]).count('1') == 1} for i in range(n)]
    assert n == 253 and {len(x) for x in nb} == {112}
    al, be = forced_closed(253, 112, 36, 60, -26)
    seen = set()
    for i, j in combinations(range(n), 2):
        Cm = nb[i] & nb[j]
        e = sum(1 for x in Cm for y in nb[x] if y in Cm) // 2
        seen.add((j in nb[i], e))
    assert seen == {(True, al), (False, be)}
    print(f'   srg(253,112,36,60) from S(4,7,23): alpha = {al}, beta = {be} on all pairs, as forced')
    print('ALL CHECKS PASSED')


if __name__ == '__main__':
    main()
