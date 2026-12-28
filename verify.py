#!/usr/bin/env python3
"""Exact finite checks for Strong Atiyah ranks and tree amalgams (v1.0.0).

Run with Python 3.9 or later. No files, network access or third-party modules
are required. These experiments test examples and failure modes of the
formulas. The arguments for general groups are in the accompanying paper.
"""

import random
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import gcd

if not __debug__:
    raise RuntimeError("Assertions are required. Run Python without -O or -OO.")


def rank(columns):
    """Rank over the rationals via fraction-free elimination of integer columns."""
    pivots = {}
    for col in columns:
        c = {i: v for i, v in col.items() if v}
        while c:
            a = min(c)
            if a not in pivots:
                pivots[a] = c
                break
            b = pivots[a]
            s, t = b[a], c[a]
            c = {i: s * c.get(i, 0) - t * b.get(i, 0) for i in c.keys() | b.keys()}
            common = 0
            for v in c.values():
                common = gcd(common, v)
            if common == 0:
                break
            c = {i: v // common for i, v in c.items() if v}
    return len(pivots)


def add(c, i, v):
    c[i] = c.get(i, 0) + v


def subsets(a):
    a = tuple(a)
    for k in range(len(a) + 1):
        yield from combinations(a, k)


def window(n, action, u, v, terms, levels, clip=False):
    """Left multiplication in a finite-by-cyclic extension, with all output rows."""
    cols = []
    levels = tuple(levels)
    for level, h, j in product(levels, range(n), range(v)):
        c = {}
        for row, col, shift, a, coeff in terms:
            if col == j and (not clip or level + shift in levels):
                assert 0 <= row < u
                add(c, (row, level + shift, action(a, shift, h)), coeff)
        cols.append(c)
    return rank(cols)


def cyclic_rank_units(n, alpha, u, v, terms):
    """Independently compute n times the rank by central Laurent matrices.

    If alpha has order m, <t^m> is central of index n*m. After a common
    monomial shift every entry is a polynomial. Enough distinct evaluations
    detect every nonzero minor up to the largest possible degree.
    """
    m = 1
    while pow(alpha, m, n) != 1:
        m += 1
    cols = []
    for level, h, j in product(range(m), range(n), range(v)):
        col = []
        for row, source, shift, a, coeff in terms:
            if j == source:
                power, out = divmod(level + shift, m)
                target = (row, out, (a + pow(alpha, shift, n) * h) % n)
                col.append((target, power, coeff))
        cols.append(col)
    powers = {power for col in cols for _, power, _ in col}
    low = min(powers)
    size = n * m * min(u, v)
    degree = size * (max(powers) - low)

    def specialize(z):
        for col in cols:
            c = {}
            for target, power, coeff in col:
                add(c, target, coeff * z ** (power - low))
            yield c

    best = 0
    for z in range(1, degree + 2):
        best = max(best, rank(specialize(z)))
        if best == size:
            break
    return Q(best, m)


def check_interval():
    """Check exact averaging examples and sampled skew Laurent matrices."""
    rng = random.Random(39091)
    tested = 0
    for n, alpha in [(2, 1), (3, 2), (4, 3), (5, 2)]:

        def action(a, i, h):
            return (a + pow(alpha, i, n) * h) % n

        for w in (1, 2, 4):
            # The common scalar n in the projection numerator is harmless.
            terms = [(0, j, j * w, a, 1) for j in (0, 1) for a in range(n)]
            for l in range(n * w + 3):
                assert window(n, action, 1, 2, terms, range(l)) == l + min(w, l)
                assert window(n, action, 1, 2, terms, range(l), True) == l
            tested += 1
        for _ in range(9):
            u, v = rng.randint(1, 2), rng.randint(1, 3)
            lo, w = rng.randint(-2, 0), rng.randint(0, 2)
            terms = [
                (
                    rng.randrange(u),
                    rng.randrange(v),
                    rng.randint(lo, lo + w),
                    rng.randrange(n),
                    rng.choice((-2, -1, 1, 2)),
                )
                for _ in range(6)
            ]
            J = n * w * min(u, v)
            r = [window(n, action, u, v, terms, range(l)) for l in range(J + 5)]
            inc = [b - a for a, b in zip(r, r[1:])]
            assert inc == sorted(inc, reverse=True) and min(inc) >= 0
            R = cyclic_rank_units(n, alpha, u, v, terms)
            assert inc[J] == R
            assert max(inc[J:]) == min(inc[J:]) and R <= n * min(u, v)
            assert sum(q > R for q in inc) <= w * R
            assert all(l * R <= q <= (l + w) * R for l, q in enumerate(r))
            assert window(n, action, u, v, terms, range(-2, 2)) == r[4]
            tested += 1
    assert tested == 48
    print("cyclic and skew intervals", tested, "including 36 Laurent rank comparisons")


def check_cut():
    """Compare the one-loop objective with full-output interval ranks."""
    # V4 with order-three automorphism permuting the three nonzero characters.
    V = range(4)
    aut = (0, 2, 3, 1)

    def action(a, shift, h):
        for _ in range(shift % 3):
            h = aut[h]
        return a ^ h

    def chi(i, a):
        return (-1) ** bin(i & a).count("1")

    sigma = {
        i: next(j for j in V if all(chi(j, aut[a]) == chi(i, a) for a in V)) for i in V
    }
    assert len(set(sigma.values())) == 4
    masks = [set(x) for x in subsets(V)]

    def coeffs(L, j, k):
        return [(0, j, k, a, sum(chi(i, a) for i in L)) for a in V]

    # C = [P_S + P_T t, P_U]. The two incidences must see one L.
    cases = strict = 0
    for S, T in product(masks, repeat=2):
        for U in (set(), {0, 2}):
            terms = coeffs(S, 0, 0) + coeffs(T, 0, 1) + coeffs(U, 1, 0)
            incs = [window(4, action, 1, 2, terms, range(j)) for j in (4, 5, 6)]
            slope = incs[1] - incs[0]
            assert slope == incs[2] - incs[1]

            def cost(L):
                return (S & L) | (T & {sigma[i] for i in L})

            best = max(
                len(L) + len(B) - len(cost(L) | (U & B))
                for L, B in product(masks, repeat=2)
            )
            assert 8 - best == slope
            untwisted = max(
                len(L) + len(B) - len(((S | T) & L) | (U & B))
                for L, B in product(masks, repeat=2)
            )
            strict += untwisted != best
            if S == {1} and T == {sigma[1]} and not U:
                assert (8 - best, 8 - untwisted) == (1, 2)
            cases += 1
    assert (cases, strict) == (512, 76)
    assert min(len(M) + 4 - len(M) for M in masks) == 4
    assert min(len(M) + 4 - len(N) for M, N in product(masks, repeat=2)) == 0
    print("tree cut vs two matrices", cases, "twist-sensitive", strict)


def check_heisenberg():
    # Section (i,j,0). Multiplication by (u,v,0) picks up central exponent u*j.
    F = set(product(range(9), repeat=2))
    K = set(product(range(2), repeat=2))
    KF = {(i + u, j + v) for i, j in F for u, v in K}
    assert 2 * 2 * (len(KF) - len(F)) < len(F)
    E = {(i - a, j - b) for i, j in F for a, b in F if (i, j) < (a, b)}
    # D=e[[1,Y],[X,YX]], e the C2 average. On its trivial character,
    # specialize the Laurent centre to 2. Full column rank certifies a nonzero minor.
    terms = [(0, 0, 0, 0), (0, 1, 0, 1), (1, 0, 1, 0), (1, 1, 1, 1)]

    def mat(A, twist):
        cols = []
        for (i, j), c in product(sorted(A), (0, 1)):
            # Multiply each column by 2^8 to clear all negative exponents.
            cols.append(
                {
                    (r, i + u, j + v): 2 ** (8 + twist * u * j)
                    for r, col, u, v in terms
                    if col == c
                }
            )
        return rank(cols)

    ranks = []
    for twist in (1, 0):
        pair = []
        for A in (E, E | {(0, 0)}):
            q = mat(A, twist)
            want = 2 * len(A) if twist else len(A | {(i, j + 1) for i, j in A})
            assert q == want
            pair.append(q)
        ranks.append(Q(pair[1] - pair[0], 2))
    assert ranks == [1, Q(1, 2)]
    print("Heisenberg cocycle and erased cocycle", *(str(r) for r in ranks))


def check_affine():
    for num, den in [(2, 1), (3, 2)]:
        lam = Q(num, den)
        one, x, t = (Q(0), 0), (Q(1), 0), (Q(0), 1)

        def mul(a, b):
            return (a[0] + lam ** a[1] * b[0], a[1] + b[1])

        def inv(a):
            return (-(lam ** (-a[1])) * a[0], -a[1])

        def key(a):
            return (a[1], a[0])

        assert mul(mul(t, (Q(den), 0)), inv(t)) == (num, 0)
        assert mul(t, x) != mul(x, t)
        shifts = (one, x, t)
        steps = [lam ** (-i) * num**2 for i in range(3)]
        assert all(step.denominator == 1 for step in steps)
        steps = [step.numerator for step in steps]
        L = 2 * sum(steps) + 1
        F = {(lam**i * Q(k, num**2), i) for k in range(L) for i in range(3)}
        KF = {mul(g, h) for g in shifts for h in F}
        assert len(KF) - len(F) == L + sum(steps)
        assert 2 * (len(KF) - len(F)) < len(F)
        E = {mul(f, inv(h)) for f in F for h in F if key(f) < key(h)}
        assert all(key(b) < key(one) for b in E)

        def rk(A):
            # Column blocks of [e,xe,te] over the C2 kernel, doubled.
            def cols():
                for g, h in product(shifts, A):
                    k = mul(g, h)
                    for _ in range(2):
                        yield {(k, 0): 1, (k, 1): 1}

            return rank(cols())

        assert rk(E | {one}) - rk(E) == 1
        assert (len(F), len(E)) == {2: (45, 100), 3: (117, 296)}[num]
        print("affine dilation", num, den, "window", len(F), "past", len(E))


def check_torsion():
    def compose(a, b):
        return tuple(a[j] for j in b)

    def power(a, k):
        z = tuple(range(len(a)))
        for _ in range(k):
            z = compose(a, z)
        return z

    def cycles(a):
        left, lengths = set(range(len(a))), []
        while left:
            i = next(iter(left))
            k = 0
            while i in left:
                left.remove(i)
                k += 1
                i = a[i]
            lengths.append(k)
        return sorted(lengths)

    candidates = 0
    for p, b in ((2, 3), (3, 2)):
        for m in range(1, 7):
            I = tuple(range(m))
            perms = list(permutations(I))
            torsion = [a for a in perms if power(a, p) == I and a != I]
            for x in perms:
                if cycles(power(x, p)) != cycles(power(x, b)):
                    continue
                for a in torsion:
                    if compose(a, x) == compose(x, a):
                        candidates += 1
                        assert cycles(x) != cycles(compose(a, x))
    assert candidates == 223
    # An independent control: the digit shear intertwines two equal-step
    # actions. It need not satisfy the unequal-power relation.
    digits = 0
    for p, depth in ((2, 3), (3, 2), (5, 2)):
        for i, ell, u, c in product(
            range(depth), range(1, p), range(p), range(p**depth)
        ):
            s = p**i

            def conjugator(u, c):
                return ((u + ell * ((c // s) % p)) % p, c)

            left = conjugator(u, (c + s) % p**depth)
            right = conjugator(u, c)
            assert left == ((right[0] + ell) % p, (right[1] + s) % p**depth)
            digits += 1
    assert digits == 1156
    print("excluded finite torsion pairs", candidates, "digit controls", digits)


def check_forest():
    """Check full columns for free group balls on the trivial character."""

    def step(g, w):
        return w[1:] if w and w[0] == -g else (g,) + w

    ball = {()}
    for radius in range(5):
        assert rank(({w: 1, step(a, w): -1} for w in ball for a in (1, 2))) == 2 * len(
            ball
        )
        if radius != 4:
            ball |= {step(a, w) for a in (-2, -1, 1, 2) for w in ball}
    assert len(ball) == 161
    print("Free-tree full columns", len(ball), 2 * len(ball))


def check_flags():
    # A row holds one actual step or a repetition at each vertex.
    # Each edge marks its distinct common jumps in two local lists.
    def schedule(depths, edges):
        rows = [[i] for i in range(1, depths[0] + 1)]
        for v, (parent, a, b) in enumerate(edges, 1):
            assert len(a) == len(b)
            new, i, j = [], 0, 1
            for source, target in zip(a, b):
                while rows[i][parent] != source:
                    new.append(rows[i] + [0])
                    i += 1
                while j < target:
                    new.append([0] * v + [j])
                    j += 1
                new.append(rows[i] + [j])
                i += 1
                j += 1
            new.extend(r + [0] for r in rows[i:])
            new.extend([0] * v + [k] for k in range(j, depths[v] + 1))
            rows = new
        for v, d in enumerate(depths):
            assert [r[v] for r in rows if r[v]] == list(range(1, d + 1))
        for v, (parent, a, b) in enumerate(edges, 1):
            assert [
                (r[parent], r[v]) for r in rows if r[parent] in a or r[v] in b
            ] == list(zip(a, b))
        return rows

    count = 0
    for n in range(2, 18):
        chain = [(i, [2], [1]) for i in range(n - 1)]
        assert len(schedule([2] * n, chain)) == n + 1
        count += 1
    rng = random.Random(813)
    for _ in range(200):
        depths = [rng.randrange(1, 7) for _ in range(12)]
        edges = []
        for v in range(1, 12):
            parent = rng.randrange(v)
            k = rng.randrange(1 + min(depths[v], depths[parent]))
            a, b = [sorted(rng.sample(range(1, depths[i] + 1), k)) for i in (parent, v)]
            edges.append((parent, a, b))
        schedule(depths, edges)
        count += 1
    assert count == 216
    schedule([0, 2, 0], [(0, [], []), (1, [], [])])
    print("synchronized finite trees", count, "plus a zero-depth case")


def check_rounding():
    # Model the system subspaces by constant subspaces of F_2^3 on four fibres.
    zero = frozenset([0])

    def span(vs):
        L = zero
        for v in vs:
            L = L | {a ^ v for a in L}
        return L

    lattice = {span(vs) for vs in subsets(range(1, 8))}
    assert len(lattice) == 16

    def dim(L):
        return len(L).bit_length() - 1

    def average(S):
        return Q(sum(map(dim, S)), len(S))

    def maximizer(S, t):
        score = {L: average([L & s for s in S]) - t * dim(L) for L in lattice}
        m = max(score.values())
        best = [L for L in lattice if score[L] == m]
        P = span(set().union(*best))
        assert P in best
        return P, len(best) > 1

    breaks = sorted({Q(j, k) for k in (4, 8, 12) for j in range(k + 1)})
    tests = ties = strict = 0
    rng = random.Random(95)
    ordered = sorted(lattice, key=lambda s: sorted(s))
    for _ in range(36):
        S = [rng.choice(ordered) for _ in range(4)]
        mult = [rng.randrange(8) for _ in range(3)]

        def im(L):
            return frozenset(
                (mult[0] if j & 1 else 0)
                ^ (mult[1] if j & 2 else 0)
                ^ (mult[2] if j & 4 else 0)
                for j in L
            )

        T = list(map(im, S))
        total = image = 0
        for l, r in zip(breaks, breaks[1:]):
            for t in (l, (l + r) / 2):
                if not t:
                    continue
                P, tie = maximizer(S, t)
                Z, _ = maximizer(T, t)
                assert im(P) <= Z
                ties += int(tie)
                tests += 1
                if t != l:
                    total += (r - l) * dim(P)
                    image += (r - l) * dim(im(P))
        assert total == average(S) and image <= average(T)
        strict += int(image < average(T))
    assert tests == 1116 and ties and strict
    # Non-normal double cosets in S3 over <(12)>.
    P = set(permutations(range(3)))
    H = {(0, 1, 2), (1, 0, 2)}

    def mul(a, b):
        return tuple(a[i] for i in b)

    def coset(a):
        return frozenset(mul(a, b) for b in H)

    orbits = {frozenset(coset(mul(h, g)) for h in H) for g in P}
    assert sorted(map(len, orbits)) == [1, 2]
    for g in P:
        inv = tuple(g.index(i) for i in range(3))
        J = H & {mul(mul(g, h), inv) for h in H}
        assert len({coset(mul(h, g)) for h in H}) * len(J) == len(H)
        for b in J:
            assert mul(mul(inv, b), g) in H
    print("finite rounding comparisons", tests, "ties", ties, "strict averages", strict)


def check_past():
    """Strict boundary and translation invariance are both essential."""
    for width in range(1, 9):

        def size(j):
            levels = set(range(j))
            return len(levels | {i + width for i in levels})

        # [1, t^width] has rank 1. F of size width gives boundary equality.
        assert size(width) - width == width
        assert size(width) - size(width - 1) == 2
        assert size(width + 1) - size(width) == 1

    def weight(A):
        return len(A) + int(0 in A)

    for n in range(1, 17):
        past = set(range(-n, 0))
        assert weight(past | {0}) - weight(past) == 2
        assert weight(set(range(n))) == n + 1
    print("strict boundary and weighted translates checked")


def check_nonsplit():
    """A central extension of the Klein bottle group, with right order (j,i)."""

    def mul(g, h):
        i, j = g
        k, l = h
        return (i + (-k if j % 2 else k), j + l)

    def inv(g):
        i, j = g
        return (i if j % 2 else -i, -j)

    def negative(g):
        return (g[1], g[0]) < (0, 0)

    one, x, t = (0, 0), (1, 0), (0, 1)
    terms = (one, x, t, (-1, 1))
    F = set(product(range(-8, 9), range(8)))
    KF = {mul(g, f) for g in terms for f in F}

    def past(A, reverse=False):
        return {
            h
            for f, g in product(A, repeat=2)
            for h in [mul(inv(f), g) if reverse else mul(f, inv(g))]
            if negative(h)
        }

    E = past(F)
    assert (len(F), len(KF), len(E)) == (136, 169, 247)
    assert 4 * (len(KF) - len(F)) < len(F)

    def columns(A, twist):
        # In a^b x^i t^j coordinates the additional a-exponent is j*k.
        for f, b, col in product(sorted(A), range(2), range(2)):
            c = {}
            for row in range(2):
                g = terms[2 * row + col]
                c[(row, mul(g, f), (b + twist * g[1] * f[0]) % 2)] = 1
            yield c

    for twist, expected in [(1, (749, 752)), (0, (510, 512))]:
        pair = tuple(rank(columns(A, twist)) for A in (E, E | {one}))
        assert pair == expected
        # The Schur entry (1-a)x^{-1}t has normalized rank 1/2.
        assert Q(pair[1] - pair[0], 2) == 1 + Q(twist, 2)
    shifted = {mul(f, (100, 0)) for f in F}
    assert past(shifted) == E

    def support(A):
        return A | {mul(t, f) for f in A}

    boundary = len(support(shifted)) - len(shifted)
    assert boundary == 17 and 2 * boundary < len(shifted)
    wrong = past(shifted, True)
    assert [len(support(A | {one})) - len(support(A)) for A in (E, wrong)] == [1, 2]
    print("nonsplit extension 749 -> 752, erased 510 -> 512, past orientation checked")


def check_joint_block():
    """Do not optimize the coordinates of one geometric edge independently."""
    # The two endpoint rows [1,1] kill the same line.
    assert 2 - rank([{0: 1, 1: 1}] * 2) == 1
    assert max(len(S) - 2 * bool(S) for S in subsets(range(2))) == 0
    # Four traversals in the linearization of t times the 2-by-2 all-ones
    # matrix. The rows are y_ij - x_j, z_ij - t*y_ij, and z_i0 + z_i1.
    # Work on either character of C_2. Each incidence has its own image
    # in the cost. Both images must come from exactly the same edge space.
    dangling = [{j: -1, j + 2: -1} for j in range(2)]
    dangling.extend({4 + k: 1, 8 + k // 2: 1} for k in range(4))
    assert rank(dangling) == 6

    def score(basis):
        left = [{i: c for i, c in y.items()} for y in basis]
        right = [{4 + i: -c for i, c in y.items()} for y in basis]
        return 6 + rank(basis) - rank(dangling + left + right)

    split = [score([{k: 1} for k in S]) for S in subsets(range(4))]
    joint = score([{0: 1, 1: -1, 2: 1, 3: -1}])
    assert (max(split), joint) == (0, 1)
    # The linearized matrix at any nonzero scalar t has rank 8+1.
    for t in (-2, -1, 1, 2):
        edge = [{k: 1, 4 + k: -t} for k in range(4)]
        assert rank(dangling + edge) == 9
    print(
        "joint block nullity",
        joint,
        "split maximum",
        max(split),
        "over",
        len(split),
        "choices",
    )


def check_distinct_bases():
    """The obstruction to finite images uses powers of the same element."""
    # Replacing x^3 by y^3 with independent y allows y=t=1 in S_4.
    one = (0, 1, 2, 3)
    x = (1, 0, 3, 2)
    a = (2, 3, 0, 1)
    s = (0, 3, 2, 1)

    def mul(g, h):
        return tuple(g[i] for i in h)

    assert mul(x, x) == mul(a, a) == mul(s, s) == one
    assert a != one and mul(a, x) == mul(x, a) == mul(mul(s, x), s)
    print("independent bases admit surviving torsion in the permutation control")


def main():
    check_interval()
    check_past()
    check_heisenberg()
    check_nonsplit()
    check_affine()
    check_forest()
    check_cut()
    check_joint_block()
    check_rounding()
    check_flags()
    check_torsion()
    check_distinct_bases()
    print("PASS")


if __name__ == "__main__":
    main()
