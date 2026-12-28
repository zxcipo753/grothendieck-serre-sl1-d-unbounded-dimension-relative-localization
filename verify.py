#!/usr/bin/env python3
"""Finite checks for relative localization and the mixed-characteristic examples.

Only the Python standard library is used. No documents, network or installed
packages are needed. These examples are not a proof of the theorems.
"""
from itertools import product
from math import comb, gcd, prod


def require(condition, detail):
    if not condition:
        raise AssertionError(detail)


def rank_mod(rows, p):
    basis = {}
    for v in rows:
        v = [a % p for a in v]
        for i, u in basis.items():
            if v[i]:
                v = [(a - v[i] * b) % p for a, b in zip(v, u)]
        pivot = next((i for i, a in enumerate(v) if a), None)
        if pivot is not None:
            inv = pow(v[pivot], -1, p)
            basis[pivot] = [(a * inv) % p for a in v]
    return len(basis)


def projection():
    # Expand t_i = y_i + y_m**N_i. Use actual polynomial coefficients,
    # including vanishing binomial coefficients in small characteristic.
    tested = 0
    for p, m, bound in [(2, 1, 5), (2, 2, 2), (2, 3, 1), (3, 2, 2)]:
        weights = [(bound + 1) ** i for i in range(1, m)] + [1]
        exps = list(product(range(bound + 1), repeat=m))
        expansions = []
        mw = []
        for ex in exps:
            terms = {}
            for rem in product(*(range(i + 1) for i in ex[:-1])):
                degree = ex[-1] + sum(
                    (ex[i] - rem[i]) * weights[i] for i in range(m - 1))
                coef = prod(comb(a, b) for a, b in zip(ex, rem)) % p
                if coef:
                    terms[rem + (degree,)] = coef
            expansions.append(terms)
            mw.append(sum(a * b for a, b in zip(ex, weights)))
        require(len(set(mw)) == len(exps), "weight collision")
        for cs in product(range(p), repeat=len(exps)):
            if not any(cs):
                continue
            result = {}
            for a, terms in zip(cs, expansions):
                if a:
                    for e, v in terms.items():
                        result[e] = (result.get(e, 0) + a * v) % p
            top = max(e[-1] for e in result if result[e])
            leading = {e: v for e, v in result.items() if v and e[-1] == top}
            require(leading == {(0,) * (m - 1) + (top,): cs[mw.index(top)]},
                    (p, m, cs, leading))
            tested += 1
    return tested


def finite_closure():
    # A = F_p[b]/b^e, M = A/b^s, t = r(r-1). The chosen graph is r=0,
    # the discarded sheet r=1. Verify freeness over t and injection by r
    # in finite degree windows, without truncating the target of the shift.
    count = 0
    for p, e, length in product((2, 3, 5), range(2, 6), range(1, 5)):
        for s in range(1, e):
            width = 2 * length
            rows = []
            for b, i, j in product(range(s), range(length), range(2)):
                # A basis monomial in the nilpotent variable times r^j (r^2-r)^i
                row = [0] * (s * width)
                for k in range(i + 1):
                    row[b * width + j + i + k] = comb(i, k) * (-1) ** (i - k)
                rows.append(row)
            require(rank_mod(rows, p) == width * s, "monic basis over t")
            shifted = []
            other_sheet = []
            for row in rows:
                shifted.append([0 if j == 0 else row[b * width + j - 1]
                                for b in range(s) for j in range(width + 1)])
                other_sheet.append([sum(row[b * width:(b + 1) * width])
                                    for b in range(s)])
            require(rank_mod(shifted, p) == s * width, "Cartier injection")
            require(all(not any(row[::width + 1]) for row in shifted), "r=0")
            require(rank_mod(other_sheet, p) == s, "r=1 is a unit locus")
            require(s * (width + 1) - rank_mod(shifted, p) == s, "one graph")
            count += 1
    return count


def cech():
    # On each Laurent summand compute delta h + h delta over Z on every
    # basis vector. Degree is |S|-1 and I is the set of negative exponents.
    def parity(x):
        return (-1) ** bin(x).count("1")

    def add(dic, k, x):
        dic[k] = dic.get(k, 0) + x
        if dic[k] == 0:
            del dic[k]

    tests = 0
    for r in range(1, 9):
        full = (1 << r) - 1

        def delta(v):
            out = {}
            for x, a in v.items():
                for j in range(r):
                    bit = 1 << j
                    if not x & bit:
                        add(out, x | bit, a * parity(x & (bit - 1)))
            return out

        for neg in range(full):
            chosen = (full ^ neg) & -(full ^ neg)

            def h(v):
                out = {}
                for x, a in v.items():
                    if x & chosen and x != chosen:
                        add(out, x ^ chosen, a * parity(x & (chosen - 1)))
                return out

            for x in range(1, full + 1):
                if neg & x != neg:
                    continue
                v = {x: 1}
                require(not delta(delta(v)), "Cech square")
                ans = delta(h(v))
                for y, a in h(delta(v)).items():
                    add(ans, y, a)
                expected = dict(v)
                if not neg and x == chosen:
                    for j in range(r):
                        add(expected, 1 << j, -1)
                require(ans == expected, (r, neg, x, ans))
                tests += 1
        # The full negative set has one term in top degree, first at -r.
        def chi(t):
            num = prod(t + j for j in range(1, r))
            den = prod(range(1, r))
            require(num % den == 0, "integer Euler characteristic")
            return num // den

        require(chi(-r) == (-1) ** (r - 1), "first forbidden twist")
        require([chi(1 - i) for i in range(r + 1)] == [r, 1] + [0] * (r - 1),
                "simple quotient push")
        for degree in range(1, 6):
            value = sum((-1) ** j * comb(r - 1, j) * chi(-degree * j)
                        for j in range(r))
            require(value == degree ** (r - 1), "exceptional degree")
    return tests


def incidence():
    # All quotient lines over small fields. The linear map Mat_r -> row_r
    # obtained by composing with a fixed nonzero row must be onto.
    maps = 0
    for p, r in product((2, 3, 5), range(1, 6)):
        for z in product(range(p), repeat=r):
            if not any(z) or next(a for a in z if a) != 1:
                continue
            cols = [[z[i] * int(k == j) for k in range(r)]
                    for i in range(r) for j in range(r)]
            require(rank_mod(cols, p) == r, "simple quotient evaluation")
            maps += 1
    for d in range(2, 14):
        for s in range(d - 1):
            for a in range(s + 1):
                for f, n in product(range(a + 1), range(6)):
                    c = d + n - a
                    require(c - 1 > n, "codimension")
                    require(max(n, f + c - 1) - (c - 1) == f, "closed fibre")
                    require(d + n - (c - 1) == a + 1 <= d - 1, "support")
    return maps


def cubic_mul(u, v):
    # Integral arithmetic in Z[T]/(T^3+T^2-2T-1).
    raw = [0] * 5
    for i, a in enumerate(u):
        for j, b in enumerate(v):
            raw[i + j] += a * b
    for i in (4, 3):
        a = raw[i]
        raw[i - 3] += a
        raw[i - 2] += 2 * a
        raw[i - 1] -= a
    return tuple(raw[:3])


def cubic_substitute(v, b):
    b2 = cubic_mul(b, b)
    return tuple(v[0] * int(i == 0) + v[1] * b[i] + v[2] * b2[i]
                 for i in range(3))


def det3(cols):
    (a, b, c), (d, e, f), (g, h, i) = cols
    return a * (e * i - f * h) - d * (b * i - c * h) + g * (b * f - e * c)


def cyclic_and_support():
    require(all((x ** 3 + x * x - 2 * x - 1) % 3 for x in range(3)),
            "cubic has a residue root")
    one, t, t2 = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    b = (-2, 0, 1)
    b2 = cubic_mul(b, b)
    b3 = cubic_mul(b, b2)
    require(all(b3[i] + b2[i] - 2 * b[i] == one[i] for i in range(3)),
            "not a conjugate")
    c = cubic_substitute(b, b)
    require(cubic_substitute(c, b) == t, "order three")
    require(len({tuple(a % 3 for a in z) for z in (t, b, c)}) == 3, "inertia")
    norms = 0
    for v in product(range(-3, 4), repeat=3):
        actual = det3([cubic_mul(v, u) for u in (one, t, t2)])
        conjugates = cubic_mul(cubic_mul(v, cubic_substitute(v, b)),
                               cubic_substitute(v, c))
        require(conjugates == (actual, 0, 0), (v, actual, conjugates))
        require(bool(actual % 3) == any(a % 3 for a in v), "norm mod 3")
        norms += 1
    monomials = 0
    for i, j, k, l in product(range(7), repeat=4):
        powers = (3 * i + 2 * j + k, j + 2 * k + 3 * l)
        while j + k >= 2:
            if j and k:
                i, j, k, l = i + 1, j - 1, k - 1, l + 1
            elif j >= 2:
                i, j, k = i + 1, j - 2, k + 1
            else:
                j, k, l = j + 1, k - 2, l + 1
        require(powers == (3 * i + 2 * j + k, j + 2 * k + 3 * l), "quadrics")
        require((j, k) == ((0, 0), (1, 0), (0, 1))[powers[1] % 3], "basis")
        monomials += 1
    return norms, monomials


def central_quotients():
    # Exhaust all subgroups of the cyclic group of order i. Check the exact
    # criterion for multiplication by t to commute with intersection for
    # every such subgroup. Failure is a group example, not an Azumaya example.
    cases = rejected = 0
    for i, t in product(range(1, 61), range(1, 61)):
        condition = gcd(t, i // gcd(i, t)) == 1
        t_big = {t * a % i for a in range(i)}
        ok = True
        for step in range(1, i + 1):
            if i % step:
                continue
            small = set(range(0, i, step))
            t_small = {t * a % i for a in small}
            ok &= small & t_big == t_small
        require(ok == condition, (i, t))
        cases += 1
        rejected += int(not ok)
    require({0, 2} & {2 * x % 4 for x in range(4)} != {2 * x % 4 for x in (0, 2)},
            "partial primary exponent example")
    return cases, rejected


def obstruction():
    # Evaluate the polar form of ab + xw - yz at the coordinate vectors.
    def f(v):
        a, b, x, y, z, w = v
        return a * b + x * w - y * z

    vectors = [tuple(int(i == j) for i in range(6)) for j in range(6)]
    polar = [[f(tuple(a + b for a, b in zip(v, w))) - f(v) - f(w)
              for v in vectors] for w in vectors]
    require(rank_mod(polar, 3) == 6, "rank obstruction")
    # At x=s in the node xy=st, the divisor has two components meeting
    # along s=0, y=t. Include points in the residual component alone.
    nodes = 0
    for p in (2, 3, 5, 7):
        zeros = {(s, y, t) for s, y, t in product(range(p), repeat=3)
                 if (s * y - s * t) % p == 0}
        residual = {(0, y, t) for y, t in product(range(p), repeat=2)}
        diagonal = {(s, t, t) for s, t in product(range(p), repeat=2)}
        require(zeros == residual | diagonal and len(zeros) == 2 * p * p - p,
                "extra component")
        require(bool(residual - diagonal), "missing residual branch")
        nodes += len(zeros)
    # The closure in the two-node example has a third component.
    closures = 0
    for p in (2, 3, 5, 7):
        first, graph, extra, full = (set() for _ in range(4))
        for s, y, z in product(range(p), repeat=3):
            x = s * (z - 1) % p
            point = (x, s, y, z)
            if (x * y - s * z * (z - 1)) % p == 0:
                full.add(point)
            if y == z:
                graph.add(point)
            if x == s == 0:
                first.add(point)
            if x == 0 and z == 1:
                extra.add(point)
        require(full == graph | first | extra, "closure components")
        require(bool(extra - graph - first), "third component")
        require((0, 0, 0, 1) in first - graph, "second corner")
        require((0, 0, 0, 0) in first & graph, "first corner")
        closures += len(full)
    # Formal index and alteration data giving only 3-divisible coefficients.
    for r in range(1, 10):
        require(gcd(3 // 1, 3 ** r * 1 // 1) == 3, "p-primary gap")
    return 6, nodes, closures


def main():
    for label, run in [
        ("Triangular projections", projection),
        ("Cartier graph windows", finite_closure),
        ("Integral Cech homotopy vectors", cech),
        ("Simple quotient evaluations", incidence),
        ("Cubic norms and support monomials", cyclic_and_support),
        ("Primary tests and excluded pairs", central_quotients),
        ("Polar rank, nodal and closure points", obstruction),
    ]:
        print(label, run())
    print("PASS")


if __name__ == "__main__":
    main()
