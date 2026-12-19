"""Exact character support in rank 3 for the finite family in Section 6.

Python 3 standard library only.  The 3-cube is bipartite, with the two
parts indexed in antipodal order.  Fix the seven edges of a spanning
tree at weight one.  The remaining five phases run over all characters
of the mod-3 homology group.  For each resulting 4 by 4 block B compute
det(y I - B B*) by Cauchy-Binet in the Eisenstein integers.
"""
from collections import Counter
from itertools import combinations, permutations, product
from math import gcd


vertices = range(4)
edges = {(i, j) for i in vertices for j in vertices if i != j}
tree = {(0, 1), (0, 2), (0, 3), (1, 0), (2, 0), (3, 0), (1, 2)}
chords = sorted(edges - tree)


def minors(k):
    """Terms of all order-k minors, omitting products with a zero entry."""
    for rows in combinations(vertices, k):
        for cols in combinations(vertices, k):
            terms = []
            for order in permutations(cols):
                path = tuple(zip(rows, order))
                if all(edge in edges for edge in path):
                    inversions = sum(a > b for a, b in combinations(order, 2))
                    terms.append((path, (-1) ** inversions))
            yield terms


terms_by_size = [list(minors(k)) for k in range(5)]


def squared_norm(phases, terms):
    """An Eisenstein integer a + b*w + c*w^2 has this squared modulus."""
    coeff = [0, 0, 0]
    for path, sign in terms:
        exponent = sum(phases[edge] for edge in path) % 3
        coeff[exponent] += sign
    a, b, c = coeff
    return a*a + b*b + c*c - a*b - b*c - c*a


def charpoly(values):
    phases = dict.fromkeys(tree, 0)
    phases.update(zip(chords, values))
    return tuple((-1)**k * sum(squared_norm(phases, terms) for terms in minors_k)
                 for k, minors_k in enumerate(terms_by_size))


# Polynomials below use integer coefficients in descending order.
def multiply(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return out


def evaluate(p, y):
    out = 0
    for a in p:
        out = out*y + a
    return out


def degree_gcd(p, q):
    """Euclid over the rationals using primitive integer remainders."""
    while q:
        while len(p) >= len(q):
            tail = q + [0]*(len(p)-len(q))
            p = [q[0]*a - p[0]*b for a, b in zip(p, tail)]
            while p and not p[0]:
                p.pop(0)
            if p:
                content = 0
                for a in p:
                    content = gcd(content, a)
                p = [a//content for a in p]
        p, q = q, p
    return len(p)-1


def main():
    counts = Counter(charpoly(v) for v in product(range(3), repeat=len(chords)))
    assert len(counts) == 14 and sum(counts.values()) == 243
    # The Hermitian example in Proposition 11.3 gives
    # (x+1)(x^3-x^2-5x+3). Pair the roots with their negatives.
    f = multiply([1, 1], [1, -1, -5, 3])
    paired = multiply(f, [a * (-1)**i for i, a in enumerate(f)])
    assert not any(paired[1::2])
    assert charpoly((0, 0, 1, 0, 2)) == tuple(paired[::2])
    print("det(yI-BB*) = y^4 - 12y^3 + a y^2 - b y + c")
    print(" a  b  c  count")
    result = [1]
    for p in sorted(counts):
        assert p[:2] == (1, -12)
        print("%2d %2d %2d  %3d" % (p[2], -p[3], p[4], counts[p]))
        result = multiply(result, p)
    degree = len(result)-1
    derivative = [(degree-i)*a for i, a in enumerate(result[:-1])]
    distinct = degree - degree_gcd(result, derivative)
    assert distinct == 32
    # Positive semidefiniteness makes each nonzero root correspond to
    # two distinct eigenvalues. The other permutations add only 0,+1,-1.
    assert all(evaluate(result, y) == 0 for y in (0, 1, 3, 7, 9))
    print("Distinct squared eigenvalues:", distinct)
    print("Distinct atoms:", 2*distinct-1)
    for y, expected in ((3, 42), (7, 22)):
        count = 0
        for p, mult in counts.items():
            if evaluate(p, y) == 0:
                assert evaluate([(4-i)*a for i, a in enumerate(p[:-1])], y) != 0
                count += mult
        assert count == expected
        print("Multiplicity of each of +/-sqrt(%d) in the full walk: %d" % (y, count))


if __name__ == "__main__":
    main()
