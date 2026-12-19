# Checks for Sections 5, 6, 11 of the fields paper, for J = W''(W')^3.
# Model of Gamma_N = W_N/J: an element w is encoded by (endpoint, chain), where the
# endpoint is the image of w in Z_2^N and the chain is the 1-chain mod 3 of the path
# of w in the quotient graph W'\T of the Bass-Serre tree T. Two words are equal in
# Gamma_N iff they have the same endpoint and the same chain (H_1 of a graph = cycles).
import itertools
from collections import Counter
from math import factorial

def letter(state, i, N):
    eps, ch = state
    ch = list(ch)
    g = eps
    e1 = g * N + i                  # edge [g, i]
    g2 = g ^ (1 << i)
    e2 = g2 * N + i                 # edge [g + e_i, i], traversed backwards
    ch[e1] = (ch[e1] + 1) % 3
    ch[e2] = (ch[e2] - 1) % 3
    return (g2, tuple(ch))

def word(w, N):
    s = (0, tuple([0] * (N * (1 << N))))
    for i in w:
        s = letter(s, i, N)
    return s

def group(N):
    start = word([], N)
    seen = {start}; todo = [start]
    while todo:
        s = todo.pop()
        for i in range(N):
            t = letter(s, i, N)
            if t not in seen:
                seen.add(t); todo.append(t)
    return seen

# Worked example after Theorem 5.1: J = 1, N = k = 2.
# The grades are reduced words, with adjacent equal letters cancelling.
def reduced_grade(indices):
    result = []
    for i in indices:
        if result and result[-1] == i:
            result.pop()
        else:
            result.append(i)
    return tuple(result)

basis = [(1, 1), (2, 2), (1, 2), (2, 1)]
def swap(indices):
    return tuple(3-i for i in indices)

# One free entry per simultaneous S_2 orbit of equal-grade pairs.
entries = {}
matrix = []
for i in basis:
    row = []
    for j in basis:
        if reduced_grade(i) != reduced_grade(j):
            row.append("0")
        else:
            orbit = min((i, j), (swap(i), swap(j)))
            row.append(entries.setdefault(orbit, chr(97+len(entries))))
    matrix.append("".join(row))
assert matrix == ["ab00", "ba00", "00c0", "000c"]
print("Theorem 5.1, rows of the intertwiner:", matrix)

# 1. order of Gamma_N, expected 2^N * 3^((N-2) 2^(N-1) + 1)
for N in [2, 3]:
    G = group(N)
    r = (N - 2) * 2 ** (N - 1) + 1
    assert len(G) == 2 ** N * 3 ** r
    print("N=%d |Gamma_N|=%d expected %d" % (N, len(G), 2 ** N * 3 ** r))

# 2. Proposition 6.3: strings ijikjiki at N=3, grades and stabilizers
N = 3
strings = [(i, j, i, k, j, i, k, i) for (i, j, k) in itertools.permutations(range(N))]
grades = {}
for s in strings:
    grades.setdefault(word(s, N), []).append(s)
print("Prop 6.3: %d strings fall into %d grades of sizes %s" %
      (len(strings), len(grades), [len(v) for v in grades.values()]))
assert sorted(map(len, grades.values())) == [3, 3]
for g, v in grades.items():
    stab = [p for p in itertools.permutations(range(N))
            if all(word([p[x] for x in s], N) == g for s in v)]
    assert len(stab) == 3
    print("  stabilizer of grade:", stab, "order", len(stab))

# 3. Lemma 6.1 / Theorem 6.2: grade stabilizer = Aut(X) for all oriented graphs on 4 vertices
N = 4
pairs = [(a, b) for a in range(N) for b in range(a + 1, N)]
bad = 0; count = 0
for choice in itertools.product([0, 1, 2], repeat=len(pairs)):
    X = set()
    for (a, b), c in zip(pairs, choice):
        if c == 1: X.add((a, b))
        if c == 2: X.add((b, a))
    verts = {x for e in X for x in e}
    if len(verts) < N: continue
    count += 1
    s = [x for (a, b) in sorted(X) for x in (a, b, a, b)]
    g = word(s, N)
    stab = {p for p in itertools.permutations(range(N)) if word([p[x] for x in s], N) == g}
    aut = {p for p in itertools.permutations(range(N)) if {(p[a], p[b]) for (a, b) in X} == X}
    if stab != aut: bad += 1
print("Lemma 6.1 on %d oriented graphs on 4 vertices: %d mismatches" % (count, bad))

assert count == 636 and not bad

# 4. Proposition 11.2. Count walks without constructing dense matrices.
# The coefficient at the identity equals the normalized regular trace.
N = 3
one = word([], N)

def returns(letters, limit):
    paths = {one: 1}
    values = [1]
    for k in range(limit):
        counts = Counter()
        for g, mult in paths.items():
            for j in letters:
                counts[letter(g, j, N)] += mult
        paths = counts
        values.append(paths[one])
    return values

def orbit_count(k):
    one = word([], N); orbs = set()
    for s in itertools.product(range(N), repeat=k):
        if word(s, N) == one:
            # canonical form of the S_N orbit = kernel pattern
            seen = {}; key = tuple(seen.setdefault(x, len(seen)) for x in s)
            orbs.add(key)
    return len(orbs)

walks = [returns([i for i in range(N) if p[i] == i], 8)
         for p in itertools.permutations(range(N))]
for k, expected in enumerate([1, 0, 1, 0, 3, 0, 15, 0, 91]):
    total = sum(values[k] for values in walks)
    # For positive k the identity contributes the full walk. Each
    # transposition contributes one return at even k and none at odd k.
    if k > 0:
        assert total == walks[0][k] + 3 * (k % 2 == 0)
    count = orbit_count(k)
    assert total == factorial(N) * count and count == expected
    print("k=%d  walk average: %d   orbit count: %d" %
          (k, total // factorial(N), count))

# The exact spectral computation is in spectrum.py.

# 5. Theorem 6.6. Classify the C3 stabilizers and count paths to them.
def relabel(g, perm):
    endpoint, chain = g
    def vertex(v):
        return sum(1 << perm[j] for j in range(3) if v & (1 << j))
    result = [0] * 24
    for v in range(8):
        for i in range(3):
            result[vertex(v)*3+perm[i]] = chain[v*3+i]
    return vertex(endpoint), tuple(result)

exceptional = [g for g in group(3) if relabel(g, (1, 2, 0)) == g
               and relabel(g, (1, 0, 2)) != g]
assert len(exceptional) == 6 and all(g[0] == 0 for g in exceptional)
paths = Counter({word([], 3): 1})
for k in range(19):
    sizes = [paths[g] for g in exceptional if paths[g]]
    assert all(n % 3 == 0 for n in sizes)
    assert len(sizes) == (0 if k % 2 or k < 8 else 2 if k < 12 else 6)
    if k == 8:
        assert sizes == [3, 3]
    counts = Counter()
    for g, mult in paths.items():
        for i in range(3):
            counts[letter(g, i, 3)] += mult
    paths = counts
print("Cyclic stabilizers: 6 grades, first nonsplit factor at k=8, counts checked to k=18")

