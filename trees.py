# Brute force check of Lemma 4.1 / Proposition 4.2 / Lemma 4.3 for the series D_h.
# Membership in D_h uses the word test of Lemma 4.1: closed walk on the Cayley tree of
# the free product of Z_2's, one unoriented edge per block, and crossing blocks at
# endpoint distance <= h-2. We compute L_p by brute force over the through blocks,
# compare with the tree automorphism description, and check that L_p is a rational group.
import itertools, random, math

INF = 10 ** 6
def mul(x, a):
    return x[:-1] if x and x[-1] == a else x + (a,)
def dist(x, y):
    n = 0
    while n < min(len(x), len(y)) and x[n] == y[n]: n += 1
    return len(x) + len(y) - 2 * n

def walk(row):
    x = (); edges = []
    for a in row:
        y = mul(x, a)
        edges.append(frozenset([x, y])); x = y
    return x, edges

def crossing(row, a, b):
    pa = [i for i, c in enumerate(row) if c == a]
    pb = [i for i, c in enumerate(row) if c == b]
    for i in pa:
        for j in pa:
            if i < j:
                inside = [k for k in pb if i < k < j]
                if inside and len(inside) < len(pb): return True
    return False

def edist(e, f):
    return min(dist(x, y) for x in e for y in f)

def member(row, h):
    end, edges = walk(row)
    if end != (): return False
    E = {}
    for a, e in zip(row, edges):
        if E.setdefault(a, e) != e: return False
    letters = sorted(set(row))
    for a, b in itertools.combinations(letters, 2):
        if crossing(row, a, b) and edist(E[a], E[b]) > h - 2: return False
    return True

def double(P, marked, sigma):
    r = len(P)
    first = [('x', c) for c in P]
    second = []
    for c in reversed(P):
        second.append(('x', sigma[c]) if c in marked else ('y', c))
    return first + second

def rational(G):
    G = list(G); n = len(G[0])
    comp = lambda p, q: tuple(p[q[i]] for i in range(n))
    inv = lambda p: tuple(sorted(range(n), key=lambda i: p[i]))
    def power(p, k):
        r = tuple(range(n))
        for _ in range(k): r = comp(r, p)
        return r
    def order(p):
        k, r = 1, p
        while r != tuple(range(n)): r = comp(r, p); k += 1
        return k
    for g in G:
        cls = {comp(comp(x, g), inv(x)) for x in G}
        o = order(g)
        for k in range(1, o):
            if math.gcd(k, o) == 1 and power(g, k) not in cls: return False
    return True


def random_tree(depth, counter, copy_shape=None):
    # returns list of (letter, subtree); siblings often copy each other's shape
    kids = []
    k = random.randint(0, 3) if depth > 0 else 0
    shape = None
    for _ in range(k):
        if shape is not None and random.random() < 0.6:
            sub = relabel(shape, counter)
        else:
            sub = random_tree(depth - 1, counter)
            shape = sub
        counter[0] += 1
        kids.append((counter[0], sub))
    return kids

def relabel(sub, counter):
    out = []
    for (a, kids) in sub:
        counter[0] += 1
        out.append((counter[0], relabel(kids, counter)))
    return out

def random_walk(kids, budget):
    # random walk down and back from the current vertex, revisiting children at random
    out = []
    order = [c for c in kids for _ in range(random.choice([1, 1, 2]))]
    random.shuffle(order)
    for (a, sub) in order:
        if budget[0] <= 1: break
        budget[0] -= 2
        out += [a] + random_walk(sub, budget) + [a]
    return out

def gen_pattern():
    counter = [0]
    tree = random_tree(random.choice([2, 3]), counter)
    budget = [random.randint(4, 16)]
    P = random_walk(tree, budget)
    # path to v
    node = tree
    while node and random.random() < 0.5:
        a, sub = random.choice(node); P.append(a); node = sub
    return P, tree

random.seed(2)
tested = 0; bad = 0; nonrat = 0; sizes = {}
while tested < 4000:
    P, tree = gen_pattern()
    if not P: continue
    blocks = sorted(set(P))
    if random.random() < 0.5:
        marked = blocks[:]
    else:
        marked = [b for b in blocks if random.random() < 0.7]
    if len(marked) > 8: continue
    h = random.choice([1, 2, 3, 4, 5, INF])
    p = double(P, set(marked), {b: b for b in marked})
    if not member(p, h): continue
    tested += 1
    L = set()
    for perm in itertools.permutations(marked):
        sig = dict(zip(marked, perm))
        if member(double(P, set(marked), sig), h): L.add(perm)
    # tree description
    v, edges = walk([('x', c) for c in P])
    E = {}
    for c, e in zip(P, edges): E.setdefault(c, e)
    deep = {b: max(E[b], key=len) for b in marked}            # deeper endpoint of the edge
    parent = {b: next((c for c in marked if deep[c] == deep[b][:-1]), None) for b in marked}
    first = {b: P.index(b) for b in marked}
    vpath = [b for b in marked if deep[b] == v[:len(deep[b])]]
    A = set()
    for perm in itertools.permutations(marked):
        phi = dict(zip(marked, perm))
        if any(len(deep[b]) != len(deep[phi[b]]) for b in marked): continue
        if any((parent[b] is None) != (parent[phi[b]] is None) or
               (parent[b] is not None and phi[parent[b]] != parent[phi[b]]) for b in marked): continue
        if any(phi[b] != b for b in vpath): continue
        ok = True
        for a, b in itertools.combinations(marked, 2):
            if edist(E[a], E[b]) > h - 2:
                if (first[a] < first[b]) != (first[phi[a]] < first[phi[b]]): ok = False
        if ok: A.add(perm)
    if L != A: bad += 1
    Li = {tuple(marked.index(x) for x in perm) for perm in L}
    if len(L) > 1 and not rational(Li): nonrat += 1
    sizes[len(L)] = sizes.get(len(L), 0) + 1
print("D_h projective partitions tested:", tested, " mismatches with Prop 4.2:", bad,
      " non-rational L_p:", nonrat)
print("distribution of |L_p|:", dict(sorted(sizes.items())))
assert tested == 4000 and not bad and not nonrat
