# Brute force check of Lemma 3.1 and Theorem 3.2 (continuous series).
# A row is a list of (sign, block); membership follows the rules O, U, T of the
# continuous list: blocks of size <= 2, pairs at equal height mod m, sign rule,
# crossing pairs with height difference in X (a predicate), singletons if allowed.
import itertools, random

def heights(signs):
    h, out = 0, []
    for e in signs:
        if e > 0: out.append(h); h += 1
        else: h -= 1; out.append(h)
    return out

def member(signs, blocks, cat):
    rule, m, X, sing = cat
    hs = heights(signs)
    if sum(signs) != 0: return False
    pos = {}
    for q, b in enumerate(blocks): pos.setdefault(b, []).append(q)
    pairs = []
    for b, P in pos.items():
        if len(P) > 2: return False
        if len(P) == 1:
            if not sing: return False
            continue
        x, y = P
        if (hs[x] - hs[y]) % m if m else hs[x] != hs[y]: return False
        ex, ey = signs[x], signs[y]
        if rule == 'U' and ex == ey: return False
        if rule == 'T':
            jx, jy = (hs[x] // m), (hs[y] // m)
            if ex * (-1) ** (jx % 2) == ey * (-1) ** (jy % 2): return False
        pairs.append((x, y))
    for (a, b), (c, d) in itertools.combinations(pairs, 2):
        if (a < c < b < d) or (c < a < d < b):
            if not X(hs[a] - hs[c]): return False
    return True

# Section 3, the row ++-- at m = 1, with all crossings allowed.
example = (1, 1, -1, -1)
assert heights(example) == [0, 1, 1, 0]
for rule in ('U', 'T'):
    category = (rule, 1, lambda d: True, False)
    assert member(example, (1, 2, 1, 2), category) == (rule == 'U')
    assert member(example, (1, 2, 2, 1), category)

def double(w, pat, marked, sigma):
    # row on w* w: positions 0..r-1 mirror (reversed, signs flipped), r..2r-1 the w part
    r = len(w)
    signs = [-w[r - 1 - q] for q in range(r)] + list(w)
    blocks = [None] * (2 * r)
    for q in range(r):
        blocks[r + q] = ('o', pat[q]) if q not in marked else ('t', q)
        blocks[r - 1 - q] = ('i', pat[q]) if q not in marked else None
    for q in marked:
        blocks[r - 1 - sigma[q]] = ('t', q)
    return signs, blocks

def random_cat():
    rule = random.choice('OUT')
    m = random.choice([0, 1, 2, 3]) if rule != 'T' else random.choice([1, 2, 3])
    sing = random.random() < 0.5
    if m == 0:
        A = set(random.sample(range(1, 6), random.randint(0, 3)))
        X = lambda d, A=A: abs(d) not in A  # crossings allowed outside A
    else:
        S = {r for r in range(m) if random.random() < 0.5}
        S |= {(-r) % m for r in S}
        X = lambda d, S=S, m=m: d % m in S
    return (rule, m, X, sing)

def records_group(labels, forb):
    # Theorem 3.2: product of symmetric groups on record classes
    n = len(labels); rec = []
    for q in range(n):
        key = [labels[q]]
        for l2 in sorted(set(labels), key=str):
            if forb(labels[q], l2):
                key.append((l2, sum(1 for x in range(q) if labels[x] == l2)))
        rec.append(tuple(map(str, key)))
    return rec

random.seed(1)
tested = 0; bad = 0
while tested < 3000:
    cat = random_cat(); rule, m, X, sing = cat
    r = random.randint(2, 7)
    w = [random.choice([1, -1]) for _ in range(r)]
    # random pattern: pairs, singletons and marked legs on the w side
    q = list(range(r)); random.shuffle(q)
    pat = [None] * r; marked = []; b = 0
    while q:
        x = q.pop()
        c = random.random()
        if c < 0.4 and q:
            y = q.pop(); pat[x] = pat[y] = b; b += 1
        elif c < 0.6 and sing:
            pat[x] = b; b += 1
        else:
            marked.append(x)
    marked.sort()
    ident = {x: x for x in marked}
    s, bl = double(w, pat, marked, ident)
    if not member(s, bl, cat): continue
    tested += 1
    L = set()
    for perm in itertools.permutations(marked):
        sig = dict(zip(marked, perm))
        s2, bl2 = double(w, pat, marked, sig)
        if member(s2, bl2, cat): L.add(perm)
    hs = heights(s)[r:]
    def label(x):
        v = hs[x] % m if m else hs[x]
        if rule == 'U': return (v, w[x])
        if rule == 'T': return (v, w[x] * (1 if (hs[x] // m) % 2 == 0 else -1))
        return (v,)
    def cross_ok(x, y): return X(hs[x] - hs[y])
    # Lemma 3.1 description
    L31 = set()
    for perm in itertools.permutations(marked):
        sig = dict(zip(marked, perm))
        if any(label(x) != label(sig[x]) for x in marked): continue
        okk = True
        for x, y in itertools.combinations(marked, 2):
            if not cross_ok(x, y) and sig[x] > sig[y]: okk = False
        if okk: L31.add(perm)
    # Theorem 3.2 description: record classes
    labs = [label(x) for x in marked]
    def forb(l1, l2):
        d = l1[0] - l2[0]
        return not X(d)
    rec = records_group(labs, forb)
    L32 = set()
    for perm in itertools.permutations(marked):
        sig = dict(zip(marked, perm))
        if all(rec[marked.index(x)] == rec[marked.index(sig[x])] for x in marked):
            L32.add(perm)
    if not (L == L31 == L32): bad += 1
print("continuous projective partitions tested:", tested, " mismatches:", bad)
assert tested == 3000 and not bad
