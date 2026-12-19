"""Small arithmetic checks for the spectral field degree in rank 3.

No external dependencies. Coefficients in descending order.
"""
from math import isqrt, prod


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def value(f, x):
    y = 0
    for a in f:
        y = y*x + a
    return y


def symbol(x, p):
    s = pow(x, (p-1)//2, p)
    return -1 if s == p-1 else s


def mul(f, g):
    ans = [0]*(len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            ans[i+j] += a*b
    return ans


def remainder(f, g, p):
    x = f.copy()
    for i in range(len(f)-len(g)+1):
        a = x[i]
        for j, b in enumerate(g):
            x[i+j] = (x[i+j] - a*b) % p
    return x[-(len(g)-1):]


def det(rows):
    if not rows:
        return 1
    return sum((-1)**i * a * det([r[:i]+r[i+1:] for r in rows[1:]])
               for i, a in enumerate(rows[0]) if a)


def discr(f):
    n = len(f)-1
    d = [(n-i)*a for i, a in enumerate(f[:-1])]
    rows = [[0]*i+f+[0]*(n-2-i) for i in range(n-1)]
    rows += [[0]*i+d+[0]*(n-1-i) for i in range(n)]
    return (-1)**(n*(n-1)//2) * det(rows)


def spectral_factors(f, g, h):
    """Recover the entire support from the displayed factors of Prop. 12.7."""
    from itertools import product
    from spectrum import charpoly

    def square_variable(poly):
        return [v for a in poly for v in (a, 0)][:-1]

    def reflect(poly):
        return [a * (-1)**i for i, a in enumerate(poly)]

    def divide(poly, factor):
        # The polynomials are monic. Return None if the remainder is nonzero.
        work = list(poly)
        out = []
        for i in range(len(poly)-len(factor)+1):
            v = work[i]
            out.append(v)
            for j, a in enumerate(factor):
                work[i+j] -= v*a
        return None if any(work) else out

    q = [1, -2, -4, 5, 3]
    factors = {(1, -a) for a in range(-3, 4)}
    for poly in (square_variable(f), square_variable(g), h, [1, 0, -3],
                 [1, 0, -7], [1, -2, -2], [1, -1, -3], [1, 0, -8, 0, 1],
                 [1, 0, -5, 0, 1], [1, 0, -7, 0, 3], [1, 0, -8, 0, 13], q):
        factors.update((tuple(poly), tuple(reflect(poly))))
    seen = set()
    for quartic in {charpoly(v) for v in product(range(3), repeat=5)}:
        poly = square_variable(quartic)
        for factor in sorted(factors):
            while len(poly) >= len(factor):
                quotient = divide(poly, factor)
                if quotient is None:
                    break
                seen.add(factor)
                poly = quotient
        assert poly == [1]
    assert seen == factors and sum(len(r)-1 for r in seen) == 63
    # Degree <= 4, so agreement at five integers proves the substitution.
    assert all(16*value(q, n) == value([1, 0, -22, 0, 69], 2*n-1)
               for n in range(5))
    print("All 14 quartics at y=x^2 factor as stated, total distinct degree 63.")



def main():
    f = [1, -12, 42, -43, 3]
    g = [1, -8, 13, -3]
    c = [1, -1, -5, 3]
    spectral_factors(f, g, c)
    # Group orders from factorizations at 2 and 5 and discriminants.
    assert all(value(h, i) % p for h, p in ((f, 2), (g, 2), (c, 5))
               for i in range(p))
    assert any(remainder(f, [1, 1, 1], 2))
    t = [1, 0, 2, 1]
    assert all(value(t, i) % 5 for i in range(5))
    assert all((a-b) % 5 == 0 for a,b in zip(f, mul([1,-2], t)))
    assert [discr(h) for h in (f, g, c)] == [3**5*4903, 3*419, 4*3*47]
    base = (2, 3, 5, 7, 13, 23, 37)
    assert all(prime(q) for q in base+(4903, 419, 47))
    # Small primes completely split in the individual splitting fields.
    for h, p in ((f, 41), (g, 13)):
        roots = [r for r in range(p) if value(h, r) % p == 0]
        signs = [symbol(r, p) for r in roots]
        assert len(roots) == len(h)-1 and set(signs) == {-1, 1}
        print("Prime", p, "roots", roots, "signs", signs)
    print("Degree from the factors proved in the text:",
          prod((2**7, 24, 6, 6, 2**8)))


if __name__ == "__main__":
    main()
