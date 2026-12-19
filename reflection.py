# Theorem 10.3: dimensions of the simple comodules of H_N^{s+}, from the fusion rules
# r_x r_y = sum_{x=vz, y=z*w} (r_{vw} + r_{v.w}), with z* the inverse word and v.w the
# fusion of the last letter of v with the first of w; d(a) = N - [a=0].
import itertools
from fractions import Fraction
from math import factorial
from functools import lru_cache

def dims(N, s, L):
    d = {(): 1}
    for a in range(s): d[(a,)] = N - (1 if a == 0 else 0)
    for n in range(2, L + 1):
        for x in itertools.product(range(s), repeat=n):
            y, b = x[:-1], x[-1]
            # r_y r_b = r_{yb} + r_{y'(b'+b)} + [b'+b=0] r_{y'}, with y = y'b'
            yp, bp = y[:-1], y[-1]
            # dimension of r_y r_b computed two ways gives d(yb)
            d[x] = d[y] * d[(b,)] - d[yp + ((bp + b) % s,)] - (d[yp] if (bp + b) % s == 0 else 0)
    return d

for N in [4, 5]:
    for s in [2, 3, 4, 5]:
        d = dims(N, s, 5)
        small = sorted({k for k, v in d.items() if v == N})
        pred = all(d[x] == (N - 1 - (x[-1] == 0)) * d[x[:-1]] - ((x[-2] == 0) * d[x[:-2]] if len(x) > 1 else 0)
                   for x in d if len(x) >= 2)
        mn = min(v for k, v in d.items() if len(k) == 2)
        incr = all(d[x] > d[x[:-1]] for x in d if len(x) >= 2)
        print("N=%d s=%d: dimension N only at %s; recursion of the paper: %s; min at length 2: %d (N^2-3N+1=%d); increasing: %s"
              % (N, s, small, pred, mn, N * N - 3 * N + 1, incr))
        assert pred and incr and mn == N * N - 3 * N + 1
        assert small == [(i,) for i in range(1, s)]

# Proposition 10.2. The degree-two fixed tensors for S_N and S_N^+
# coincide (both partitions are noncrossing). Use the classical average.
# The nonsplit star takes x = u_11 - u_22 to -x.
for N in range(3, 9):
    total = sum((int(p[0] == 0) - int(p[1] == 1)) ** 2
                for p in itertools.permutations(range(N)))
    h = -Fraction(total, factorial(N))
    assert h == -Fraction(2, N) + Fraction(2, N * (N-1)) < 0
    print("N=%d Haar value h(x*x) = %s" % (N, h))
