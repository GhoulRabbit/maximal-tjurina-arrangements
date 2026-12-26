"""An integer certificate for the complete spectrum in direction (1,3).

Python 3.10 or later. Run without -O. No third-party packages.
With arguments n j, also return an intercept with finite excess j.
The universal check uses finitely many affine inequalities, not a cutoff
on the theorem. All intervals of endpoint coordinates are half-open.
"""
from itertools import combinations
import sys


def offsets(n):
    m, p = divmod(n, 2)
    b = n-m-1
    return list(range(b, -1, -1)) + [-1-p-2*i for i in range(b)]


def direct(n, c):
    # Four times the abscissa multiplied by three, on y=3x+c.
    # One entry per old affine line, so repeated values give the excess.
    xs = [12*i for i in range(n+1)]
    xs.extend(4*(i-c) for i in range(n+1))
    xs.extend(6*(i-c) for i in range(1, 2*(n//2)+1))
    xs.extend(3*(i-c) for i in offsets(n))
    return len(xs)-len(set(xs))


def endpoints(n, c, h):
    # x=t+h/2. The two adjacent entries are the lower and upper endpoints.
    m, p = divmod(n, 2)
    b = n-m-1

    def span(a, z, d):
        return [-((2*c+h*d-2*a)//(2*d)), (2*z-2*c-h*d)//(2*d)+1]

    row = span(1, 2*m, 2) + span(0, b, 4)
    if (c+1+p) % 2 == 0:
        row += span(-2*b+1-p, -1-p, 4)
    if h == 0:
        row += [0, n+1] + span(0, n, 3)
    return row


def affine(r, s, h):
    # Each endpoint at (n,c)=(24*q+r,12*t+s) is A*q+B*t+C.
    x = endpoints(r, s, h)
    y = endpoints(r+24, s, h)
    z = endpoints(r, s+12, h)
    return [(b-a, d-a, a) for a,b,d in zip(x,y,z)]


def value(f, q, t):
    return f[0]*q + f[1]*t + f[2]


def cost(rows, q, t):
    # Sum the lengths between successive endpoints with weight max(m-1,0).
    # Accumulate the coefficient of each endpoint (left weight - right weight).
    out = [0, 0, 0]
    for row in rows:
        height = 0
        for i in sorted(range(len(row)), key=lambda j: value(row[j], q, t)):
            before = height
            height += 1-2*(i % 2)
            assert height >= 0
            weight = max(0, before-1)-max(0, height-1)
            for j in range(3):
                out[j] += weight*row[i][j]
        assert height == 0
    return out


def progressions(r):
    """Return triples (lo,hi,g) with both endpoints affine in q, q >= 4."""
    result = set()
    for s in range(12):
        rows = [affine(r, s, h) for h in (0, 1)]
        cuts = set()
        for row in rows:
            for f, g in combinations(row, 2):
                a,b,c = (x-y for x,y in zip(f,g))
                if b:
                    assert a % b == 0
                    cuts.update([(-a//b, -c//b), (-a//b, -c//b+1)])
                elif a:
                    assert a*(4*a+c) > 0
        cuts = sorted(cuts)
        for (a,b),(d,e) in zip(cuts,cuts[1:]):
            assert a <= d and 4*a+b < 4*d+e
            A,B,C = cost(rows, 4, 4*a+b)
            lo = (A+B*a, C+B*b)
            hi = (A+B*d, C+B*(e-1))
            if B < 0:
                lo,hi = hi,lo
            g = 0 if lo == hi else abs(B)
            assert lo[0] <= hi[0] and 4*lo[0]+lo[1] <= 4*hi[0]+hi[1]
            if g:
                assert 60 % g == 0
                assert all((x-y) % g == 0 for x,y in zip(lo,hi))
            else:
                assert lo == hi
            result.add((lo,hi,g))
    return sorted(result)


def intervals(seq, q0, j0):
    # q=q0+60*u. On the target residue j=j0+60*v, all v from
    # a*u+w to c*u+z are attained (an interval may be empty).
    out = set()
    for (a,b),(c,d),g in seq:
        if (a*q0+b-j0) % (g or 60):
            continue
        w = (a*q0+b-j0+59)//60
        z = (c*q0+d-j0)//60
        if a < c or w <= z:
            out.add((a,w,c,z))
    return sorted(out)


def covers(pieces, top):
    # A pair (h,m) certifies the prefix [0,h*u+m] for every integer u>=0.
    # Extending the list during traversal is intentional.
    reached = [(0, -1)]
    for h,m in reached:
        if h >= 24 and m >= top:
            return True
        for a,w,c,z in pieces:
            if a > h:
                break
            if w <= m+1 and not any(H >= c and M >= z for H,M in reached):
                reached.append((c,z))
    return False


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for n in range(3, 96):
        hits = set()
        for c in range(-6*n, 8*n+1):
            j = direct(n,c)
            hits.add(j)
            rows = [affine(n % 24, c % 12, h) for h in (0,1)]
            q,t = n//24,c//12
            assert value(cost(rows,q,t),q,t) == j
        assert set(range(n+1)) <= hits
    print('direct comparisons and coverage for n = 3,...,95 passed', flush=True)
    count = checks = 0
    for r in range(24):
        seq = progressions(r)
        for q0 in range(4, 64):
            for j0 in range(60):
                top = (24*q0+r-j0)//60
                pieces = intervals(seq, q0, j0)
                assert covers(pieces, top), (r,q0,j0)
                count += len(pieces)
                checks += 1
    print('classes', checks, 'intervals', count, 'all covered for n >= 96')


def witness(n, j):
    if not 3 <= n or not 0 <= j <= n:
        raise ValueError('expected n>=3 and 0<=j<=n')
    # Any positive-excess intercept is the projection of an old intersection.
    # Zero is attained outside their range.
    return next(c for c in range(-6*n, 8*n+1) if direct(n,c) == j)


if __name__ == '__main__':
    if len(sys.argv) == 1:
        verify()
    else:
        n,j = map(int, sys.argv[1:])
        print('n',n,'excess',j,'c',witness(n,j))
