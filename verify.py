"""Finite checks for the smoothed simplex bounds. Python 3.9+, standard library, no file inputs."""
from fractions import Fraction as F
from itertools import combinations
from math import asinh, comb, cos, e, erfc, exp, isclose, log, pi, sin, sqrt
from random import Random

if not __debug__:
    raise RuntimeError("assertions must be enabled")


def dot(a, b):
    assert len(a) == len(b)
    return sum(x*y for x, y in zip(a, b))


def scale(c, x):
    return tuple(c*y for y in x)


def add(x, y):
    assert len(x) == len(y)
    return tuple(a+b for a, b in zip(x, y))


def mv(A, x):
    return tuple(dot(row, x) for row in A)


def tr(A):
    return tuple(zip(*A))


def pick(A, indices):
    return tuple(A[i] for i in indices)


def solve(A, b):
    d = len(A)
    assert len(b) == d and all(len(row) == d for row in A)
    aug = [[F(x) for x in row]+[F(y)] for row, y in zip(A, b)]
    for j in range(d):
        k = next(k for k in range(j, d) if aug[k][j])
        aug[k], aug[j] = aug[j], aug[k]
        aug[j] = [x/aug[j][j] for x in aug[j]]
        for k in range(d):
            if k != j:
                aug[k] = [x-aug[k][j]*y for x, y in zip(aug[k], aug[j])]
    x = tuple(row[-1] for row in aug)
    assert mv(A, x) == tuple(b)
    return x


def signs(AI):
    # v = +/-e_2, c = e_1. Intersect all multiplier half-lines.
    slopes = solve(tr(AI), (1, 0, 0))
    assert all(slopes)
    result = []
    for sign in (-1, 1):
        offsets = solve(tr(AI), (0, sign, 0))
        lo = [-q/p for p, q in zip(slopes, offsets) if p > 0]
        hi = [-q/p for p, q in zip(slopes, offsets) if p < 0]
        if lo and hi and max(lo) > min(hi):
            continue
        if lo and hi:
            t = (max(lo)+min(hi))/2
        elif lo:
            t = max(lo)+1
        else:
            t = min(hi)-1
        lam = add(offsets, scale(t, slopes))
        assert min(lam) > 0 and mv(tr(AI), lam) == (t, sign, 0)
        result.append((t, sign, lam))
    return result


def incidence():
    rng = Random(355)
    core = [(60, 0, 0), (-60, 0, 0), (0, 60, 0), (0, -60, 0),
            (0, 0, 60), (0, 0, -60), (33, 34, 29), (-31, -35, 32)]
    A = tuple(add(row, tuple(rng.randint(-9, 9) for _ in row)) for row in core)
    b = (65, 67, 61, 71, 63, 69, 68, 64)
    n, d = len(A), 3
    rot = ((F(3, 5), F(-4, 5), 0), (F(4, 5), F(3, 5), 0), (0, 0, 1))
    levels = [0]*(n-d+1)
    records = []
    shear_checks = 0
    for I in combinations(range(n), d):
        AI = pick(A, I)
        x = solve(AI, pick(b, I))
        slack = add(b, scale(-1, mv(A, x)))
        assert tuple(i for i, v in enumerate(slack) if not v) == I
        viol = {j for j, v in enumerate(slack) if v < 0}
        rays = signs(AI)
        levels[len(viol)] += len(rays)
        records.append((set(I), viol, len(rays)))
        Ar = tuple(mv(rot, a) for a in AI)
        assert bool(signs(Ar)) == bool(rays)
        assert solve(Ar, pick(b, I)) == mv(rot, x)
        for t, sign, lam in rays:
            y = (t, sign, F(0))
            for axis in (0, 1):
                if not x[axis]:
                    continue
                w = tuple((1 if x[axis] > 0 else -1) if i == axis else 0
                          for i in range(d))
                h = F(3, 17)
                r = scale(h/max(b), w)
                B = tuple(add(a, scale(v, r)) for a, v in zip(A, b))
                BI = pick(B, I)
                xb = solve(BI, pick(b, I))
                den = 1+dot(r, x)
                assert den > 1 and scale(den, xb) == x
                assert scale(den, add(b, scale(-1, mv(B, xb)))) == slack
                assert 1/dot(w, xb) == 1/dot(w, x)+h/max(b)
                assert mv(tr(BI), lam) == add(y, scale(dot(x, y), r))
                assert signs(BI)
                shear_checks += 1
    assert min(levels[:2]) > 0
    p = 1-F(1, 2*d)
    expectation = F(0)
    for mask in range(1 << n):
        S = {i for i in range(n) if mask & (1 << i)}
        count = sum(k for I, V, k in records if I <= S and not (V & S))
        expectation += count*p**len(S)*(1-p)**(n-len(S))
    assert expectation == sum(H*p**d*(1-p)**j for j, H in enumerate(levels))
    assert expectation >= F(levels[1], 4*d)
    print("Exact incidence:", len(records), "bases,", 1 << n,
          "subsets, signed levels", levels, "and", shear_checks, "shears")


def packing():
    # Vertices (i,20-i^2) of the intersection of the upper half-plane bounds.
    A = tuple((2*i+1, 1) for i in range(-13, 13))
    b = tuple(20+i*(i+1) for i in range(-13, 13))
    idx = [-12, -11, -9, -8, -5, -3, -1, 0, 1, 3, 6, 9, 10, 12]
    pts = [(i, 20-i*i) for i in idx]
    upper = max(abs(x)+abs(y) for x, y in pts)
    m, g = F(1, 2), F(2, upper)
    for i, x in zip(idx, pts):
        tight = (i+12, i+13)
        assert solve(pick(A, tight), pick(b, tight)) == x
        assert solve(tr(pick(A, tight)), (2*i, 1)) == (m, m)
        slacks = add(b, scale(-1, mv(A, x)))
        assert min(s for j, s in enumerate(slacks) if j not in tight) >= 2
    asum = psum = 0.0
    small = 0
    lastz = -100
    for p, q in zip(pts, pts[1:]):
        i, j = p[0], q[0]
        a, b1 = 2*i, 2*j
        z = F(p[1]-q[1], j-i)
        assert lastz < a < z < b1
        lastz = z
        assert (b1-a)*(j-i) >= 2*m*g*upper
        assert dot((a, 1), add(p, scale(-1, q))) >= m*g*upper
        assert dot((b1, 1), add(q, scale(-1, p))) >= m*g*upper
        D = sqrt(dot(p, p))+sqrt(dot(q, q))
        angular = asinh(b1)-asinh(a)
        chord = (j-i)*sqrt(1+z*z)/D
        if angular <= 1:
            small += 1
            assert angular*chord >= m*g/e
        asum += angular
        psum += chord
    assert 0 < small < len(idx)-1
    assert psum <= 6*(1+log(upper)) and small**2*m*g/e <= asum*psum
    print("Packing:", len(idx), "retained vertices, both interval cases checked")


def certificates():
    # Exact orthogonal decomposition for a noisy 4-dimensional starting basis.
    Q = tuple(scale(F(1, 2), row) for row in
              ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)))
    noise = ((1, 2, -1, 0), (2, 0, -2, 1), (1, 0, 1, 3), (0, 1, 1, 0))
    S = tuple(add(scale(5, row)+(1000,), scale(F(1, 100), z))
              for row, z in zip(Q, noise))
    P = tuple(row[:3] for row in S)
    T = tuple(mv(tr(P), col) for col in tr(Q))
    unit = (F(1, 2),)*4
    z = mv(tr(P), unit)
    w = add(unit, scale(-1, mv(Q, solve(tr(T), z))))
    assert min(w) > 0 and mv(tr(P), w) == (0, 0, 0)
    lam = solve(tr(S), (0, 0, 0, 1))
    assert lam == scale(1/dot(tr(S)[3], w), w)
    x = solve(S, (1,)*4)
    assert x[3] == sum(lam) and dot(x, x) <= F(4, 1000**2)
    # Interpolation on an edge, switching rows at t = 1/2.
    A = ((1, 0), (0, 1), (1, 1), (-1, 0), (0, -1))
    b = (1, 1, 3, 2, 2)
    lifted = tuple(a+(1-v,) for a, v in zip(A, b))
    vertex = solve(lifted[:3], (1, 1, 1))
    assert vertex == (1, 1, F(1, 2))
    assert max(mv(lifted, vertex)) <= 1
    for alpha in (-2, -1, 0):
        assert min(solve(tr(lifted[:3]), (2, 1, alpha))) >= 0
    for t in (F(0), F(1, 4), F(3, 4), F(1)):
        I = (0, 2) if t < F(1, 2) else (0, 1)
        xx = solve(pick(A, I), tuple(1+(b[i]-1)*t for i in I))
        assert max(mv(lifted, xx+(t,))) <= 1
        assert min(solve(tr(pick(A, I)), (2, 1))) > 0
    # Infeasible input. At t_max < 1 the dual gives an exact contradiction.
    A = ((1, 0), (-1, 1), (-1, -1))
    b = (-1,)*3
    lifted = tuple(a+(2,) for a in A)
    y = solve(tr(lifted), (0, 0, 1))
    assert min(y) > 0 and mv(tr(A), y) == (0, 0) and dot(y, b) < 0
    assert solve(lifted, (1,)*3)[2] == sum(y) == F(1, 2)
    # Capped optimum for an unbounded input.
    A = ((0, 1), (-1, -1), (-2, 1))
    b = (2, 3, 4)
    c = (1, 2)
    active = (A[0], (1, 1))
    v = solve(active, (0, 1))
    assert max(mv(A, v)) <= 0 and dot(c, v) > 0
    assert min(solve(tr(active), c)) > 0
    for M in (11, 101, 10**30):
        point = solve(active, (2, M-3))
        assert point == add(solve(active, (2, -3)), scale(M, v))
        assert all(a <= b0 for a, b0 in zip(mv(A, point), b))
    print("Exact certificates: starting basis, slice pivot, infeasibility, ray")


def sphere():
    # On each sampled meridian the projected sum points along the first axis.
    delta = 0.001
    samples = 0
    for d in (3, 4, 9, 64, 127):
        rows = [(0.5, 0.8 if j % 2 == 0 else -0.8) for j in range(d//2*2)]
        if d % 2:
            rows.append((0.5, 0.0))
        rows += [(-0.25, 0.85), (0.95, 0.01), (0.12, 0.1)]
        K = max(sqrt(dot(a, a)) for a in rows)
        P = sum(a[0] for a in rows[:d])
        assert sum(a[1] for a in rows[:d]) == 0

        def B(t):
            v = (cos(t), sin(t))
            return K/sqrt(d)+sum(sorted(abs(dot(a, v)) for a in rows)[-d:])/d

        def h(t):
            return P*delta/(d*d*B(t))

        def angle(t):
            from math import atan2
            return atan2(sin(t), cos(t)+h(t))

        for j in range(1, 151):
            t = pi*j/151
            q = angle(t)
            step = 1.e-6
            hp = (h(t+step)-h(t-step))/(2*step)
            deriv = (angle(t+step)-angle(t-step))/(2*step)
            R = sqrt(1+2*h(t)*cos(t)+h(t)**2)
            assert abs(hp) <= delta and R*B(t) <= 2*B(q)
            area = (1+h(t)*cos(t)-hp*sin(t))/R**(d-1)
            assert area > 0.99
            assert isclose(area, deriv*(sin(q)/sin(t))**(d-3), abs_tol=2.e-8)
            samples += 1
    print("Numerical spherical Jacobian:", samples, "samples")


def scalar_bounds():
    checks = 0
    for d, n in ((2, 3), (3, 3), (6, 30), (40, 1000),
                 (200, 10**8), (4000, 10**35)):
        L = 1+log(n/d)
        J = 1+log(n)
        w = 1.e-7/(d*sqrt(L))
        assert J <= d*L
        for j in range(-72, 121):
            t = j/6
            # An upper bound throughout the integration interval, avoiding
            # cancellation in the difference of two nearly equal Gaussian CDFs.
            closest = max(t-w, min(0.0, t))
            density = exp(-closest**2/2)/sqrt(2*pi)
            phi = erfc(-t/sqrt(2))/2
            tail = erfc(t/sqrt(2))/2
            assert density <= 1000*(sqrt(L)*tail+(d/n)*phi)
            checks += 1
        assert 1000*w*(sqrt(L)*4*d+d) < .01
        assert 32*1.e-6 < .01
        assert 30*.001/n**2+18*.001**2/n**8 < log(2)
        assert 4*n**2*exp(-11.5*d*log(n)) < 1
        k = d+1
        assert log(2)+log(comb(64*k, k-1))-(63*k+1)*log(2) < log(.01)
        for s in (1.0, 1.e-3, 1.e-10, 1.e-60):
            H = 1.e8*(1+s*sqrt(d)*J)
            r = H/(100*sqrt(1+log(d)))
            assert 20*s*sqrt(d) <= r/10
            assert 2*d*exp(-r*r/(32*d*s*s)) < .001
            assert log(n)+d*log(2)/2-(H/10-1)**2/(4*s*s) < -4*(d+1)*log(100*n)
            assert exp(-1.5**2/2)/(2*sqrt(2*pi))-d*exp(-H*H/(32*r*r)) > .03
    # Propagation of the dimension and logarithm powers, using rationals.
    mult_loss = (2-F(1, 2), F(1, 2))
    slack_loss = (1, F(1, 2))
    packing = tuple((a+b)/2 for a, b in zip(mult_loss, slack_loss))
    assert packing == (F(5, 4), F(1, 2))
    assert add(packing, (1, 1)) == (F(9, 4), F(3, 2))
    print("Numerical Gaussian envelopes:", checks, "samples; exact exponent accounting")


if __name__ == "__main__":
    incidence()
    packing()
    certificates()
    sphere()
    scalar_bounds()
    print("PASS. Finite checks only. General bounds require the analytic proof.")
