"""Finite checks for the smoothed simplex bounds. Python 3.9+, standard library, no file inputs."""
from fractions import Fraction as F
from itertools import combinations
from math import asinh, ceil, comb, cos, e, erfc, exp, isclose, log, pi, sin, sqrt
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


def conditional_noise():
    # Recover the variance left after regression on every subset of the other
    # artificial rows. By exchangeability only the subset size matters.
    for d in (2, 3, 4, 9, 12):
        off = -F(d-1, d**3)
        diag = F(1, d)+off
        assert diag+(d-1)*off == F(1, d*d)
        for m in range(d):
            A = tuple(tuple(diag if i == j else off for j in range(m))
                      for i in range(m))
            coeff = solve(A, (off,)*m) if m else ()
            residual = diag-off*sum(coeff)
            assert residual >= F(1, 2*d-1)
            if m == d-1:
                assert residual == F(1, 2*d-1)
    print("Exact conditional variances of starting rows")


def net_scales():
    # Work with log n so that the transition n*(sigma*sqrt(d))^((d-1)/2)
    # can be tested on either side of 1 even for very large row counts.
    for d in (2, 3, 9, 37, 400):
        k = d-1
        for sigma in (1.e-50, 1.e-24, 1.e-12):
            eta = sqrt(sigma*sqrt(d))
            for offset in (-1., 0., 1., d, 100*d):
                ln = -k*log(eta)+offset
                q = max(0., ln+k*log(eta))
                T = sqrt(d+q)
                h = 12*max(exp(-ln/k), sqrt(sigma*d/T))
                B = min(d*exp(ln/k), sqrt(d*T/sigma))
                assert isclose(h*B, 12*d)
                assert .75*q-1.e-8 <= ln+k*log(h/12) <= q+1.e-8
                assert d*2**d*(1+h/2)**k <= 12**k
                assert sigma**2*B <= 2*(sigma*sqrt(ln))**1.5
    print("Numerical net and repetition scales across the transition")


def repeated_rows():
    # Coordinate along the reference vector followed by transverse coordinates.
    rng = Random(1079)
    for d in (2, 3, 9, 25):
        for size in (d, d+1):
            for copies in (1, 2, 8, 25, 250):
                lo, hi = 0., 10.
                for _ in range(60):
                    a = (lo+hi)/2
                    if copies*erfc(a/sqrt(2))/2 > 1:
                        lo = a
                    else:
                        hi = a
                a = max(sqrt(d), hi)
                group = [tuple(rng.gauss(0, 1) for _ in range(size))
                         for _ in range(copies)]
                upper = max(a*(g[0]-a)+dot(g[1:], g[1:])/8 for g in group)
                lower = a*(a-max(g[0] for g in group))
                k = max(1, ceil(max(upper, lower)/d))
                # Include directions chosen after revealing the group.
                for g in group[:8]:
                    z = scale(1/sqrt(dot(g[1:], g[1:])), g[1:])
                    for gamma in (.5, .75, .999, 1.):
                        q = (gamma,)+scale(sqrt(1-gamma**2), z)
                        score = max(dot(x, q) for x in group)
                        bound = d*k/a+2*a*(1-gamma)
                        assert abs(score-a) <= 5*bound
    print("Numerical repeated-row envelopes in both models")


def planar():
    # Compare independent orientation tests for outward hull edges to primal
    # feasibility. The second example has all normals in one open half-plane.
    for points in (((3, 1), (1, 4), (-4, 1), (-1, -3), (2, -2)),
                   ((1, 1), (3, -2), (5, 1), (4, 5), (2, 3))):
        for i, j in combinations(range(len(points)), 2):
            p, q = points[i], points[j]
            normal = (q[1]-p[1], p[0]-q[0])
            values = [dot(normal, x) for x in points]
            level = values[i]
            assert level and values.count(level) == 2
            exposed = (max(values) == level > 0 or min(values) == level < 0)
            x = solve((p, q), (1, 1))
            assert exposed == (max(mv(points, x)) <= 1)
    # Three centered unit Gaussians always form a triangle. The sum over
    # incidences of reciprocal edge lengths is six times the reciprocal
    # moment of a Rayleigh variable of scale sqrt(2).
    step = .002
    angular = 0.
    for i in range(-5000, 5001):
        y = i*step
        f = exp(-y*y/2)/sqrt(2*pi)
        angular += step*3*f*2*f*erfc(-y/sqrt(2))/2
    assert isclose(2*pi*angular, 3*sqrt(pi), rel_tol=1.e-11)
    print("Exact positive-support tests and numerical triangle integral")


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
        delta = 1.e-5/n**5
        assert 5*n**2*delta+delta**2/2 < log(2)
        assert 4*n**2*exp(-11.5*d*log(n)) < 1
        k = d+1
        assert log(2)+log(comb(64*k, k-1))-(63*k+1)*log(2) < log(.01)
        H, rho = 1.e8*n, 1.e4
        assert 20 <= rho/10 and 2*d*exp(-d*rho*rho/32) < .001
        assert exp(-1.5**2/2)/(2*sqrt(2*pi))-d*exp(-H*H/(32*rho*rho)) > .03
        assert (d+1)*log(100*n) <= 5*n*d
        assert .5-.5*log(1+1.e8) < -8 and .5*log(2)-25 < -8
        theta = min(1, (d/L)**.25)
        assert isclose(theta**2/sqrt(d), 1/sqrt(max(d, L)))
        for sigma in (1.e30, 1., 1.e-3, 1.e-10, 1.e-60):
            R0 = max(1, sigma*sqrt(d))
            lower = 1.e6*max(1, .0001*sigma*sqrt(d))
            upper = 1.e6*(2+10*sigma*sqrt(d))
            assert lower >= 100*R0 or isclose(lower, 100*R0, rel_tol=1.e-14)
            assert upper <= 12.e6*R0 or isclose(upper, 12.e6*R0, rel_tol=1.e-14)
            assert sigma*sqrt(d) <= R0
            assert (sigma/(100*R0))**2 <= 1/(2*d-1)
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
    conditional_noise()
    net_scales()
    repeated_rows()
    planar()
    scalar_bounds()
    print("PASS. Finite checks only. General bounds require the analytic proof.")
