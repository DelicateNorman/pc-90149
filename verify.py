"""Auxiliary checks for PC-90149. Run without -O. No simulations of risk."""
from fractions import Fraction as Q
from itertools import product
from math import cos, sin, pi, sqrt, factorial, fsum, log, ceil, dist

if not __debug__:
    raise RuntimeError("enable assertions")

p, q = Q(1, 20), Q(1, 50)
r = Q(345888, 6900025)
h = [Q(v, 2500) for v in (2281, 49, 49, 121)]
d = [Q(v, 25) for v in (-24, 0, 0, 24)]
keys = list(product(range(4), repeat=2))


def push(u):
    # Push six-bit strings to a flat table via the four parity masks.
    law = dict.fromkeys(keys, Q(0))
    for e in range(64):
        m = (e & 0b010010).bit_count()
        j = e.bit_count()-m
        c = p*p*(1+u)
        w = [1-2*p+c, p-c, c][m] * q**j * (1-q)**(4-j)
        code = sum((((e & (3 << s)).bit_count()) % 2) << i
                   for i, s in enumerate((0, 1, 3, 4)))
        law[code//4, code%4] += w
    return law


def check_table(table, u):
    assert set(table) == set(keys)
    assert sum(table.values()) == 1 and min(table.values()) > 0
    for i in range(4):
        for k in (0, 1):
            assert sum(v for x, v in table.items() if x[k] == i) == h[i]
    for i, j in keys:
        assert table[i, j] == h[i]*h[j]+u*p*p*d[i]*d[j]


def channel():
    for j in range(-10, 11):
        u = Q(j, 20)
        check_table(push(u), u)
    a, o, b = map(push, [-Q(1, 2), Q(0), Q(1, 2)])
    grad = {k: b[k]-a[k] for k in keys}
    tv = sum(map(abs, grad.values()))/2
    info = sum(v*v/o[k] for k, v in grad.items())
    assert tv == Q("0.004608") and info == r*r
    latent = p**4 * (1/p**2 + 2/(p*(1-p)) + 1/(1-p)**2)
    assert latent == Q(1, 361) and latent > info
    for u in [-Q(1, 2), Q(1, 7), Q(1, 2)]:
        table = push(u)
        assert sum(table[k]*grad[k]/o[k] for k in keys) == u*info
    print("21 signed amplitudes x 64 errors, 16 symbols: joint TV", tv, float(tv))
    print("observed information", info, "versus latent", latent)
    # A positive perturbation preserving both one-block marginals.
    fake = b.copy()
    for i, j in product((0, 3), repeat=2):
        fake[i, j] += (-1)**(i+j)*Q(1, 10**9)
    try:
        check_table(fake, Q(1, 2))
    except AssertionError:
        print("rejected corrupted likelihood with unchanged marginals")
    else:
        raise AssertionError("accepted corrupted likelihood")


def partial(n, terms):
    return sum(Q((-1)**j, 2**(n+2*j)*factorial(j)*factorial(j+n))
               for j in range(terms))


def spectral():
    lo, hi = partial(0, 16), partial(0, 17)
    w, z = partial(1, 16), partial(1, 17)
    assert Q(".765") < lo < hi < Q(".766")
    assert Q(".440") < w < z < Q(".441")
    tau = Q(2, 48)/(1-Q(1, 8))
    assert tau == Q(1, 21)
    assert min(lo, w)/4-2*tau > Q(".01")
    # Rational upper bound for sqrt(2), then compare squares.
    assert Q("1.415")**2 > 2
    left = lo/Q("1.415")-tau
    assert left > 0 and left**2 > (1-lo*lo)/2
    k, l = Q("61.97225570774852049"), Q("61.97225570774852050")
    assert k*k*r*r*(1-lo*lo) < 4 < l*l*r*r*(1-hi*hi)
    print("alternating bounds + squared rational tests: 61.97225570774852049 < kappa* < 61.97225570774852050")
    print("carrier, separation and geometric tail inequalities: passed")
    return float(lo)


def stress(b):
    # Direct trigonometry, no series or DFT approximation to the waveform.
    T = 100000
    M = ceil(log(T))
    E = (1-b*b)/2

    def regular(f, nu):
        xs = sorted((s*(f+n*nu)) % 1
                    for s in (-1, 1) for n in range(-M, M+1))
        return min(y-x for x, y in zip(xs, xs[1:]+[1+xs[0]])) > log(T)**2/T

    def wave(f, nu, ph, th):
        return [cos(2*pi*f*t+ph+sin(2*pi*nu*t+th)) for t in range(T)]

    def dot(x, y):
        return fsum(a*c for a, c in zip(x, y))/T

    # Includes f=4 nu, 2 f=9 nu, 25 nu=1, endpoints and near-collisions.
    cases = [(f, nu, ph, th)
             for f, nu in ((.16, .031), (.19, .043), (.164, .041),
                           (.18, .04), (.18+.5/T, .04), (.17365, .03827))
             for ph, th in ((0, 0), (pi/2, 0), (2*pi-1.e-8, 2.691))]
    sep, gain, err = [], [], []
    alias = []
    ok = 0
    for f, nu, ph, th in cases:
        g = wave(f, nu, ph, th)
        C = [cos(2*pi*f*t+ph) for t in range(T)]
        R = [a-b*c for a, c in zip(g, C)]
        gain.append(dot(g, C)/sqrt(dot(C, C)))
        if regular(f, nu):
            ok += 1
            err.append(abs(dot(R, R)-E))
        if f == .164 and th == 0:
            assert not regular(f, nu)
            alias.append(dot(R, R)-E)
        # Just beyond tolerance, including changes cancelling one sideband.
        u = (1.000001/T)*(1 if f < .175 else -1)
        v = (1.000001/T)*(1 if nu < .037 else -1)
        for df, dn in [(u, 0), (0, v), (u, v), (u/2, v)]:
            x, y = f+df, nu+dn
            assert max(abs(f-x), abs(nu-y)) > 1/T
            assert .16 <= x <= .19 and .031 <= y <= .043
            for t0 in (0, T/2):
                alt = wave(x, y, ph-2*pi*df*t0, th-2*pi*dn*t0)
                sep.append(dist(g, alt)/sqrt(T))
    assert min(sep) > .01 and min(gain) > sqrt(E) and 0 < ok < len(cases)
    assert max(err) < 1/log(T)**2 and min(alias) < -1.e-6 < 0 < max(alias)
    print("stress at T =", T, "templates", len(cases), "regular", ok, "comparisons", len(sep))
    print("min separation %.8f, min carrier %.8f, max regular energy discrepancy %.3g"
          % (min(sep), min(gain), max(err)))
    print("f=4 nu: residual energy minus E at phases 0, pi/2: %.8g, %.8g" % tuple(alias))


if __name__ == "__main__":
    channel()
    stress(spectral())
