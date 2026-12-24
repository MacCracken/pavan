"""The exact value of every number pavan computes, on Reals, from the formula its source prints (ADR 002), and the rows to try it
on. Nothing here is rearranged for rounding's sake: at 400 bits the printed form is accurate as it stands. The few that cancel to their
last bit at the ends of the f64s take an identity instead, and name it. The public functions without a spec are in NO_SPEC, each with
the reason.

A Spec has the id tests/truth.cyr knows the function by, its rows, and `exact(*args)`: a Real or a list of them, in the order of the
program's outputs. A float among them is an answer that has to be just that: NAN where the right answer is a NaN, or 0.0. A slot
past the list's end has to be 0, and None is one that is not compared. An `exact` that raises Skip has no answer to compare with there:
a refusal, or a row on a decision's edge. A Real that is no number is a fault here, and ends the run.
"""
import math
import random

import real as R
import sources as S
from real import Real


NAN = math.nan


class Skip(Exception):
    pass


class Spec:
    def __init__(self, ident, name, exact, rows, whole=(), after=None, send=None):
        self.ident, self.name, self.exact, self.rows, self.whole, self.after = ident, name, exact, rows, whole, after
        self.send = send or (lambda args: ([(ident, args)], slice(None)))

    @property
    def answers(self):
        """The public functions that it is the exact value of: the one of its name, or those in ANSWERS."""
        return ["pavan_" + name for name in ANSWERS.get(self.name, self.name).split()]


SPECS = []


def spec(ident, rows, whole=(), after=None, send=None):
    """`whole` are the arguments that are counts or flags: exact, so without a spread. `after(args, got)` gives outputs that are
    defined by the ones returned. `send(args)` gives the program's rows for one of these, when it takes several, and the slice of
    all their outputs that `exact` answers."""
    def put(f):
        SPECS.append(Spec(ident, f.__name__, f, rows, whole, after, send))
        return f
    return put


# ── drawing arguments ────────────────────────────────────────────────────────────────────────────────────────────────

def logs(lo, hi):
    return lambda r: 10.0 ** r.uniform(math.log10(lo), math.log10(hi))


def signed(draw):
    return lambda r: r.choice((-1.0, 1.0)) * draw(r)


def flat(lo, hi):
    return lambda r: r.uniform(lo, hi)


def pick(*of):
    return lambda r: (lambda x: x(r) if callable(x) else x)(r.choice(of))


def rows(n, *draws, edges=()):
    def make(name):
        r = random.Random("pavan " + name)
        return [tuple(map(float, e)) for e in edges] + [tuple(float(d(r)) for d in draws) for _ in range(n)]
    return make


def either_of(*sets):
    """Draws of several arguments at once, by one of the sets of draws given: the row's first draw chooses it."""
    held = [None]

    def first(r):
        held[0] = r.choice(sets)
        return held[0][0](r)
    return (first, *(lambda r, i=i: held[0][i](r) for i in range(1, len(sets[0]))))


def near(x, lo=1e-15, hi=0.1):
    off = signed(logs(lo, hi))
    return lambda r: x + off(r)


wide = logs(1e-60, 1e60)
usual = logs(1e-6, 1e6)
gammas = pick(1.4, 1.4, logs(3.0, 1000.0), 5.0 / 3.0, 1.33, 1.0001, flat(1.02, 3.0), 10.0)
machs = pick(flat(0.0, 5.0), near(1.0), logs(1e-6, 1e6))
sup = pick(flat(1.0, 6.0), lambda r: 1.0 + 10.0 ** r.uniform(-14, -1), logs(1.0, 1e6))
heights = pick(flat(-2000.0, 95000.0), flat(0.0, 12000.0), logs(1e-6, 1e5), near(11000.0), near(47000.0))
angles = pick(flat(-3.2, 3.2), signed(logs(1e-9, 1.0)), flat(-0.35, 0.35))
# A number an f64 can hold, whatever its size.
any_f64 = logs(5e-324, 1.7e308)
either = signed(any_f64)
LEVELS = [(h,) for h in (0, 1000, 5000, 11000, 15000, 20000, 25000, 32000, 40000, 47000, 50000, 51000, 60000, 71000, 80000, 84852,
                         90000, 200000, -610)]


def power(x, y):
    return R.exp(y * R.log(x))


def times_exp(t, y):
    """t e^y; an infinity or a 0 as a float where |y| is past 1e6, which no t makes up for: e^y leaves MPFR's own
    exponents at 7e8."""
    if t == 0:
        return Real(0)
    if abs(y) > 1e6:
        return 0.0 if y < 0 else math.copysign(math.inf, float(t))
    return t * R.exp(y)


# The ends of the f64s, as powers of 2: the least of them, the least with all its digits, and the first past them.
ENDS = (-1074, -1022, 1024)


def size(x):
    """log₂ |x|; an infinity of a 0's sign for a 0, and past MPFR's exponents."""
    return float(R.log(abs(x)) / R.log(Real(2)))


def sized(e, sign=1.0):
    """2^e as an f64, or None where it is none."""
    x = 2.0 ** e if e < 1024 else math.inf
    return math.copysign(x, sign) if 0.0 < x < math.inf else None


def at_an_end(r, row, free, values):
    """`row` with the size of one number of `free` chosen from the others', so that one of its values, or the product
    or the quotient of some of the numbers, is near an end of the f64s. None where there is no such number."""
    i, end = r.choice(free), r.choice(ENDS) + r.uniform(-4, 4)
    if row[i] == 0:
        return None
    e = math.log2(abs(row[i]))
    if r.random() < 0.5:                                     # a value, by how fast it goes with the number
        here = values(row)
        there = values((*row[:i], row[i] * (0.00390625 if e > 0 else 256.0), *row[i + 1:]))
        j = r.randrange(len(here))
        rise = (size(there[j]) - size(here[j])) / (-8 if e > 0 else 8)
        e += (end - size(here[j])) / rise if rise and math.isfinite(rise) else math.nan
    else:
        some = [k for k in range(len(row)) if k != i and row[k] != 0 and r.random() < 0.6]
        e = r.choice((-1, 1)) * (end - sum(r.choice((-1, 1)) * math.log2(abs(row[k])) for k in some))
    x = sized(e, row[i]) if e > -1080 else None
    return None if x is None else (*row[:i], x, *row[i + 1:])


def reaching(make, n, *draws):
    """The rows of `make`, and n of `draws` with a value that is an f64, or past either end of them by less than 2^4:
    where a product on the way to it leaves them, it has to be right all the same. In half of these rows a value or a
    product is near an end, by the size of a number that is drawn from any_f64 or either."""
    free = [i for i, d in enumerate(draws) if d in (any_f64, either)]

    def more(name):
        r, exact = random.Random("pavan reaching " + name), next(s.exact for s in SPECS if s.name == name)

        def values(row):
            v = exact(*map(Real, row))
            return [x if isinstance(x, Real) else Real(x) for x in (v if isinstance(v, list) else [v])]
        out, tried = make(name), 0
        end = len(out) + n
        while len(out) < end:
            tried += 1
            if tried > 1000 * n:
                raise ArithmeticError(f"reaching: {name} has no such rows")
            row = tuple(float(d(r)) for d in draws)
            try:
                if free and r.random() < 0.5:
                    row = at_an_end(r, row, free, values)
                if row and any(-1078 < size(v) < 1028 for v in values(row)):
                    out.append(row)
            except Skip:
                continue
        return out
    return more


# ── atmosphere ──────────────────────────────────────────────────────────────────────────────────────────────────────

def isa(h):
    """(T, p) from the hydrostatic equation of US76, table 4's gradients."""
    layer = S.layers()[0]
    for other in S.layers()[1:]:
        if h > other[0]:
            layer = other
    h0, t0, lapse, p0, _ = layer
    dh, g, r = h - h0, S.const("g"), S.const("gas_constant_air")
    t = t0 + lapse * dh
    if t <= 0:
        raise Skip
    if lapse == 0:
        return t, p0 * R.exp(-g * dh / (r * t0))
    return t, p0 * power(t0 / t, g / (r * lapse))


def density(h):
    t, p = isa(h)
    return p / (S.const("gas_constant_air") * t)


@spec(1, rows(400, heights, edges=LEVELS))
def standard_temperature(h):
    return isa(h)[0]


# Under the tables' -5 km the troposphere's gradient goes on without end.
deep = pick(heights, heights, lambda r: -10.0 ** r.uniform(3.7, 56.0))
DEPTHS = [(-5000,), (-99999,), (-100001,)]


@spec(2, rows(500, deep, edges=LEVELS + DEPTHS))
def standard_pressure(h):
    return isa(h)[1]


@spec(3, rows(500, deep, edges=LEVELS + DEPTHS))
def standard_density(h):
    return density(h)


@spec(4, reaching(rows(200, wide, signed(wide)), 100, either, either))
def dynamic_pressure(rho, v):
    return rho * v * v / 2


@spec(5, rows(200, wide, edges=[(288.15,), (216.65,), (4.4e305,), (4.5e305,), (1.7e308,)]))
def speed_of_sound(t):
    return R.sqrt(S.const("gamma") * S.const("gas_constant_air") * t)


@spec(6, rows(200, signed(wide), wide, edges=[(1e155, 1e306)]))
def mach_number(v, t):
    return v / speed_of_sound(t)


@spec(7, rows(500, pick(logs(1e-3, 2e5), flat(1.0, 120000.0), near(101325.0), logs(1e-60, 1e10), logs(1e5, 1e300)),
              edges=[(101325,), (22632.06,), (5474.89,), (868.02,), (110.91,), (66.94,), (3.96,), (0.37,), (1e-9,)]))
def pressure_altitude(p):
    layer = S.layers()[0]
    for other in S.layers()[1:]:
        if p < other[3]:
            layer = other
    h0, t0, lapse, p0, _ = layer
    g, r = S.const("g"), S.const("gas_constant_air")
    if lapse == 0:
        return h0 + r * t0 / g * R.log(p0 / p)
    return h0 + t0 / lapse * (power(p0 / p, r * lapse / g) - 1)


@spec(8, rows(300, pick(flat(-6e6, 1e7), signed(wide), flat(0.0, 1e5)), edges=[(86000,), (11019,)]))
def geopotential_altitude(z):
    r0 = S.const("earth_radius")
    if z <= -r0:
        return NAN
    return r0 * z / (r0 + z)


@spec(9, rows(300, pick(flat(-1e7, 6.3e6), flat(0.0, 1e5), logs(1e-60, 1e6), lambda r: -10.0 ** r.uniform(-60, 60)),
              edges=[(84852,), (11000,), (-1e16,), (-1e18,)]))
def geometric_altitude(h):
    r0 = S.const("earth_radius")
    if h >= r0:
        raise Skip
    return r0 * h / (r0 - h)


# ── coefficients and forces ─────────────────────────────────────────────────────────────────────────────────────────

@spec(10, rows(300, pick(angles, signed(logs(1e-60, 1e15)))))
def lift_coefficient_thin_airfoil(a):
    return R.tau() * R.sin(a)


def helmbold(a0, ar):
    """a₀A/(k + √(A² + k²)), k = a₀/π. That sum may cancel to its last bit for k < 0, where it is A²/(√(A² + k²) − k)."""
    k = a0 / R.pi()
    root = R.sqrt(ar * ar + k * k)
    return a0 * ar / (k + root) if k >= 0 else a0 * (root - k) / ar


@spec(11, reaching(rows(300, pick(math.tau, flat(3.0, 7.0), signed(usual)), pick(flat(0.1, 40.0), usual),
                        edges=[(1.17e53, 6e-269), (-1e-10, 1e-320), (1e308, 1e308), (0, 7.5), (0, 1e-320)]), 200, either, any_f64))
def finite_wing_lift_slope(a0, ar):
    return helmbold(a0, ar)


@spec(12, reaching(rows(300, pick(flat(0.005, 0.1), signed(usual)), signed(usual), usual, pick(flat(0.6, 1.0), usual),
                        edges=[(0, 1e-200, 1e-200, 1e-200), (0.02, 1e200, 1e300, 1e300), (-1.7e308, 1.1e155, 4, 1), (0, 0, 1e-320, 1)]),
                   200, pick(0.0, either), either, any_f64, any_f64))
def drag_coefficient(cd0, cl, ar, e):
    return cd0 + cl * cl / (R.pi() * e * ar)


@spec(13, rows(100, signed(wide), signed(wide)))
def lift_to_drag_ratio(cl, cd):
    return cl / cd


@spec(14, reaching(rows(200, wide, wide, usual,
                        edges=[(1e-308, 1e308, 2.5),
                               (2.2250738585072014e-308, 6.968332495162302e300, 74889383.63096394),
                               (4.408240877094967e-41, 9.770591425549341e270, 5.292339399348929e304),
                               (8.4e-323, 283.13435245436636, 3.8112968120090496e291)]),
                   200, any_f64, any_f64, any_f64))
def max_lift_to_drag_ratio(cd0, ar, e):
    return R.sqrt(R.pi() * e * ar / cd0) / 2


@spec(15, reaching(rows(200, wide, wide, usual), 200, any_f64, any_f64, any_f64))
def cl_at_max_ld(cd0, ar, e):
    return R.sqrt(R.pi() * e * ar * cd0)


@spec(16, reaching(rows(100, signed(wide), wide, signed(wide), edges=[(1e200, 1e200, 0), (1e-200, 0, 1e300)]),
                   200, either, any_f64, either))
def lift(q, s, c):
    return q * s * c


@spec(17, reaching(rows(100, signed(wide), wide, signed(wide), edges=[(1e200, 1e200, 0), (1e-200, 0, 1e300)]),
                   200, either, any_f64, either))
def drag(q, s, c):
    return q * s * c


@spec(18, reaching(rows(200, wide, signed(wide), wide, wide), 200, any_f64, either, any_f64, any_f64))
def reynolds_number(rho, v, length, mu):
    return rho * v * length / mu


@spec(19, rows(300, pick(flat(100.0, 2000.0), usual), edges=[(273.15,), (288.15,), (216.65,)]))
def air_dynamic_viscosity(t):
    return S.const("sutherland_beta") * t * R.sqrt(t) / (t + S.const("sutherland_s"))


@spec(20, reaching(rows(200, usual, signed(usual), usual, signed(usual), usual, signed(usual), usual,
                        edges=[(1e200, 1e200, 1e200, 0, 0, 0, 1),
                               (7.889983646720621, -2.2969090788852e-140, 9.345602487270929e-38,
                                -1.3091463468772069e193, -8.69045598948243e68, 1.8064079336509907e51,
                                -1.7976931348623157e308),
                               (4.662379947814541e19, 2.316958817426622, -3.859820071206782e-34, 0.004914516880605846,
                                1.5891690499444645e153, 4.8726570057e288, -2.2250738585072014e-308)]),
                   200, any_f64, either, any_f64, either, any_f64, either, any_f64))
def compute_aero_force(rho, v, s, cl, cd, cm, c):
    q = rho * v * v / 2
    return [q * s * cl, q * s * cd, q * s * c * cm]


@spec(21, reaching(rows(400, signed(usual), signed(usual), angles), 100, either, either, either))
def body_to_wind(cn, ca, a):
    return [cn * R.cos(a) - ca * R.sin(a), cn * R.sin(a) + ca * R.cos(a)]


# ── the boundary layer ──────────────────────────────────────────────────────────────────────────────────────────────

@spec(22, reaching(rows(200, usual, wide, edges=[(1.5e308, 1e18)]), 100, any_f64, any_f64))
def blasius_thickness(x, re):
    return S.blasius()[1] * x / R.sqrt(re)


@spec(23, reaching(rows(300, usual, pick(wide, logs(1e-320, 1e308)), edges=[(3e-308, 1e-30)]), 100, any_f64, any_f64))
def turbulent_thickness(x, re):
    return Real("0.37") * x / power(re, Real(1) / 5)


@spec(24, rows(300, pick(wide, any_f64)))
def skin_friction_laminar(re):
    return 2 * S.blasius()[0] / R.sqrt(re)


@spec(25, rows(300, pick(wide, logs(1e-320, 1e308))))
def skin_friction_turbulent(re):
    return Real("0.027") / power(re, Real(1) / 7)


# The edges: a stream from behind, none, a first cell thicker than the layer, counts that a plain quotient cannot hold,
# thin air.
@spec(133, reaching(rows(300, logs(1e-3, 1e2), logs(1e-2, 1e3), heights, logs(1e-1, 1e2), flat(0.9, 1.5),
                         edges=[(1, -50, 0, 1, 1.2), (1, 0, 0, 1, 1.2), (0.1, 0.5, 0, 30, 1.2), (1, 50, 0, 1e-310, 1.2),
                                (1, 50, 0, 1, 1e308), (1, 50, 4e6, 1, 1.2), (1, 50, 5e6, 1, 1.2), (1e200, 1e200, 0, 1, 1.2)]),
                    400, any_f64, either, pick(heights, flat(-1e6, 6e6)), any_f64, pick(flat(0.9, 1.5), any_f64)))
def bl_mesh_params(chord, v, h, y_plus, ratio):
    ratio = ratio if ratio > Real("1.01") else Real("1.01")
    if v == 0:
        return [Real("0.00001"), Real(10), ratio, 0.0]
    nu = air_dynamic_viscosity(standard_temperature(h)) / density(h)
    re = abs(v) * chord / nu
    turbulent = re > 500000
    thick = turbulent_thickness(chord, re) if turbulent else blasius_thickness(chord, re)
    cf = skin_friction_turbulent(re) if turbulent else skin_friction_laminar(re)
    first = y_plus * nu / (abs(v) * R.sqrt(cf / 2))
    n = R.log(1 + thick * (ratio - 1) / first) / R.log(ratio)
    if abs(float(n) - round(float(n))) < 1e-6:              # which side of a whole number it is on is anyone's guess
        return [first, None if n > Real("4.5") else Real(5), ratio, thick]
    return [first, Real(max(5, math.ceil(float(n)))), ratio, thick]


# ── wind ────────────────────────────────────────────────────────────────────────────────────────────────────────────

@spec(26, rows(200, usual, angles))
def wind_from_speed_direction(v, d):
    return [v * R.cos(d), v * R.sin(d)]


@spec(27, reaching(rows(200, signed(wide), signed(wide), signed(wide), edges=[(3, 4, 0), (1e-200, 1e-200, 0), (1e200, 1e200, 1e200)]),
                   100, either, either, either))
def wind_speed(x, y, z):
    return R.sqrt(x * x + y * y + z * z)


@spec(28, rows(400, usual, logs(1.0, 1e4), logs(1.0, 1e4), logs(1e-6, 1.0), edges=[(10, 1.0001, 10, 1), (10, 50, 1.0000001, 1)]))
def log_wind_profile(v, z, zr, z0):
    if not (z > z0 and zr > z0):
        raise Skip
    return v * R.log(z / z0) / R.log(zr / z0)


@spec(29, reaching(rows(400, usual, usual, usual, pick(0.14, 0.3, flat(-1.0, 2.0)),
                        edges=[(10, 3e-160, 1e160, 0.14), (10, 1e160, 3e-160, 0.14), (10, 3e-162, 1e160, 0.01),
                               (10, 1e-200, 1e200, -0.1), (0, 1e300, 1, 2), (0, 5, 1, 1e300), (1, 5, 1, 1e300), (1, 1, 5, 1e300)]),
                   200, either, any_f64, any_f64, signed(logs(1e-3, 10.0))))
def power_law_wind_profile(v, z, zr, a):
    return times_exp(v, a * R.log(z / zr))


# The formula steps at its limits, so each side of them has a spec of its own: a row on a limit, or an ulp from one, is judged by the
# formula that holds there, half an ulp past the limit too.
@spec(30, rows(900, flat(-60.0, 10.0), pick(flat(4.8, 120.0), logs(4.8, 1e6), logs(4.8, 1e6), logs(4.8, 1e308)),
               edges=[(-10, 20), (10, 4.8), (10, 20), (0, 4.8), (9.999999999999998, 4.800000000000001), (-1e308, 5), (-1e300, 1e40)]))
def wind_chill(t, v):
    p = power(v, Real("0.16"))
    return Real("13.12") + Real("0.6215") * t - Real("11.37") * p + Real("0.3965") * t * p


@spec(32, rows(0, edges=[(0, 0), (15, 30), (10.05, 20), (10.000000000000002, 4.8), (10.000000000000002, 20), (10, 4.799999999999999),
                         (5, 4.79), (-60, 4.799999999999999), (1e308, 1e308)]),
      send=lambda args: ([(30, args)], slice(None)))
def wind_chill_outside(t, v):
    return t


any_height = pick(heights, logs(1e5, 1e7), lambda r: -10.0 ** r.uniform(3.7, 110.0))


@spec(31, reaching(rows(400, usual, flat(0.0, 80000.0), angles, usual, flat(0.005, 0.1), flat(1.0, 40.0), flat(0.5, 1.0),
                        edges=[(60, 1000, 0.05, 16.2, 0.027, 7.5, 0.8), (1e160, 5e6, 0.05, 1, 0.027, 7.5, 0.8),
                               (60, 0, 0, 16.2, 0.027, 7.5, 0.8), (1e-100, -1e80, 0.1, 1, 0.027, 7.5, 0.8),
                               (1e150, 0, 1e-300, 1e200, 0, 1e-100, 1e-300),
                               (-2.531747769591555e117, 4025034.404629021, 5.489539946087264, 3.449320528337097e307,
                                -2.685873646e-314, 9.163035335677414e-162, 5.800962863071176e-115),
                               (1.4870145502805968e-155, 68985.09403348112, 5.167825526144211, 2.67880266563644e133, 0,
                                2.5757549949352544e147, 2.6440368949726526e-29),
                               (0.970393243633272, -35380.84579375231, 6.497028689094111e-12, 1.7393410777274887e296,
                                0.07344931717925299, 6.61150086644e-313, 8.057380656789093e-230)]),
                   200, any_f64, any_height, either, any_f64, pick(0.0, any_f64), any_f64, any_f64))
def aero_body_compute_forces(v, h, a, s, cd0, ar, e):
    q = density(h) * v * v / 2
    cl = helmbold(R.tau(), ar) * R.sin(a)
    return [q * s * cl, q * s * (cd0 + cl * cl / (R.pi() * e * ar))]


# ── compressible flow: NACA Report 1135; Fanno and Rayleigh flow: Çengel and Cimbala, tables A-15 and A-16 ──────────
# At γ = 1 the exponents 1/(γ − 1) are infinite: those functions have the limits written out for it. No gas has a γ
# below it: the spread at γ = 1 is then that of the side above it.

def gas(g):
    return g if g > 1 else Real(1)


def closely(g):
    """The precision for a formula whose terms cancel, by a factor of up to γ² where γ is large."""
    return R.at(R.PREC + (2048 if g > 1000 else 0))


any_gamma = pick(1.4, lambda r: 1.0 + 10.0 ** r.uniform(-15.6, 0.0), logs(1.0, 1e20), logs(1.0, 1.7e308),
                 logs(1.0, 1.7e308),
                 lambda r: 2.0 ** r.randrange(1, 1024))


def any_gas(r, isothermal=True):
    """(M, γ) of any size, M above 0, half of them with M², (γ − 1)M² or γM² near an end of the f64s. γ = 1 now
    and then."""
    g = 1.0 if isothermal and r.random() < 0.05 else any_gamma(r)
    x = r.choice((1.0, g, max(g - 1, 2.0 ** -52)))
    anywhere_else = any_f64(r), usual(r), near(1.0, 1e-15, 0.5)(r)
    at_end = sized((r.choice(ENDS) + r.uniform(-60, 4) - math.log2(x)) / 2)
    m = r.choice((*anywhere_else, at_end, at_end, at_end))
    return m or 5e-324, g


def gases(make, n, supersonic=False, signs=(1.0,)):
    """The rows of `make`, and n of any_gas. Where M is to be above 1, the inverse of one that is not."""
    def more(name):
        r = random.Random("pavan gases " + name)
        out = make(name)
        for _ in range(n):
            m, g = any_gas(r)
            if supersonic and m < 1:
                m = min(1 / m, 1.7e308)
            out.append((r.choice(signs) * m, g))
        return out
    return more


@spec(40, gases(rows(300, machs, gammas,
                     edges=[(0, 1.4), (1, 1.4), (2, 1.4), (2, 1), (1e155, 1.4), (1.5847714489357519e156, 1.4)]),
                300, signs=(-1.0, 1.0)))
def isentropic_temperature_ratio(m, g):
    return 1 / (1 + (gas(g) - 1) / 2 * m * m)


@spec(41, gases(rows(400, machs, gammas, edges=[(0, 1.4), (1, 1.4), (2, 1.4), (0.5, 1), (2, 1), (1e145, 1e20),
                                                (64548.03321069948, 28.826154138486803)]), 300, signs=(-1.0, 1.0)))
def isentropic_pressure_ratio(m, g):
    if g <= 1:
        return times_exp(Real(1), -m * m / 2)
    return times_exp(Real(1), -g / (g - 1) * R.log(1 + (g - 1) / 2 * m * m))


@spec(42, gases(rows(400, machs, gammas, edges=[(0, 1.4), (1, 1.4), (2, 1.4), (0.5, 1), (2, 1), (1e155, 10)]), 300,
                signs=(-1.0, 1.0)))
def isentropic_density_ratio(m, g):
    if g <= 1:
        return times_exp(Real(1), -m * m / 2)
    return times_exp(Real(1), -R.log(1 + (g - 1) / 2 * m * m) / (g - 1))


def area_ratio(m, g):
    if g <= 1:
        return times_exp(1 / m, (m * m - 1) / 2)
    return times_exp(1 / m, (g + 1) / (2 * (g - 1)) * R.log((2 + (g - 1) * m * m) / (g + 1)))


@spec(43, gases(rows(500, machs, gammas, edges=[(1, 1.4), (1.5, 1.4), (1e-12, 1.4), (1e-60, 1.4), (-2, 1.4), (0.5, 1),
                                                (1.1, 1), (5, 1), (1.8741772319129916e16, 71.61494811834447),
                                                (1e155, 10), (1e-100, 1e100)]), 300, signs=(-1.0, 1.0)))
def isentropic_area_ratio(m, g):
    if m == 0:
        raise Skip
    return area_ratio(m, g)


def solve(f, lo, hi):
    """The root of f in [lo, hi]: f changes sign once there. Halving, then the secant's steps. The result is the root
    when f, worked out with twice the bits, changes sign within 2^-200 of it. Where it does not, or has one sign at
    both ends, as where f takes nearly equal numbers from each other, all of it again with twice the bits, up to 8 times
    PREC; past that it is an error."""
    for bits in [k * R.PREC for k in (1, 2, 4, 8)]:
        with R.at(bits):
            try:
                x = R.bisect(f, Real(lo), Real(hi), 70)
            except ArithmeticError:
                continue
            step = abs(x) * Real(2) ** -72
            for _ in range(12):
                f0, f1 = f(x), f(x + step)
                if f0 == 0 or f1 == f0:
                    break
                step = f0 * step / (f1 - f0)
                x = x - step
                if abs(step) <= abs(x) * Real(2) ** -250:
                    break
        with R.at(2 * bits):
            near = abs(x) * Real(2) ** -200
            below, above = f(x - near), f(x + near)
        if below < 0 < above or above < 0 < below:
            return x
    raise ArithmeticError("solve: no root to be had")


@spec(44, rows(330, *either_of((pick(flat(1.0, 10.0), lambda r: 1.0 + 10.0 ** r.uniform(-14, -1), logs(1.0, 1e8),
                                     logs(1.0, 1e60)), gammas),
                               (pick(lambda r: 1.0 + 10.0 ** r.uniform(-15.6, 0.0), logs(1.0, 1.7e308)), any_gamma)),
               pick(0.0, 1.0), edges=[(1, 1.4, 1), (1.17616705, 1.4, 1), (1.6875, 1.4, 1), (1.6875, 1.4, 0),
                                      (301.8055213531785, 15.22431520477049, 1),
                                      (1.399624908479921, 209.41189499671358, 1),
                                      (1.0002596301531599, 282881.4405522776, 1), (1.0000000000000013, 1e200, 0),
                                      (1.0000000000006566, 8.293123831605925e16, 0),
                                      (5.691382351335072e158, 12.96717150784988, 0),
                                      (8.417731810390706, 1.0000000000000002, 1),
                                      (1.0000000000000002, 983242610394520.0, 1),
                                      (1.0000000000000002, 887783338857057.2, 1)]), whole=(2,))
def mach_from_area_ratio(ar, g, supersonic):
    if ar == 1:
        return Real(1)
    if ar < 1:
        raise Skip

    def f(l):                                                # M² itself may be past MPFR's exponents
        top = (2 * l + R.log((2 * R.exp(-2 * l) + g - 1) / (g + 1)) if l > 1
               else R.log((2 + (g - 1) * R.exp(2 * l)) / (g + 1)))
        return top * (g + 1) / (2 * (g - 1)) - l - R.log(ar)
    # ln M: below, A/A* > (2/(γ+1))^e/M; above, A/A* ≥ (κ M²)^(1/(2κ))/M = κ^(1/2κ) M^(2/(γ−1)).
    if supersonic == 0:
        return R.exp(solve(f, -R.log(ar) - (g + 1) / (2 * (g - 1)) * R.log((g + 1) / 2) - 1, Real(0) - Real(2) ** -80))
    top = (R.log(ar) + (g + 1) / (2 * (g - 1)) * R.log((g + 1) / (g - 1))) * (g - 1) / 2 * Real("1.001") + 1
    l = solve(f, Real(2) ** -80, top)
    return R.exp(l if l < 1000000 else Real(1000000))        # past the f64s all the same


@spec(45, gases(rows(300, sup, gammas, edges=[(1, 1.4), (2, 1.4), (0.5, 1.4), (2, 1), (1e200, 1)]), 200, True))
def normal_shock_mach(m, g):
    g = gas(g)
    if m < 1:
        return m
    return R.sqrt((1 + (g - 1) / 2 * m * m) / (g * m * m - (g - 1) / 2))


@spec(46, gases(rows(300, sup, gammas, edges=[(1, 1.4), (2, 1.4), (0.5, 1.4), (2, 1)]), 200, True))
def normal_shock_pressure_ratio(m, g):
    return Real(1) if m < 1 else 1 + 2 * g * (m * m - 1) / (g + 1)


@spec(47, gases(rows(300, sup, gammas, edges=[(1, 1.4), (2, 1.4), (0.5, 1.4), (2, 1), (2, 1e200),
                                              (1e155, 1.0000000000000002)]), 200, True))
def normal_shock_temperature_ratio(m, g):
    g = gas(g)
    if m < 1:
        return Real(1)
    w = m * m
    return (2 * g * w - (g - 1)) * ((g - 1) * w + 2) / ((g + 1) ** 2 * w)


@spec(48, gases(rows(300, sup, gammas, edges=[(1, 1.4), (2, 1.4), (0.5, 1.4), (2, 1)]), 200, True))
def normal_shock_density_ratio(m, g):
    g = gas(g)
    return Real(1) if m < 1 else (g + 1) * m * m / ((g - 1) * m * m + 2)


@spec(49, gases(rows(500, sup, gammas,
                     edges=[(1, 1.4), (2, 1.4), (0.5, 1.4), (1.0000001, 1.4), (1.1, 1), (2, 1), (5, 1), (1e155, 10)]),
                200, True))
def normal_shock_total_pressure_ratio(m, g):
    if m < 1:
        return Real(1)
    w = m * m
    if g <= 1:
        return times_exp(w, (1 / w - w) / 2)
    # the two powers in one exponential: near γ = 1 each may be past MPFR's exponents
    both = g * R.log((g + 1) * w / ((g - 1) * w + 2)) + R.log((g + 1) / (2 * g * w - (g - 1)))
    return times_exp(Real(1), both / (g - 1))


def w_at_most(m, g):
    """M² sin² β − 1 at the greatest deflection: NACA 1135 eq. 168."""
    w = m * m
    root = R.sqrt((g + 1) * ((g + 1) * w * w + 8 * (g - 1) * w + 16))
    return ((g + 1) * w - 4 + root) / (4 * g) - 1


def tan_deflection(w, s2, c2, m, g):
    """tan δ by eq. 139a, at M² sin² β = 1 + w, sin² β = s2 and cos² β = c2: each of the three may be too small
    for its difference from the others."""
    return 2 * R.sqrt(c2 / s2) * w / (2 + m * m * (g - 1 + 2 * c2)) if c2 > 0 else Real(0)


@spec(50, gases(rows(400, pick(flat(1.0, 6.0), lambda r: 1.0 + 10.0 ** r.uniform(-14, -1), logs(1.0, 1e6)), gammas,
                     edges=[(1, 1.4), (2, 1.4), (0.5, 1.4), (1e30, 1.4), (2, 1), (1e10, 1), (1e200, 1)]), 200, True))
def max_deflection_angle(m, g):
    g = gas(g)
    if m <= 1:
        return Real(0)
    # eq. 168 as cos² β = 1 − sin² β, multiplied out: at γ = 1 it is about 1/M², which a difference loses
    w = m * m
    root = R.sqrt((g + 1) * ((g + 1) * w * w + 8 * (g - 1) * w + 16))
    c2 = 2 * (w - 1) * ((g - 1) * w + 2) / (w * ((3 * g - 1) * w + 4 + root))
    return R.atan(tan_deflection(w - 1 - w * c2, 1 - c2, c2, m, g))


def deflections(n):
    def make(name):
        r = random.Random("pavan " + name)
        out = [(2.0, 0.17453292519943295, 1.4, 0.0), (2.0, 0.17453292519943295, 1.4, 1.0), (2.0, 0.0, 1.4, 0.0), (2.0, 0.0, 1.4, 1.0),
               (1.0, 0.0, 1.4, 0.0), (3.0, 1e-12, 1.4, 0.0), (3.0, 1e-12, 1.4, 1.0), (1e200, 0.0, 1.4, 0.0),
               (1e200, 0.1, 1.4, 0.0), (1e200, 0.1, 1.4, 1.0), (1e100, 1e-300, 1.4, 0.0), (1e200, 1e-150, 1.4, 0.0),
               (1e200, 1e-99, 1.4, 0.0), (1e200, 1e-200, 1.4, 0.0),
               (7.604369494186736e154, 3.6068037677046423e-23, 1.743045643845527e16, 0.0)]
        for i in range(n):
            m, g = (float(sup(r)), float(gammas(r))) if i % 4 else any_gas(r, isothermal=False)
            m = m if m >= 1 else min(1 / m, 1.7e308)
            if m == 1:
                continue
            most = float(max_deflection_angle(Real(m), Real(g)))
            share = r.choice((r.uniform(0, 1), 10 ** r.uniform(-9 if i % 4 else -300, 0), 1 - 10 ** r.uniform(-9, -1)))
            out.append((m, most * share, g, float(r.randrange(2))))
        return out
    return make


@spec(51, deflections(330), whole=(3,))
def oblique_shock_angle(m, th, g, strong):
    if m <= 1 and th == 0:
        return R.pi() / 2
    if th == 0:
        return R.pi() / 2 if strong == 1 else R.asin(1 / m)
    top, t = w_at_most(m, g), R.tan(th)

    def by_sine(w):
        s2 = (1 + w) / (m * m)
        return tan_deflection(w, s2, 1 - s2, m, g) - t

    def by_cosine(c):                                        # c = M cos β
        c2 = c * c / (m * m)
        return tan_deflection(m * m - 1 - c * c, 1 - c2, c2, m, g) - t
    if by_sine(top) <= 0:
        raise Skip
    if strong == 1:                                          # β = acos(c/M) keeps its digits near π/2
        return R.acos(solve(by_cosine, Real(0), R.sqrt(m * m - 1 - top)) / m)
    # in ln w, for w may be far below top: tan δ < w M, by eq. 139a
    return R.asin(R.sqrt(1 + R.exp(solve(lambda u: by_sine(R.exp(u)), R.log(t / m), R.log(top)))) / m)


def shocks(make, n):
    """The rows of `make`, and n of any_gas with angles of any size and sign: a shock on the Mach angle, one at any
    angle, or one beside a multiple of π, and a deflection of any size below it, of nearly its own, or as near as an
    f64 comes to what β is past a multiple of π, where sin(β − θ) is next to 0; a quarter of them with β for θ
    and θ for β. Half an ulp of a large angle may take M₂ through ∞. The judge's spread, from the two ends
    alone, does not show that, and M₂ has to be right there all the same."""
    def more(name):
        r = random.Random("pavan shocks " + name)
        out, turn = make(name), signed(logs(1e-17, 1.0))
        for i in range(n):
            m, g = any_gas(r) if i % 2 else (float(flat(1.0, 10.0)(r)), float(gammas(r)))
            b = r.choice((math.asin(1 / max(m, 1.0)), r.uniform(-4, 4), either(r), signed(logs(1.0, 9e15))(r),
                          r.randrange(5) * math.pi + turn(r)))
            with R.at(R.PREC + 2048):
                past = float(b - R.floor(Real(b) / R.pi() + 0.5) * R.pi())
            th = r.choice((b * turn(r), b * (1 + turn(r)), either(r), past))
            if r.random() < 0.25:
                b, th = th, b
            out.append((r.choice((1.0, 1.0, -1.0)) * m, b, th, g))
        return [row for row in out if all(map(math.isfinite, row))]
    return more


# The edges: a deflection that β − θ rounded has not all of, or nothing; β − θ within 1e-33 of 25π; M₁ sin β
# below the f64s; β − θ past them; and four pairs of angles whose difference is next to a multiple of π, within
# 2^-123 in the last, the nearest that a search over the exponents of both found.
@spec(52, shocks(rows(300, flat(1.05, 6.0), flat(0.6, 1.5), flat(0.0, 0.5), gammas,
                      edges=[(2, 0.7, 0.1, 1),
                             (3.393967913591238, 3.116313719846633, 0.00016916532640798287, 1.4),
                             (9.407816352551285, 3.1407020669259706, 1.386868872078896e-06, 1.4),
                             (1.000000199209593, 9.422025297494343, 6.267745860883707e-10, 34270.95),
                             (2, 78.53981633974483, 4.91096680932118e-16, 1.4), (2, 0.7, 1e20, 1.4),
                             (1e-200, 1e-200, 0, 1.4), (2, 1.7e308, -1.7e308, 1.4), (2, 0.5, 0.5, 1.4),
                             (2, 8029622703.971658, -3.909921011839251e-07, 1.4),
                             (2, 3.569566175599118e-05, 2050600093367008.5, 1.4),
                             (2, 3.663643364397972e16, 1.514217814532847e106, 1.4),
                             (2, 3.87346447061924e279, 4.6986821558573355e-07, 1.4)]), 1000))
def oblique_shock_mach(m, b, th, g):
    if b == th:
        return 0.0
    with R.at(R.PREC + 2048):                                # β − θ exactly, whatever their sizes
        turned = R.sin(b - th)
    return normal_shock_mach(m * R.sin(b), g) / turned


def prandtl_meyer(m, g):
    with closely(g):
        k = (gas(g) - 1) / (g + 1)
        x = R.sqrt(m * m - 1)
        return x - R.atan(x) if k == 0 else R.atan(R.sqrt(k) * x) / R.sqrt(k) - R.atan(x)


@spec(53, gases(rows(500, sup, gammas, edges=[(1, 1.4), (2, 1.4), (0.5, 1.4), (1e200, 1.4), (1.5, 1.4), (1.7, 100),
                                              (1.5, 1000), (2, 1e6), (1.1, 1), (2, 1), (5, 1), (2, 1e200)]), 200, True))
def prandtl_meyer_angle(m, g):
    return Real(0) if m <= 1 else prandtl_meyer(m, g)


def expansions(n):
    def make(name):
        r = random.Random("pavan " + name)
        out = [(0.0, 1.4), (0.46041367, 1.4), (1e-12, 1.4), (1e-320, 1.4), (0.00045348684404091134, 905.67),
               (1e-7, 1e6)]
        for i in range(n):
            g = float(gammas(r)) if i % 4 else any_gamma(r)
            k = Real(g - 1) / (Real(g) + 1)
            most = float(R.pi() / (Real(g) + 1) / (R.sqrt(k) * (1 + R.sqrt(k))))
            share = r.choice((r.uniform(0, 1), 10 ** r.uniform(-15 if i % 4 else -300, 0), 1 - 10 ** r.uniform(-9, -1)))
            out.append((most * share, g))
        return out
    return make


@spec(54, expansions(330))
def mach_from_prandtl_meyer(nu, g):
    if nu == 0:
        return Real(1)
    with closely(g):
        k = R.sqrt((g - 1) / (g + 1))
        most = R.pi() / 2 * (1 / k - 1)
        if nu >= most * (1 - Real(2) ** -50):
            raise Skip
        # in the angle φ = atan(k √(M² − 1)): ν = φ/k − atan(tan φ/k)
        phi = solve(lambda p: p / k - R.atan(R.tan(p) / k) - nu, Real(0), R.pi() / 2 - Real(2) ** -80)
        x = R.tan(phi) / k
        return R.sqrt(1 + x * x)


@spec(55, gases(rows(600, machs, gammas,
                     edges=[(1, 1.4), (2, 1.4), (0.5, 1.4), (1e-6, 1.4), (1.0000001, 1.4), (0.5, 1), (2, 1), (1e200, 1),
                            (1.7673119819307043e-155, 2.4660843028015875e276), (2, 1e130)]),
                300, signs=(-1.0, 1.0)))
def fanno_parameter(m, g):
    if m == 0:
        raise Skip
    with closely(g):
        g = gas(g)
        w = m * m
        return (1 - w) / (g * w) + (g + 1) / (2 * g) * R.log((g + 1) * w / (2 + (g - 1) * w))


@spec(56, gases(rows(300, machs, gammas, edges=[(1, 1.4), (2, 1.4), (0, 1.4), (2, 1), (1e60, 1e200), (1e155, 1.4)]),
                300, signs=(-1.0, 1.0)))
def fanno_temperature_ratio(m, g):
    return (g + 1) / (2 + (gas(g) - 1) * m * m)


@spec(57, gases(rows(300, machs, gammas, edges=[(1, 1.4), (2, 1.4), (1e-15, 1.4), (2, 1), (1e60, 1e200), (1e155, 1.4),
                                                (6.724897436092068e160, 1.4)]), 300, signs=(-1.0, 1.0)))
def fanno_pressure_ratio(m, g):
    if m == 0:
        raise Skip
    return R.sqrt(fanno_temperature_ratio(m, g)) / m


@spec(58, gases(rows(300, machs, gammas, edges=[(1, 1.4), (2, 1.4), (0, 1.4), (2, 1), (1e120, 1e190), (1e-310, 1e305)]),
                200, signs=(-1.0, 1.0)))
def rayleigh_temperature_ratio(m, g):
    return ((g + 1) * m / (1 + g * m * m)) ** 2


@spec(59, gases(rows(300, machs, gammas, edges=[(1, 1.4), (2, 1.4), (0, 1.4), (2, 1), (1e60, 1e200)]), 200,
                signs=(-1.0, 1.0)))
def rayleigh_pressure_ratio(m, g):
    return (g + 1) / (1 + g * m * m)


@spec(60, gases(rows(400, machs, gammas, edges=[(1, 1.4), (2, 1.4), (0, 1.4), (-2, 1.4), (2, 1), (0.5, 1e200)]), 200,
                signs=(-1.0, 1.0)))
def rayleigh_total_temperature_ratio(m, g):
    w = m * m
    return 2 * (g + 1) * w * (1 + (g - 1) / 2 * w) / (1 + g * w) ** 2


# ── propulsion ──────────────────────────────────────────────────────────────────────────────────────────────────────

def sigma(h):
    return density(h) / density(Real(0))


def ln_sigma(h):
    """ln σ: σ itself is past MPFR's exponents from 4e12 m up, and is 1 to 400 bits near sea level."""
    layers, r = S.layers(), S.const("gas_constant_air")
    top = layers[-1]
    if h > top[0]:
        return R.log(density(top[0]) / density(Real(0))) - S.const("g") * (h - top[0]) / (r * top[1])
    if h <= layers[1][0]:
        lapse = layers[0][2]
        return (-S.const("g") / (r * lapse) - 1) * R.log1p(lapse * h / layers[0][1])
    return R.log(sigma(h))


def gagg_farrar(s):
    return s - (1 - s) / Real("7.55")


def anywhere(n, k, signs=(1.0,)):
    """n rows of k numbers of any size: a product on the way to the result may leave the f64s where the result does not."""
    r = random.Random(f"pavan anywhere {k}")
    return [tuple(r.choice(signs) * 10.0 ** r.uniform(-300, 300) for _ in range(k)) for _ in range(n)]


def held(*xs):
    """Skip where one of these is past the finite numbers: the function refuses the row."""
    if any(math.isinf(float(x)) for x in xs):
        raise Skip


def answered(make, exact):
    """The rows of `make` that `exact` answers: not those that the function refuses."""
    def only(name):
        out = []
        for row in make(name):
            try:
                exact(*map(Real, row))
            except Skip:
                continue
            out.append(row)
        return out
    return only


@spec(70, reaching(rows(300, usual, heights, pick(0.7, 1.0, flat(0.0, 1.5)),
               edges=[(50000, 10000, 0.7), (1e300, 5000, 1500), (1e300, 30000, 175), (1e-300, 30000, -175)]
               + [(1, h, n) for h in (-1e6, -500, 0, 1e-9, 5000, 11000, 11000.000000000002, 30000) for n in (-3, 0, 1e-9, 1, 60)]
               + [(1, h, n) for h in (2e5, 1e6, 3.8e6, 3.9e6, 4e6, 5e6, 1e7) for n in (0, 0.1, 0.5, 0.7, 1)]
               + [(1, 1e-300, 1e308), (1, 1e-303, 1e308), (1, 1e-305, 1e308), (1, 1e-310, 1e308), (1, 5000, 1e308), (0, 5000, -1e308),
                  (0, -5000, 1e308), (1, 1e9, 0), (1, 1e9, 1e-6)]),
                   200, either, any_height, signed(logs(1e-3, 1e4))))
def jet_thrust_at_altitude(t, h, n):
    return times_exp(t, n * ln_sigma(h))


@spec(71, rows(100, usual, usual))
def jet_fuel_flow(c, t):
    return c * t


@spec(72, reaching(rows(100, usual, usual, usual), 200, either, any_f64, any_f64))
def jet_specific_range(v, c, t):
    return v / (c * t)


@spec(73, reaching(rows(400, usual, pick(flat(0.0, 17000.0), heights), edges=[(119000, 3048), (119000, 0), (0, -1e80)]),
                   100, any_f64, lambda r: -10.0 ** r.uniform(3.7, 140.0)))
def piston_power_at_altitude(p, h):
    ratio = gagg_farrar(sigma(h))
    return p * ratio if ratio > 0 else Real(0)


@spec(74, reaching(rows(100, signed(usual), usual, usual, edges=[(50, 0, 1e300), (50, 1e-200, 0)]), 200, either, either, any_f64))
def advance_ratio(v, n, d):
    return v / (n * d) if n != 0 and d != 0 else Real(0)


@spec(75, reaching(rows(300, pick(flat(0.0, 2.0), logs(1e-15, 10.0)), flat(0.5, 1.0), flat(3.0, 7.0),
                        edges=[(1e-200, 1e300, 1e-200), (400, 1e-300, -3), (400, 0, -3), (1e300, 0.8, 1e300)]),
                   200, any_f64, either, either))
def propeller_efficiency(j, eta, k):
    x = -k * j
    return -eta * R.expm1(x) if x < 1e6 else times_exp(-eta, x)


@spec(76, reaching(rows(100, usual, flat(0.0, 1.0), usual, edges=anywhere(100, 3)), 100, any_f64, any_f64, any_f64))
def propeller_thrust(p, eta, v):
    return eta * p / v


def ideal_thrust(p, v, a, rho):
    """T with P = T (V + v_i), T = 2ρA v_i (V + v_i): the root in v_i. It is at most w = (P/(2ρA))^⅓, so between
    w³/(V + w)² and four times that."""
    if v < 0:
        v = Real(0)
    cube = p / (2 * rho * a)
    least = cube / (v + power(cube, Real(1) / 3)) ** 2
    vi = solve(lambda u: u * (v + u) ** 2 - cube, least * Real("0.999"), least * Real("4.001"))
    return p / (v + vi)


@spec(77, rows(260, usual, pick(flat(0.0, 100.0), logs(1e-6, 1e6), 0.0), logs(1e-3, 1e3), logs(1e-4, 1e2),
               edges=[(119000, 0, 2.835, 1.225), (119000, 60, 2.835, 1.225), (119000, -5, 2.835, 1.225), (150000, 1.5e103, 3.14, 1.225),
                      (1e-200, 0, 1e150, 1.225), (1e230, 0, 1e-100, 1), (1e-20, 0, 1e-160, 1e-160), (1e-300, 1e-120, 1, 1),
                      (1e-320, 0, 1e-3, 1e3)] + anywhere(100, 4)))
def ideal_propeller_thrust(p, v, a, rho):
    return ideal_thrust(p, v, a, rho)


def froude(t, v, a, rho):
    return 2 / (1 + R.sqrt(1 + t / (rho * v * v / 2 * a)))


@spec(78, rows(300, usual, usual, usual, usual,
               edges=[(0, 1e-170, 1, 1), (1, 1e-170, 1, 1), (1e10, 1e-170, 1e300, 1e-300), (1e308, 1e155, 1, 1), (1e300, 1e-5, 1, 1),
                      (1e-300, 1e5, 1e10, 3e-308), (0, 60, 2.835, 1.225)] + anywhere(100, 4)))
def froude_efficiency_at_density(t, v, a, rho):
    return froude(t, v, a, rho)


@spec(79, rows(200, usual, usual, usual, edges=[(0, 1e-170, 1), (1, 1e-170, 1)]))
def froude_efficiency(t, v, a):
    return froude(t, v, a, S.const("sea_level_density"))


@spec(80, rows(200, usual, logs(1e-9, 1e-3), heights, edges=[(50000, 2e-5, h) for h in (1e6, 3.9e6, 4e6, 5e6)]
               + [(1e-200, 1e200, 5e6), (1e-320, 1e100, 2e4), (6e-239, 9e205, 4.4e6), (1e-300, 0, 1e6)]
               + [(1e-150, 1e-5, -10.0 ** k) for k in range(5, 130, 3)] + [(1e-300, 1e-300, -1e150)]))
def compute_thrust_jet(t, c, h):
    out = t * power(sigma(h), Real("0.7"))
    held(out, c * out)
    return [out, c * out, Real(1)]


ceiling = near(16903.0, 1e-3, 2e3)                          # σ = 1/8.55, where the engine's power ends


@spec(81, reaching(rows(300, logs(1e3, 1e7), flat(0.5, 1.0), flat(0.5, 6.0),
                        pick(flat(0.0, 150.0), logs(1e-6, 1e3), 0.0),
               pick(flat(0.0, 16000.0), 0.0), edges=[(119000, 0.8, 1.9, 60, 0), (119000, 0.8, 1.9, 0, 0), (119000, 0.8, 1.9, 60, 3048),
                                                     (30000, 0.8, 1.9, 0, 0), (30000, 0.8, 1.9, 1e-6, 0), (30000, 0.8, 1.9, 1e-300, 0),
                                                     (48500, 0.75, 1.83, 0, 3000), (250, 0.85, 3.4, 0, 0), (150000, 0.85, 2, 2.5e-323, 0),
                                                     (150000, 0.85, 2, 1.5e103, 0), (150000, 1, 2, 30000, 0), (150000, 1, 2, 1e6, 0),
                                                     (1000, 0.8, 1e-160, 0, 0), (1000, 0.8, 1e-170, 60, 0), (1e306, 1, 1e62, 0, 0),
                                                     (1e-140, 0.8, 1e-140, 1e-140, 0), (1e-150, 0.85, 1e-150, 1e-120, 0),
                                                     (1e-300, 0.8, 1e-50, 4e-65, 0), (1e-300, 0.8, 1e-300, 1e30, 0),
                                                     (1e-100, 0.8, 1.2e-162, 4.4e74, 0), (1e25, 0.8, 1e305, 1e308, 0),
                                                     (1e25, 0.8, 7.19e304, 3e306, 0), (1e25, 0.8, 1e305, 1e306, 0),
                                                     (1e-250, 0.8, 1e-223, 1e60, 0), (1e300, 1e-200, 1e-10, 0, 0),
                                                     (1e-300, 0.8, 1, 1e10, -1e80), (1e-300, 0.8, 1e-150, 1e-10, -1e80),
                                                     (1e-300, 0.8, 1e-60, 0, -1e90), (1e-300, 0.8, 1e200, 0, -1e90),
                                                     (0.002, 0.85, 0.045, 1, -4.5e77),
                                                     (1.4e-322, 1, 8.45776e-318, 1958705.1428917386,
                                                      16192.086976378388),
                                                     (3.4896e-320, 0.5000000000000001, 2.7833087794994263e-50, 0,
                                                      16603.36509425196),
                                                     (7.46214745088123e-309, 0.9825581146776923, 72.59180635115716,
                                                      5.512365453473421e-05, 16911.418006048993)]
               + [(p, 0.5 + 0.005 * i, d, v, 0) for i, (p, d, v) in enumerate(anywhere(100, 3))]),
                   200, pick(any_f64, logs(5e-324, 1e-300)), flat(0.01, 1.0), any_f64, pick(0.0, any_f64, any_f64),
                   pick(ceiling, any_height)))
def compute_thrust_propeller(p, eta_max, d, v, h):
    power_here = p * gagg_farrar(sigma(h))
    if power_here <= 0:
        return [Real(0)] * 3
    eta = -eta_max * R.expm1(-5 * v / (Real(2500) / 60 * d))        # 1 − e^x would lose x below 2^−400
    ideal = ideal_thrust(power_here, v, R.pi() / 4 * d * d, density(h))
    t = eta * power_here / v if v > 0 else eta_max * 300 * power_here / (2500 * d)
    if t >= ideal:
        t, eta = ideal, ideal * v / power_here
    held(t, power_here)
    return [t, Real("8.5e-8") * power_here, eta]


# ── stability ───────────────────────────────────────────────────────────────────────────────────────────────────────

@spec(90, reaching(rows(200, signed(usual), signed(usual), flat(0.0, 1.0), edges=[(0.8, 1.5e308, 1.7e308)]), 100, either, either, either))
def neutral_point(cla, cma, x):
    return x - cma / cla


@spec(91, rows(200, signed(usual), signed(usual), flat(0.0, 1.0)))
def longitudinal_stability(cla, cma, x):
    return [x - cma / cla, -cma / cla, cma, cla]


@spec(92, reaching(rows(400, flat(3.0, 7.0), flat(0.2, 0.3), flat(0.1, 0.5), flat(0.0, 1.5), flat(2.0, 6.0), flat(0.8, 1.0),
                        flat(0.0, 0.9), edges=[(5.0, 0.25, 0.3, 0.6, 4.0, 0.9, 0.4),
                                               (1e-20, -1.7e308, 1.7e308, 1e200, 1e200, 1e-300, 0),
                                               (-5.6707220637159765e-56, -1.6014514896709553e-245,
                                                -9.844784026312487e57, -2.3537e-319, -1.2629585016115281e293,
                                                -0.0003457435645850691, 3.945518440302936e115),
                                               (1.174184808552878e-306, -2.6145196549820436e-93, -5.012366661300097e147,
                                                -3.571601177368499e-182, -3.2319454861199344e-215,
                                                -2.0494756400295708e80, -5.732704714451496e305)]),
                   200, *[either] * 7))
def cm_alpha(aw, xw, xc, vh, at, eta, de):
    return aw * (xc - xw) - eta * vh * at * (1 - de)


def tau(cf):
    """1 − (θ − sin θ)/π, θ = arccos(2 c_f − 1): (δ + sin δ)/π for a c_f up to a half, δ = π − θ = 2 arcsin √c_f, which 1 − … loses."""
    if cf <= 0.5:
        d = 2 * R.asin(R.sqrt(cf))
        return (d + R.sin(d)) / R.pi()
    th = R.acos(2 * cf - 1)
    return 1 - (th - R.sin(th)) / R.pi()


@spec(93, rows(500, pick(flat(0.0, 1.0), logs(1e-30, 1.0), logs(5e-324, 1.0), lambda r: 1.0 - 10.0 ** r.uniform(-15, -1)),
               edges=[(0.5,), (0.25,), (1,)]))
def flap_effectiveness(cf):
    return tau(cf)


@spec(94, reaching(rows(200, flat(2.0, 6.0), flat(0.01, 1.0), flat(0.0, 1.5), flat(0.8, 1.0)),
                   200, either, logs(1e-320, 1.0), any_f64, any_f64))
def elevator_effectiveness(at, cf, vh, eta):
    return -eta * vh * at * tau(cf)


def residual(args, got):
    """C_m of the returned angles: args is (anything, C_m0, C_mα, C_mδ, …). None of angles that are not finite, which are over K."""
    if not (math.isfinite(got[0]) and math.isfinite(got[1])):
        return {}
    _, cm0, cma, cmd = args[:4]
    return {2: cm0 + cma * Real(got[0]) + cmd * Real(got[1])}


@spec(95, answered(rows(300, flat(-0.5, 2.0), flat(-0.2, 0.2), flat(-3.0, 1.0), flat(-3.0, -0.1), flat(3.0, 7.0),
               edges=[(0.5, 0.05, -1.0, -1.5, 5.0),
                      (0.057617349734678136, -0.19019631779447935, -2.278233466724966, -0.5061788683553137, 6.910307872397717),
                      (1.2e308, -1.7e308, 1.6, 1, 1), (1.5e154, -1.5e308, 1.5e154, -1, 1), (1e-200, 0, 1e200, -1, 1e150),
                      (1e-200, 0, 1e-200, 1e-300, 1), (1e-200, 0.05, 1e-200, -1.5, 5), (1e150, 1e-310, 0, -1e-200, 1),
                      (0, 1e-310, 1e300, -1e-200, 1), (1e-300, 1e-320, 1e300, -1, 1)] + anywhere(200, 5, (-1, 1))
               + [(cl, 0, cma, cmd, cla) for cl, cma, cmd, cla in anywhere(100, 4, (-1, 1))]), lambda *a: trim(*a)), after=residual)
def trim(cl, cm0, cma, cmd, cla):
    a = cl / cla
    moment = cm0 + cma * a
    held(a, moment, moment / cmd)
    return [a, -moment / cmd]


@spec(96, answered(rows(300, logs(1e2, 1e7), logs(1.0, 1e3), flat(0.0, 80000.0), logs(1.0, 1e3), flat(-0.2, 0.2), flat(-3.0, 1.0),
               flat(-3.0, -0.1), flat(3.0, 7.0),
               edges=[(10000, 60, 0, 16.2, 0.05, -1.0, -1.5, 5.0), (1e200, 1e100, 0, 1e200, 0.05, -1.0, -1.5, 5.0),
                      (1e-100, 1e50, 0, 1e250, 0, 1e200, -1e-150, 1e-10)]
               + [(w, math.sqrt(v), 0, s, 0, cma, cmd, cla) for w, v, s, cma, cmd, cla in anywhere(200, 6)]), lambda *a: trim_at_speed(*a)),
      after=lambda args, got: residual(args[3:], got))
def trim_at_speed(w, v, h, s, cm0, cma, cmd, cla):
    q = density(h) * v * v / 2
    if density(h) < Real(2) ** -1022 or q < Real(2) ** -1022:       # too small for all of an f64's digits: refused
        raise Skip
    held(q, w / (q * s))
    return trim(w / (q * s), cm0, cma, cmd, cla)


# ── the bridge ──────────────────────────────────────────────────────────────────────────────────────────────────────

@spec(100, reaching(rows(400, *([signed(usual)] * 3), *([logs(1e-3, 1.0)] * 3), *([flat(-1.0, 1.0)] * 3), usual,
                         edges=[(1e308, 1e308, -1e308, 10, 10, 10, 1, 1, 1, 1e-10),
                                (1e-200, 0, 1, 1e-200, 1, 0, 1, 1, 1, 1e300),
                                (-10.021021875091732, -0.01523475303913425, -1.2740693569394462e237,
                                 -1.511656799890871e59, 1.8e-322, -4e-323, -7.4e-323, -2.499330763479817e292,
                                 -2.952332907844305e-74, -222.49742026699147),
                                (5.790940904033803e-307, 0, -2.2250738585072014e-308, 1.8143696183927315e302,
                                 -8.861427972102387e-93, -32.89450698022933, -3.685309105e-314, -8.56713474646e-313,
                                 8.470329472543003e-22, -1.0789769835701791e303)]),
                    200, *[either] * 3, *[any_f64] * 3, *[either] * 3, any_f64))
def cp_to_lift_per_span(a, b, c, la, lb, lc, na, nb, nc, q):
    return -(a * la * na + b * lb * nb + c * lc * nc) * q


@spec(101, reaching(rows(100, signed(usual), usual, usual, usual), 200, either, any_f64, any_f64, any_f64))
def flow_to_reynolds(v, rho, length, mu):
    return rho * abs(v) * length / mu


any_size = logs(1e-300, 1e300)


def sunk(r):
    """(V, ρ, c, I, L) of an ordinary power, on the way to which ρV, ρVM or VL is under the normal f64s."""
    while True:
        low, power, v, m = r.uniform(-323, -308), r.uniform(-60, 60), r.uniform(-250, 250), r.uniform(-60, 60)
        if r.random() < 0.67:
            rho = low - v - r.choice((0, m))
            length = (power - rho - 3 * v - 5 * m) / 2
        else:
            length = low - v
            rho = power - 2 * length - 3 * v - 5 * m
        if all(-307 < x < 307 for x in (v, rho, v - m, length)):
            return 10.0 ** v, 10.0 ** rho, 10.0 ** (v - m), r.uniform(0.01, 1.0), 10.0 ** length


@spec(102, rows(600, signed(pick(flat(1.0, 400.0), wide, any_size)), pick(1.225, wide, any_size),
                pick(340.0, wide, any_size), pick(flat(0.0, 1.0), 2.0), pick(flat(0.1, 10.0), wide, any_size),
                edges=[(100, 1.225, 340.294, 0.05, 1), (1e-70, 1e-70, 340, 1e-5, 1e-9),
                       (9.294283637137404e-131, 2.663954214014831e-194, 3.7556753935903684e-175, 0.5754281280428505,
                        1.5100453451083695e195)]
                + [sunk(random.Random(i)) for i in range(60)]))
def flow_to_aeroacoustic_power_db(v, rho, c, ti, length):
    ti = Real(1) if ti > 1 else ti
    return 10 * R.log10(rho * abs(v) ** 3 * length ** 2 * (abs(v) / c) ** 5 * ti ** 2 / Real("1e-12"))


@spec(103, rows(200, flat(0.0, 2.0),
                edges=[(0.8,), (1.5,), (1.2,), (0.8000000000000002,), (0.8001,), (0.805,), (1.5001,), (1.51,)]))
def mach_to_shock_noise_db(m):
    return Real(0) if m <= Real("0.8") else Real(20) if m >= 1.5 else (m - Real("0.8")) / Real("0.7") * 20


@spec(104, reaching(rows(200, usual, usual, usual, edges=[(1.7e308, -1.7e308, 1e-10)]), 100, either, either, either))
def stagnation_to_heat_flux(t0, tw, h):
    return h * (t0 - tw)


@spec(105, reaching(rows(200, machs, usual, edges=[(1e160, 1e-200), (1e160, 0)]), 100, either, any_f64))
def mach_to_stagnation_temperature(m, t):
    return t * (1 + Real("0.2") * m * m)


@spec(106, reaching(rows(200, usual, usual, usual, usual, signed(usual),
                         edges=[(-9.264272628381055e102, -4.53972551e-315, 170.3764369455327, 4.2919726866507955e129,
                                 -6.239384131407821e-186),
                                (172.00415918815824, 1.9402982076500507e261, 1.7976931348623157e308,
                                 8.115492101050734e-269, 3.6300897364136758e280),
                                (2.225073858507201e-308, -2343486795.307595, 2.6528082667369623e54,
                                 -1.6819982439377305e-18, -1.769633845430362e293)]),
                    200, any_f64, any_f64, any_f64, any_f64, either))
def skin_friction_to_heat_flux(cf, q, v, cp, dt):
    return cf / 2 * (2 * q / v) * cp * dt


# ── the heat of a boundary layer ────────────────────────────────────────────────────────────────────────────────────

kelvins = pick(flat(100.0, 2000.0), logs(0.01, 100.0), any_f64)
ICE = [(273.15,), (288.15,), (216.65,), (5e-324,), (1.7976931348623157e308,), (0,), (-40,)]


def at_ice(t):
    """pavan's convention: a temperature that is not positive is the ice point's."""
    return t if t > 0 else Real("273.15")


def conductivity_sum(t):
    """T + 245.4 · 10^(-12/T): US76 eq. 53's denominator."""
    return t + times_exp(S.const("conductivity_s"), -S.const("conductivity_e") * R.log(Real(10)) / t)


@spec(170, rows(500, kelvins, edges=ICE))
def air_thermal_conductivity(t):
    t = at_ice(t)
    return S.const("conductivity_c") * t * R.sqrt(t) / conductivity_sum(t)


@spec(171, rows(500, kelvins, edges=ICE))
def air_prandtl_number(t):
    t = at_ice(t)
    return S.const("specific_heat_air") * air_dynamic_viscosity(t) / air_thermal_conductivity(t)


prandtls = pick(flat(0.5, 2.0), logs(1e-3, 1e5))
flags = pick(0.0, 1.0)


@spec(172, reaching(rows(400, usual, machs, prandtls, flags,
                         edges=[(1e-200, 1e160, 0.71, 0), (0, 1e160, 0.71, 1), (300, 2, 0, 0), (300, 1e200, -0.7, 1),
                                (1e-200, 1e100, 1e300, 0), (1e-150, 1e160, 5e-324, 1)]),
                    200, any_f64, either, any_f64, flags), whole=(3,))
def recovery_temperature(t, m, pr, turbulent):
    r = Real(0) if pr <= 0 else power(pr, Real(1) / 3) if turbulent != 0 else R.sqrt(pr)
    return t * (1 + r * m * m / 5)


@spec(173, reaching(rows(400, logs(1e-3, 1e2), logs(1e2, 1e9), prandtls, logs(1e-3, 1e3), flags,
                         edges=[(0, 1e5, 0.7, 0.025, 0), (-1, 1e5, 0.7, 0.025, 1), (1, 0, 0.7, 0.025, 1), (1, -1e5, 0.7, 0.025, 0),
                                (1, 1e5, 0, 0.025, 0), (1, 1e5, -0.7, 0.025, 1)]),
                    300, any_f64, any_f64, any_f64, either, flags), whole=(4,))
def plate_heat_transfer_coefficient(x, re, pr, k, turbulent):
    """St Pr^(2/3) = C_f/2, and Nu = St Re Pr."""
    if x <= 0 or re <= 0 or pr <= 0:
        return 0.0
    cf = Real("0.027") / power(re, Real(1) / 7) if turbulent != 0 else 2 * S.blasius()[0] / R.sqrt(re)
    return cf / 2 / power(pr, Real(2) / 3) * re * pr * k / x


# ── NACA four-digit sections ────────────────────────────────────────────────────────────────────────────────────────

def section(m, p, t, x):
    """(y_t, y_c, dy_c/dx) at x: NACA Report 460."""
    yt = 5 * t * (Real("0.2969") * R.sqrt(x) - Real("0.1260") * x - Real("0.3516") * x ** 2 + Real("0.2843") * x ** 3
                  - Real("0.1015") * x ** 4)
    if m == 0 or p == 0:
        return yt, Real(0), Real(0)
    if x < p or p >= 1:                                     # a position of 1 or more: one parabola over the whole chord
        return yt, m / p ** 2 * (2 * p * x - x * x), 2 * m / p ** 2 * (p - x)
    q = (1 - p) ** 2                                        # and 1 - 2p + 2px - x^2 as a product: 400 bits lose the 1 at -1e300
    return yt, m / q * (1 - x) * (1 + x - 2 * p), 2 * m / q * (p - x)


def stations(n):
    def make(name):
        r = random.Random("pavan " + name)
        out = [(d1 / 100, d2 / 10, t / 100, 11.0, float(i)) for d1, d2, t in ((0, 0, 12), (2, 4, 12), (4, 4, 15)) for i in range(11)]
        for _ in range(n):
            count = r.choice((2, 5, 50, 101, 1000, 100000))
            i = r.choice((r.randrange(count), 1, count - 2 if count > 2 else 0))
            out.append((r.choice((0.0, r.randrange(10) / 100)), r.randrange(1, 10) / 10, r.randrange(1, 41) / 100, float(count), float(i)))
        for _ in range(n // 2):                             # no section has such a camber and position, but a caller may give them
            size = r.choice((r.uniform(-307, -3), r.uniform(-1, 3), r.uniform(3, 300), r.uniform(300, 308)))
            m, p = (r.choice((-1.0, 1.0)) * 10.0 ** x for x in (size + r.choice((0.0, r.uniform(-3, 0))), size))
            count = r.choice((2, 5, 50, 1000))
            out.append((m, p, r.randrange(1, 41) / 100, float(count), float(r.choice((r.randrange(count), 1, count - 1)))))
        for _ in range(n // 4):                             # a station a few last places from the camber's position
            count = r.choice((20, 50, 200, 1000))
            i = r.choice((1, 2, r.randrange(1, count // 4), count - 1 - r.randrange(1, count // 4)))
            at = float((1 - R.cos(R.pi() * i / (count - 1))) / 2)
            out.append((r.choice((-1.0, 1.0)) * 10 ** r.uniform(-3, 0), at + r.randrange(-3, 4) * math.ulp(at),
                        r.uniform(0.01, 0.4), float(count), float(i)))
        for _ in range(n // 4):
            count = r.choice((2, 5, 50, 1000))
            out.append((either(r), r.choice((either(r), r.random(), 10 ** r.uniform(-16, 0))), either(r), float(count),
                        float(r.choice((r.randrange(count), 1, count - 1)))))
        out += [(3.580603500253561e-07, 0.9999992094326755, 0.15, 5000.0, 4997.0),
                (9.750607326281583e-06, 0.9999801759086767, 0.18, 500.0, 498.0)]
        for _ in range(n // 4):                             # a camber's position about as far again from the edge as the station
            count = r.choice((20, 50, 200, 500, 1000, 5000, 100000))
            i = count - 1 - r.choice((1, 2, r.randrange(1, count // 3)))
            way = r.choice((2.0, 2.0, r.uniform(1.0, 4.0))) * math.sin(math.pi * (count - 1 - i) / (2 * (count - 1))) ** 2
            way = min(way * r.choice((1.0, 1 + 10 ** r.uniform(-12, -1))), 0.99)
            out.append((r.choice((-1.0, 1.0)) * way * 10 ** r.uniform(-2, 1.5), 1 - way, r.uniform(0.01, 0.4), float(count),
                        float(i)))
        return out
    return make


@spec(110, stations(400), whole=(3, 4))
def naca_surface(m, p, t, n, i):
    x = (1 - R.cos(R.pi() * i / (n - 1))) / 2
    yt, yc, slope = section(m, p, t, x)
    c = 1 / R.sqrt(1 + slope * slope)
    s = slope * c
    return [x - yt * s, yc + yt * c, x + yt * s, yc - yt * c]


# ── the panel method ────────────────────────────────────────────────────────────────────────────────────────────────

def gauss(a, b):
    """x with A x = b, by elimination with partial pivoting; `a` and `b` are used up."""
    n = len(b)
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(float(a[i][k])))
        a[k], a[p], b[k], b[p] = a[p], a[k], b[p], b[k]
        top = a[k]
        for i in range(k + 1, n):
            row = a[i]
            f = row[k] / top[k]
            for j in range(k + 1, n):
                row[j] = row[j] - f * top[j]
            b[i] = b[i] - f * b[k]
    x = [None] * n
    for k in reversed(range(n)):
        s = b[k]
        for j in range(k + 1, n):
            s = s - a[k][j] * x[j]
        x[k] = s / a[k][k]
    return x


def surface(t, m, n, side, blunt=0.0):
    """A section's points on one side, as f64s: its thickness and camber fractions, and what `blunt` adds to half its base."""
    out = []
    for i in range(n):
        x, u = (math.sin(math.pi * k / (2 * (n - 1))) ** 2 for k in (i, n - 1 - i))
        y = 5 * t * (0.2969 * math.sqrt(x) - x * (0.126 + x * (0.3516 - x * (0.2843 - 0.1015 * x)))) + blunt * x
        out.append((x, side * y + 4 * m * x * u))
    return out


def polygons(cases):
    """(upper points, lower points, α, x, y, …): sections of a few points, their coordinates rounded; then thin ones,
    of up to 26 points a side; bodies with a base; sections with points that are one another's, or a rounding away; thin
    ones all but along the stream, some of them turned with it; ones whose trailing edge is cut at a slant, shorter and
    longer than the sides there; four of other sizes; and blunt bodies whose last sides are short, down to where the
    base has all it may, two whose base is a rounding off SHORT_GAP of them, and one whose last side is next to nothing.
    Then blunt ones whose two last sides differ, two of them by a rounding off EVEN_SIDES; bodies whose tail is thinner
    than the trailing edge just before it; and ones whose gap runs back over a last side, by a rounding of it and more.
    None that crosses itself when it is closed."""
    def make(name):
        r = random.Random("pavan " + name)
        out = []
        for case in range(cases):
            nu = nl = r.choice((3, 4, 5, 6, 7)) if case else 11
            if case % 5 == 4:
                nl = nu + 1
            t, m = r.uniform(0.04, 0.3), r.choice((0.0, r.uniform(0.0, 0.06)))
            pts = []
            for n, side in ((nu, 1), (nl, -1)):
                for i in range(n):
                    x = (1 - math.cos(math.pi * i / (n - 1))) / 2
                    y = side * 5 * t * (0.2969 * math.sqrt(x) - x * (0.126 + x * (0.3516 - x * (0.2843 - 0.1015 * x))))
                    y += m * 4 * x * (1 - x)
                    if 0 < i < n - 1 and case % 3 == 2:
                        x += r.uniform(-0.01, 0.01)
                    pts += [x, y]
            out.append((float(nu), float(nl), r.choice((0.0, r.uniform(-0.3, 0.3), 0.08726646259971647)), *pts))

        def put(up, low, alpha=0.08726646259971647):
            if not crosses(closed(sides(up, low))):
                out.append((float(len(up)), float(len(low)), alpha, *(x for point in up + low for x in point)))

        def both(t, m, n, blunt=0.0):
            return surface(t, m, n, 1, blunt), surface(t, m, n, -1, blunt)

        for t, m, n in ((0.01, 0.0, 9), (0.001, 0.0, 9), (0.01, 0.02, 17), (0.001, 0.0, 17), (0.01, 0.0, 26), (0.001, 0.02, 26)):
            put(*both(t, m, n))
        for _ in range(cases // 2):
            put(*both(10 ** r.uniform(-8, -1.4), r.choice((0.0, r.uniform(-0.06, 0.06))), r.choice((3, 4, 5, 9))), r.uniform(-3.2, 3.2))
        for _ in range(cases // 3):
            put(*both(10 ** r.uniform(-3, -0.6), 0.0, r.choice((3, 4, 5, 9)), 10 ** r.uniform(-3, -0.5)), r.uniform(-0.3, 0.3))
        for tail, middle in ((0, 0), (1, 0), (-1, 1), (2, 2), (1000, 3)):
            up, low = both(0.12, 0.0, 9)
            x, y = up[-1]
            up.append((x, y + tail * math.ulp(y)))
            low.insert(4, (low[4][0] - middle * math.ulp(0.25), low[4][1]))
            put(up, low)
        for k in range(cases // 3):
            up, low = both(10 ** r.uniform(-4, -2), 0.0, r.choice((5, 9)))
            turns = (0, 0, 0, 1, 2, 1000001)[k % 6]
            for _ in range(turns % 4):
                up, low = [(-y, x) for x, y in up], [(-y, x) for x, y in low]
            put(up, low, turns * math.pi / 2 + r.choice((-1, 1)) * 10 ** r.uniform(-8, -3))
        for _ in range(cases // 2):
            up, low = both(10 ** r.uniform(-2.5, -0.6), r.uniform(-0.05, 0.05), r.choice((3, 5, 7)))
            turn, half = r.uniform(-1.3, 1.3), (1 - up[-2][0]) * 10 ** r.uniform(-2.0, 1.0) / 2
            up[-1], low[-1] = ((1 + side * half * math.sin(turn), side * half * math.cos(turn)) for side in (1, -1))
            put(up, low, r.uniform(-0.3, 0.3))
        for size in (1e-119, 1e-20, 1e20, 1e119):
            put(*([(size * x, size * y) for x, y in side] for side in both(0.12, 0.02, 7)))
        near = [(0.125 / SHORT_GAP * by, 0.25) for by in (1 + 1e-9, 1 - 1e-9)]
        for over, under in ((0.04, 0.04), (0.01, 0.02), (0.003, 0.05), (0.001, 0.0005), (1e-12, 0.03), *near):
            up = [(0.0, 0.0), (0.25, 0.1), (0.625, 0.09), (1 - over, 0.0625), (1.0, 0.0625)]
            low = [(0.0, 0.0), (0.3, -0.07), (1 - under, -0.0625), (1.0, -0.0625)]
            put(up, low)
        up = [(0.0, 0.0), (0.25, 0.125), (0.75, 0.0625), (1.0, 0.0625)]     # a hook of 2^-20 below a base
        put(up, [(x, -y) for x, y in up] + [(1 - 2.0 ** -20, -0.0625 + 0.75 * 2.0 ** -20)])
        even = [0.125 / SHORT_GAP * by for by in (1 + 1e-9, 1 - 1e-9)]
        uneven = [0.01 * EVEN_SIDES * by for by in (1 + 1e-9, 1 - 1e-9)]
        for over, under in ((0.003, 0.003), (0.001, 0.00105), (1e-6, 1e-6), (1e-12, 1e-12), *zip(even, even),
                            *((x, 0.01) for x in uneven), *((0.01, x) for x in uneven)):
            up = [(0.0, 0.0), (0.25, 0.1), (0.625, 0.09), (1 - over, 0.0625), (1.0, 0.0625)]
            low = [(0.0, 0.0), (0.3, -0.07), (1 - under, -0.0625), (1.0, -0.0625)]
            put(up, low)
        for nu, nl, blunt in ((9, 6, 0.05), (6, 9, 0.02), (13, 7, 0.1), (17, 9, 0.01), (9, 17, 0.0)):
            put(surface(0.12, 0.02, nu, 1, blunt), surface(0.12, 0.02, nl, -1, blunt), 0.1)
        for before, part in ((0.02, 0.5), (0.01, 0.85), (0.02, 0.2), (0.005, 0.3), (0.005, 0.2)):       # of the edge
            up = [(0.0, 0.0), (0.25, 0.06), (0.7, 0.03), (1 - before, 0.005 * part), (1.0, 0.005)]
            put(up, [(x, -y) for x, y in up], 0.1)
            put(up, [(x, 0.4 * -y) for x, y in up], -0.05)
        for turn in (-1, 1):
            for beyond in (2.0 ** -52, 2.0 ** -40, 2.0 ** -20, 0.03, 0.06):                             # of 1/8
                up = [(0.0, 0.0), (0.25, 0.12), (0.625, 0.07), (0.875, 0.025), (1.0, 0.0)]
                low = [(0.0, 0.0), (0.4, 0.0), (0.875, 0.0), (1.0 + beyond, 0.0)]
                put(up, low) if turn > 0 else put([(x, -y) for x, y in low], [(x, -y) for x, y in up])
        return out
    return make


def send_section(args):
    nu, nl = int(args[0]), int(args[1])
    pts = args[3:]
    out = [(119, ())] + [(118, (float(k >= nu), pts[2 * k], pts[2 * k + 1])) for k in range(nu + nl)] + [(120, (args[2],))]
    from_row = len(out) - 1
    n = nu + nl - 2
    return out + [(121, (float(k),)) for k in range(0, n, 4)], slice(4 * from_row, 4 * from_row + 4 + n)


KEPT = {}


def kept(make, *args):
    """make(*args), made once for the same Reals, not only equal ones: the spread asks for all but a few of a row's again. What is kept
    holds its Reals, so that no other gets the id of one."""
    key = (make, *map(id, args))
    if key not in KEPT:
        if len(KEPT) > 2000:
            KEPT.clear()
        KEPT[key] = args, make(*args)
    return KEPT[key][1]


class Panel:
    """A side from (x0, y0) to (x1, y1): its ends, its middle, its unit tangent and its length."""

    def __init__(self, x0, y0, x1, y1):
        self.x0, self.y0, self.x1, self.y1 = x0, y0, x1, y1
        self.dx, self.dy = x1 - x0, y1 - y0
        self.s = R.sqrt(self.dx * self.dx + self.dy * self.dy)
        self.x, self.y = (x0 + x1) / 2, (y0 + y1) / 2
        self.tx, self.ty = self.dx / self.s, self.dy / self.s
        self.seen = {}

    def influence(self, other):
        """The (normal, tangential) velocity that a unit source on the panel `other` makes at this one's middle."""
        if other is self:
            return Real(1) / 2, Real(0)
        if other not in self.seen:
            rx, ry = self.x - other.x0, self.y - other.y0
            xi, eta = rx * other.tx + ry * other.ty, rx * other.ty - ry * other.tx
            r1, r2 = xi * xi + eta * eta, (xi - other.s) * (xi - other.s) + eta * eta
            u = R.log(r1 / r2) / 2 / R.tau()
            v = (R.atan2(eta, xi - other.s) - R.atan2(eta, xi)) / R.tau()
            vx, vy = u * other.tx + v * other.ty, u * other.ty - v * other.tx
            self.seen[other] = vx * self.ty - vy * self.tx, vx * self.tx + vy * self.ty
        return self.seen[other]


def sides(up, low):
    """The body's sides, from the trailing edge over the upper surface and back under the lower one. One no longer than 2^-52 of the
    chord is left out, and the next begins where it did."""
    chord = R.hypot(up[-1][0] - up[0][0], up[-1][1] - up[0][1])
    out, a = [], up[-1]
    for b in up[-2::-1] + low[1:]:
        if R.hypot(b[0] - a[0], b[1] - a[1]) > chord / 2 ** 52:
            out.append(kept(Panel, *a, *b))
            a = b
    return out


SHORT_GAP = 2.25                            # a gap under so many times the shorter side beside it comes off the thickness
EVEN_SIDES = 1.11                           # any gap does, where one of the two sides is more than so much longer


def crosses(panels):
    """Whether two of a body's panels that are not neighbours cross: each has the other's ends on its two sides."""
    def left(p, x, y):
        return p.dx * (y - p.y0) - p.dy * (x - p.x0)
    n = len(panels)
    return any(left(p, q.x0, q.y0) * left(p, q.x1, q.y1) < 0 and left(q, p.x0, p.y0) * left(q, p.x1, p.y1) < 0
               for i, p in enumerate(panels) for q in panels[i + 2:n - (i == 0)])


def closed(body):
    """The panels of the body with its trailing edge closed. A gap shorter than SHORT_GAP of the shorter side beside it,
    or between sides that differ by more than EVEN_SIDES: each point goes toward the other surface by half of it times
    (1 - 2s/S)^16, s its way along the body and S the whole, or, where the body then crosses itself, by the power 64,
    256 or 1024, the least with which it does not. Any other: with panels across it, as many as make the ones at its
    corners, spaced by cosine, no longer than that side, but at most the body's number."""
    first, last = body[0], body[-1]
    gx, gy = first.x0 - last.x1, first.y0 - last.y1
    least, most = (first.s, last.s) if first.s < last.s else (last.s, first.s)
    gap = R.hypot(gx, gy)
    if gap >= SHORT_GAP * least and most <= EVEN_SIDES * least:
        m = min(len(body), -int(float(R.floor(-(R.pi() / 2 * R.sqrt(gap / least))))))
        return body + kept(corners, last.x1, last.y1, first.x0, first.y0, m)
    if gap == 0:
        return body
    ways = [Real(0)]
    for p in body:
        ways.append(ways[-1] + p.s)
    left = [1 - 2 * w / ways[-1] for w in ways]
    for power in (16, 64, 256, 1024):
        shares = [w ** power / 2 if w > 0 else -(w ** power) / 2 for w in left]
        out = [Panel(p.x0 - a * gx, p.y0 - a * gy, p.x1 - b * gx, p.y1 - b * gy)
               for p, a, b in zip(body, shares, shares[1:])]
        if not crosses(out):
            break
    return out


def corners(x0, y0, x1, y1, m):
    """The m panels from (x0, y0) to (x1, y1), spaced by cosine."""
    way = [(1 - R.cos(R.pi() * k / m)) / 2 for k in range(m + 1)]
    points = [(x0 + w * (x1 - x0), y0 + w * (y1 - y0)) for w in way]
    return [Panel(*a, *b) for a, b in zip(points, points[1:])]


@spec(120, polygons(36), whole=(0, 1), send=send_section)
def panel_solve(*args):
    """Hess and Smith's system for the polygon with its trailing edge closed: [C_l, C_d, C_m, γ, C_p…], C_p on the
    polygon's own sides. C_l is the circulation's, by Kutta and Joukowski, and C_m that of the sources and vortices, by
    Blasius, less the part of the sources' sum, which is 0 for a closed body; C_d is the pressures'."""
    nu, nl, alpha = int(float(args[0])), int(float(args[1])), args[2]
    pts = [(args[3 + 2 * k], args[4 + 2 * k]) for k in range(nu + nl)]
    body = sides(pts[:nu], pts[nu:])
    n = len(body)
    panels = closed(body)
    if crosses(panels):
        raise Skip                                          # no body: it is refused
    first, last = panels[0], panels[n - 1]
    every = range(len(panels))
    ca, sa = R.cos(alpha), R.sin(alpha)
    rows_ = [[p.influence(q) for q in panels] for p in panels]
    nor, tan = [[c[0] for c in row] for row in rows_], [[c[1] for c in row] for row in rows_]
    add = lambda row: sum(row[1:], row[0])                  # noqa: E731
    swirl = [add(row) for row in nor]
    a = [nor[i] + [-add(tan[i])] for i in every]
    a.append([tan[0][j] + tan[n - 1][j] for j in every] + [swirl[0] + swirl[n - 1]])
    b = [-(ca * p.ty - sa * p.tx) for p in panels]
    b.append(-(ca * (first.tx + last.tx) + sa * (first.ty + last.ty)))
    x = gauss(a, b)
    cp, cd, cm, gamma = [], Real(0), Real(0), x[-1]
    for i, p in enumerate(panels):
        vt = ca * p.tx + sa * p.ty + x[-1] * swirl[i] + add([x[j] * tan[i][j] for j in every])
        c = 1 - vt * vt
        cp.append(c)
        cd = cd + c * (sa * p.dx - ca * p.dy)
        ahead, up = (p.x - Real("0.25")) * ca + p.y * sa, p.y * ca - (p.x - Real("0.25")) * sa
        cm = cm - 2 * p.s * (x[i] * up - gamma * ahead)
    return [-2 * gamma * sum((p.s for p in panels), Real(0)), cd, cm, gamma, *cp[:n]]


# ── the vortex lattice ──────────────────────────────────────────────────────────────────────────────────────────────

CORE = Real("1e-8")                         # biot_savart_segment's; the lattice has none


def minus(a, b):
    return [p - q for p, q in zip(a, b)]


def apart(*lengths):
    """How many powers of 2 are between the least and the greatest of them, each a number or a product, the tuple of its factors."""
    ways = [x if isinstance(x, tuple) else (x,) for x in lengths]
    ways = [sum(math.frexp(float(x) or 5e-324)[1] for x in way) for way in ways if all(x != 0 for x in way)] or [0]
    return max(ways) - min(ways)


def extents(span, root, tip, sweep, dihedral, twist):
    """The lengths of a wing whose differences make its panels: along the span and the chord, and up."""
    back, up, turn = R.tan(sweep), R.tan(dihedral), R.tan(twist)
    return span, (span, back), (span, up), root, tip, (root, turn), (tip, turn)


def room(*lengths):
    """As many bits as the lengths' differences and their products take to be exact, and 400 more."""
    return R.at(400 + 512 * ((apart(*lengths) + 60) // 256 + 1))


def segment(r1, r2, r0, core=0):
    """4π times Biot and Savart's velocity at p for the segment a→b: r₁ × r₂/|r₁ × r₂|² r₀·(r₁/|r₁| − r₂/|r₂|), r₁ = p − a, r₂ = p − b
    and r₀ = b − a."""
    c = R.cross(r1, r2)
    cc, s1, s2 = R.dot(c, c), R.dot(r1, r1), R.dot(r2, r2)
    if cc <= core * R.dot(r0, r0) * (s1 if s1 < s2 else s2):
        return [Real(0)] * 3
    l1, l2 = R.sqrt(s1), R.sqrt(s2)
    f = R.dot(r0, [u / l1 - v / l2 for u, v in zip(r1, r2)]) / cc
    return [f * x for x in c]


def leg(r):
    """4π times the velocity at r from the end of a vortex along +x to infinity: û × r/|û × r|² (1 + û·r/|r|)."""
    x, y, z = r
    h = y * y + z * z
    f = (1 + x / R.sqrt(x * x + h)) / h
    return [Real(0), -z * f, y * f]


def triangles(name):
    """(p, a, b): points and segments of ordinary sizes, of any other size, with coordinates that have nothing in common, with the point
    or an end far away, with points that lie together, and beside the segment, on both sides of the core's edge."""
    r = random.Random("pavan " + name)
    draw = signed(logs(1e-2, 1e2))
    wide, most = pick(0.0, signed(logs(1e-12, 1e12))), pick(0.0, signed(logs(1e-150, 1e150)), signed(logs(1e-3, 1e3)))
    out = [(0, 1, 0, -1, 0, 0, 1, 0, 0), (0, 1e-3, 0, -1, 0, 0, 1, 0, 0),
           (0.015537008135228595, 54.89295777803408, 0.012499883289005309, 0.020271646037540645, -3.3361630253106167,
            -0.011048793310564875, -13.301621088198198, 0.340518396757982, 13.499172745905861)]
    out += [tuple(draw(r) for _ in range(9)) for _ in range(800)] + [tuple(wide(r) for _ in range(9)) for _ in range(800)]
    out += [tuple(most(r) for _ in range(9)) for _ in range(300)]
    for size in (1e-150, 1e-100, 1e-78, 1e-60, 1e-52, 1e52, 1e60, 1e78, 1e100, 1e150):
        out += [tuple(size * x for x in (0.5, 0.1, 0, 0, 0, 0, 1, 0, 0)), tuple(size * draw(r) for _ in range(9))]
    for x in (1e77, 3.3e102, 1e150, 1.6e154, 1e155, 1e160, 1e162, 1e300):
        out += [(0.5, 1, 0.2, 0, -1, 0, x, 1, 0), (-0.5, 0.7, 0.2, 0, 0, 0, x, 0, 0), (x, 1, 0.2, 0, -1, 0, 0.3, 1, 0)]
    for _ in range(300):
        near, far = 10 ** r.uniform(-150, 20), 10 ** r.uniform(0, 300)
        at = [[near * r.uniform(-1, 1) for _ in range(3)] for _ in range(2)]
        at.append([far * r.choice((r.uniform(-1, 1), 1, 0)) + near * r.uniform(-1, 1) for _ in range(3)])
        r.shuffle(at)
        out.append(sum(at, []))
    for _ in range(300):
        ways = [(pick(0.0, 1.0, signed(logs(1e-40, 1e40)))(r), 10 ** r.uniform(-60, 40)) for _ in range(3)]
        out.append([mid + size * r.choice((0.0, 1.0, r.uniform(-1, 1), signed(logs(1e-20, 1))(r))) for _ in range(3) for mid, size in ways])
    for _ in range(300):
        size, a, b = 10 ** r.uniform(-140, 140), [r.uniform(-1, 1) for _ in range(3)], [r.uniform(-1, 1) for _ in range(3)]
        t = r.choice((r.uniform(-1, 2), 10 ** r.uniform(-8, 0), 1 + 10 ** r.uniform(-8, 0), 10 ** r.uniform(0, 8)))
        off = 10 ** r.uniform(-5, -1) * min(abs(t), abs(1 - t))
        out.append([size * x for x in [p + t * (q - p) + off * r.uniform(-1, 1) for p, q in zip(a, b)] + a + b])
    for size in (either, signed(logs(5e-324, 1e-290)), signed(logs(1e290, 1.7e308))):
        out += [tuple(size(r) for _ in range(9)) for _ in range(150)]
    for _ in range(300):                                    # sides 2^-300 and 2^300 long, parts of them next to nothing
        ways = [2.0 ** r.choice((-300, 300, -299, 299, -301, 301, r.uniform(-320, 320))) for _ in range(3)]
        ways, thin = r.choice((ways, ways[:1] * 3)), r.choice((0.0, 2.0 ** r.uniform(-700, 0)))
        out.append([way * r.uniform(*side) * part for way, side in zip(ways, ((-0.3, 0.3), (-1, 0), (0, 1)))
                    for part in (1.0, 1.0, thin)])
    return [tuple(map(float, row)) for row in out]


@spec(129, triangles)
def biot_savart_segment(px, py, pz, ax, ay, az, bx, by, bz):
    """The parts of the product cancel, and so does what the angle leaves of r₀·(r₁/|r₁| − r₂/|r₂|)."""
    with room(px, py, pz, ax, ay, az, bx, by, bz):
        p, a, b = [px, py, pz], [ax, ay, az], [bx, by, bz]
        return [x / (2 * R.tau()) for x in segment(minus(p, a), minus(p, b), minus(b, a), CORE)]


def wings(name):
    """(b, c_r, c_t, Λ, Γ, twist, strips a half, panels a chord, α, V): pointed, swept, twisted, raised, slender and
    deep ones, three on which one circulation passes through zero, with the angle, with the span and, a slender one,
    with the angle, some twisted by next to nothing, and others drawn."""
    r = random.Random("pavan " + name)
    out = [(8.0, 1.0, 1.0, 0.0, 0.0, 0.0, 4.0, 1.0, 0.08726646259971647, 50.0),
           (10.0, 1.5, 0.7, 0.4, 0.08, -0.05, 6.0, 2.0, 0.1, 30.0),
           (10.0, 1.5, 0.7, 0.4, 0.08, -0.05, 8.0, 8.0, 0.1, 30.0), (3.0, 1.0, 1.0, 0.6, 0.0, 0.0, 3.0, 20.0, 0.1, 30.0),
           (10.0, 1.5, 0.7, 0.4, 0.08, -0.05, 2.0, 16.0, 0.1, 30.0), (3.0, 1.0, 1.0, 0.6, 0.0, 0.0, 1.0, 24.0, 0.1, 30.0),
           (30.0, 3.0, 0.0, 0.6, 0.0, 0.0, 2.0, 4.0, 0.0872, 50.0), (30.0, 3.0, 0.0, 0.6, 0.0, 0.0, 8.0, 4.0, 0.0872, 50.0),
           (46.89004812719533, 2.5557096416207714, 0.0, 0.8830147756903687, 0.0, 0.0, 2.0, 2.0, 0.2616362469701446, 1.0),
           (8.0, 1.0, 1.0, 0.0, 0.0, -0.08726646259971647, 10.0, 2.0, 0.017453292519943295, 1.0),
           (9.0, 5.0, 1.0, 0.7, 0.0, -0.4, 4.0, 6.0, 0.1, 30.0), (8.0, 1.0, 1.0, 0.0, 0.9, 1.4, 4.0, 3.0, -0.7, 30.0),
           (1e-3, 1.0, 1.0, 0.0, 0.0, 0.0, 16.0, 2.0, 1e-3, 1.0), (1e-4, 1.0, 0.5, 0.0, 0.0, 0.0, 2.0, 8.0, 0.1, 1.0),
           (1e6, 1.0, 1.0, 0.5, 0.3, 0.1, 4.0, 2.0, 0.1, 1.0),
           (6e60, 1e60, 1e60, 0.3, 0.1, 0.05, 3.0, 2.0, 0.1, 1.0), (6e-60, 1e-60, 1e-60, 0.3, 0.1, 0.05, 3.0, 2.0, 0.1, 1.0),
           (10.0, 1.0, 1.0, 1.57, 0.0, 0.0, 3.0, 2.0, 1e-160, 1.0),
           (10.0, 1.5, 0.7, 0.4, 0.08, -0.05, 6.0, 2.0, 0.030221809830209154, 1.0),
           (0.13861506483933836, 0.5776373687720614, 0.18751777741273648, 0.17220264667794571, -0.20717107336804613,
            0.11179366742606994, 2.0, 3.0, 0.0, 1.0),
           (4.66115225224509e-05, 1.0, 0.7609704171379323, 0.0, 0.0, 0.037925612728053226, 2.0, 2.0, -0.015122045834699206, 1.0)]
    out += [(9e307, 1.5e307, 1e307, 0.3, 0.1, 0.05, 3.0, 2.0, 0.1, 1e-300),
            (3e-310, 1e-310, 5e-311, -0.2, 0.1, 0.05, 12.0, 1.0, 0.1, 1e300),
            (10.0, 1.0, 0.5, 0.3, 0.1, 0.0, 3.0, 2.0, 1e-300, 1e300),
            (1e150, 1.0, 0.5, 0.3, 0.1, 0.05, 2.0, 2.0, 0.1, 1.0),
            (1e-30, 1.0, 1.0, 0.0, 0.0, 0.0, 3.0, 1.0, 0.1, 1.0)]
    out += [(8.0, 1.0, 1.0, 0.3, 0.1, 2.0 ** -k, 2.0, 2.0, alpha, 30.0)     # all of the lift is a twist of next to nothing
            for k, alpha in ((300, 0.0), (700, 0.0), (1030, 0.0), (1040, 1e-310), (1000, 2.0 ** -1000), (500, 0.1))]
    out += [(8.0, 1.0, 0.5, 2.0 ** -520, -(2.0 ** -530), -(2.0 ** -900), 3.0, 1.0, 0.0, 30.0),
            (1.0, 1e-90, 1e-90, 0.3, 0.1, 1e-290, 2.0, 2.0, 0.0, 30.0)]
    for case in range(26):
        ns, nc = r.choice(((1, 1), (2, 1), (3, 1), (4, 1), (2, 2), (3, 2), (1, 4), (2, 3), (1, 7)))
        root = 10 ** r.uniform(-1, 1)
        out.append((root * r.uniform(1.0, 20.0), root, root * r.choice((1.0, r.uniform(0.0, 1.2), 0.0)),
                    r.choice((0.0, r.uniform(-0.6, 0.9))), r.choice((0.0, r.uniform(-0.3, 0.3))),
                    r.choice((0.0, r.uniform(-0.1, 0.1))), float(ns), float(nc), r.choice((r.uniform(-0.2, 0.3), 1e-6)),
                    10 ** r.uniform(-1, 3)))
    return out


def send_wing(args):
    ns, nc = int(args[6]), int(args[7])
    n = 2 * ns * nc
    pad = -n % 4
    if pad:                                 # the lists are asked for by fours: the first ends short of its last row
        n += pad
    return ([(130, args)] + [(132, (float(k),)) for k in range(0, 2 * ns, 4)] + [(131, (float(k),)) for k in range(0, n, 4)],
            slice(None))


def lattice(span, root, tip, sweep, dihedral, twist, ns, nc):
    """The panels, strip by strip from the left tip, each (its bound vortex's ends, its control point, its normal, its chord), and the
    normal velocities at the left half's control points of the horseshoes of the left half's panels and their mirrors.

    The vortices and the control points are on the sheet without its twist. The corners are on the twisted one, whose section at y is
    turned by the angle twist · y/(b/2): it falls by the tangent of that a metre back. A panel's normal is the product of its diagonals.
    """
    strips = 2 * ns
    half = span / 2
    inner = half / (1 + Real(1) / (2 * strips))
    ts, td = R.tan(sweep), R.tan(dihedral)

    def cut(eta):
        """The leading edge's x, y and z, the chord and the fall."""
        y = eta * inner
        f = abs(y) / half
        return f * half * ts, y, abs(y) * td, root + (tip - root) * f, R.tan(twist * f)

    def point(at, share, twisted):
        x, y, z, chord, fall = at
        return [x + share * chord, y, z - share * chord * fall if twisted else z]

    panels = []
    for i in range(strips):
        left, middle, right = (cut(Real(2 * i + k - strips) / strips) for k in (0, 1, 2))
        for j in range(nc):
            q = [Real(4 * j + k) / (4 * nc) for k in range(5)]
            normal = R.cross(minus(point(left, q[4], True), point(right, q[0], True)),
                             minus(point(right, q[4], True), point(left, q[0], True)))
            size = R.sqrt(R.dot(normal, normal))
            panels.append((point(left, q[1], False), point(right, q[1], False), point(middle, q[3], False),
                           [x / size for x in normal], (left[3] + right[3]) / 2 / nc))
    a = []
    for _, _, p, normal, _ in panels[:ns * nc]:
        row = [None] * (ns * nc)
        for j in range(nc):
            line = panels[j::nc]                            # a strip's right end is the next one's left end
            ends = [minus(p, x[0]) for x in line] + [minus(p, line[-1][1])]
            legs = [R.dot(leg(r), normal) for r in ends]
            v = [R.dot(segment(ends[i], ends[i + 1], minus(x[1], x[0])), normal) - legs[i] + legs[i + 1] for i, x in enumerate(line)]
            for i in range(ns):
                row[i * nc + j] = (v[i] + v[strips - 1 - i]) / (2 * R.tau())
        a.append(row)
    return panels, a


last_lattice = [None, None]                                 # the last wing's, which the rows' moves of α and V ask for again


@spec(130, wings, whole=(6, 7), send=send_wing)
def vlm_solve(span, root, tip, sweep, dihedral, twist, ns, nc, alpha, v):
    """The lattice of the wing itself: [C_L, C_Di, C_m, e, strips' C_l…, circulations…], None where there is nothing to compare.
    The wing and the stream mirror in y = 0, so each circulation is its mirror's, and the left half's equations are
    enough. A chord far from the span takes more bits."""
    with R.at(400 + 256 * (apart(*extents(span, root, tip, sweep, dihedral, twist)) // 64)):
        ns, nc = int(float(ns)), int(float(nc))
        strips, m = 2 * ns, ns * nc
        wing = [x.text() for x in (span, root, tip, sweep, dihedral, twist)] + [ns, nc]
        if last_lattice[0] != wing:
            last_lattice[:] = wing, lattice(span, root, tip, sweep, dihedral, twist, ns, nc)
        panels, a = last_lattice[1]
        ca, sa = R.cos(alpha), R.sin(alpha)
        g = gauss([row[:] for row in a], [-(ca * p[3][0] + sa * p[3][2]) for p in panels[:m]])
        g += [g[(strips - 1 - j // nc) * nc + j % nc] for j in range(m, 2 * m)]
        area = span * (root + tip) / 2
        mac = Real(2) / 3 * (root * root + root * tip + tip * tip) / (root + tip)
        dy = panels[0][1][1] - panels[0][0][1]
        strip = [sum(g[i * nc:(i + 1) * nc][1:], g[i * nc]) for i in range(strips)]
        cl = sum((s * dy * 2 / area for s in strip), Real(0))
        # The moment about the origin, nose up positive, of each bound vortex's lift, which is normal to the stream.
        cm = sum((-((p[0][0] + p[1][0]) / 2 * ca + (p[0][2] + p[1][2]) / 2 * sa) * s * dy * 2 / area / mac
                  for p, s in zip(panels, g)), Real(0))
        trail = [panels[i * nc][0][1:] for i in range(strips)] + [panels[-nc][1][1:]]
        steps = [strip[0]] + [strip[i] - strip[i - 1] for i in range(1, strips)] + [-strip[-1]]
        cdi = Real(0)
        for i in range(strips):
            (y0, z0), (y1, z1) = trail[i], trail[i + 1]
            w = Real(0)
            for (yj, zj), step in zip(trail, steps):
                ry, rz = (y0 + y1) / 2 - yj, (z0 + z1) / 2 - zj
                w = w - step * (ry * (y1 - y0) + rz * (z1 - z0)) / (2 * R.tau() * (ry * ry + rz * rz))
            cdi = cdi - strip[i] * w * 2 / area
        e = cl * cl / (R.pi() * (span * span / area) * cdi)
        pad4 = lambda x: x + [None] * (-len(x) % 4)             # noqa: E731
        return ([cl, cdi, cm, e] + pad4([2 * s / (nc * panels[i * nc][4]) for i, s in enumerate(strip)])
                + pad4([v * x for x in g]))


# ── what else src/ has numbers from ─────────────────────────────────────────────────────────────────────────────────

@spec(140, rows(200, heights, edges=LEVELS))
def altitude_to_flight_conditions(h):
    t, p = isa(h)
    return [density(h), p, t]


@spec(141, rows(200, signed(usual), signed(usual), edges=[(100, 15), (100, -15), (15, -15), (0, 0)]))
def wind_to_effective_airspeed(ground, headwind):
    return ground + headwind


@spec(142, rows(200, pick(flat(0.0, 1.0), signed(usual)), pick(flat(0.0, 1.0), signed(usual)), edges=[(0.4, 0.25), (0.3, 0.3)]))
def static_margin(np, cg):
    return np - cg


@spec(143, rows(300, pick(flat(0.1, 40.0), usual, signed(wide)), edges=[(7.5,), (23,), (0,), (-1,)]))
def aero_body_lift_curve_slope(ar):
    return helmbold(R.tau(), ar) if ar > 0 else R.tau()


@spec(144, rows(100, pick(near(500000.0, 1e-9, 1e3), logs(1.0, 1e9)),
                edges=[(500000,), (500000.00000000006,), (499999.99999999994,), (0,), (-1e6,)]), whole=(0,))
def is_turbulent(re):
    return Real(1 if re > 500000 else 0)


@spec(145, reaching(rows(300, usual, usual, pick(usual, 0.0), lambda r: r.randrange(1, 65),
                         lambda r: r.randrange(1, 33),
                         edges=[(10, 2, 1, 0, 4), (10, 2, 1, 4, -1), (10, 0, 0, 1, 1), (-10, 2, 1, 1, 1),
                                (10, 2, 1, 2 ** 62, 1), (10, 2, 1, 2 ** 40, 2 ** 40), (10, 2, 1, 2 ** 30, 2 ** 31),
                                (1e-10, 1.7e308, 1.7e308, 1, 1)]),
                    300, any_f64, any_f64, any_f64, lambda r: 2, lambda r: 2), whole=(3, 4))
def wing_planform(span, root, tip, ns, nc):
    """[reference area, aspect ratio, panels]."""
    area = span * (root + tip) / 2
    count = 2 * int(float(ns)) * int(float(nc)) if ns > 0 and nc > 0 else 0
    return [area, span * span / area if area > 0 else Real(0), Real(min(count, 2 ** 63 - 1))]


@spec(146, reaching(rows(300, signed(usual), pick(logs(1e-12, 1e3), signed(usual)), pick(flat(0.1, 40.0), usual),
                         edges=[(0.5, 0.01, 8), (0.5, 0, 8), (0.5, 0.01, 0), (0.5, 0.01, -1), (0, 0.01, 8)]),
                    300, either, either, any_f64))
def vlm_oswald_efficiency(cl, cdi, ar):
    return Real(1) if cdi == 0 or ar <= 0 else cl * cl / (R.pi() * ar * cdi)


def lattices(name):
    r = random.Random("pavan " + name)
    out = [(10.0, 1.5, 0.7, 0.4, 0.08, -0.05, 6.0, 2.0, k) for k in range(24)]
    out += [(9.0, 8.0, 0.0, 0.0, 0.0, -0.5, 21, 5, k) for k in range(12)]
    out += [(3.0, 12.0, 12.0, 0.0, 0.0, 0.8, 37, 4, k) for k in range(270, 282)]
    out += [(span, 1.0, 0.5, 0.4, 0.08, -0.05, 6, 2, k) for span in (1.3e308, 1e-307, 1e-320) for k in (0, 11, 13)]
    out += [(1e300, 1.3e308, tip, 0.4, 0.08, -0.05, 6, 2, k) for tip in (0.0, 1.2e308) for k in (0, 11, 13)]
    for _ in range(200):
        ns, nc = r.randrange(1, 40), r.randrange(1, 12)
        root = 10 ** r.uniform(-2, 2)
        out.append((root * 10 ** r.uniform(-1, 2), root, root * r.choice((1.0, r.uniform(0.0, 1.5), 0.0)),
                    r.choice((0.0, r.uniform(-1.4, 1.4))), r.choice((0.0, r.uniform(-1.4, 1.4))), r.choice((0.0, r.uniform(-1.0, 1.0))),
                    ns, nc, r.randrange(2 * ns * nc)))
    for case in range(300):                                 # of any size, and of any shape
        ns, nc = r.randrange(1, 20), r.randrange(1, 8)
        span, root, tip = any_f64(r), any_f64(r), r.choice((0.0, any_f64(r)))
        if case % 3 == 0:
            root, tip = span * r.uniform(0.05, 1.0), span * r.choice((0.0, r.uniform(0.0, 1.2)))
        out.append((span, root, tip, *(r.choice((0.0, r.uniform(-most, most))) for most in (1.4, 1.4, 1.0)), ns, nc,
                    r.randrange(2 * ns * nc)))
    out += [(10.0, 1e-20, 1e-20, 0.3, 0.1, 1e-290, 6, 2, 1), (10.0, 1e-100, 1e-100, 0.3, 0.1, 1e-230, 6, 2, 1),
            (9.573023555690813, 5.8087943191880755e-87, 5.8087943191880755e-87, 1.5707961697095494, 1.69e-80, -8.814e-280, 16, 2, 1)]

    def turn(most):                                         # an angle of any size, or one next to a right one
        return r.choice((0.0, r.uniform(-most, most), r.choice((-1, 1)) * 2.0 ** -r.uniform(0, 1074), 2.0 ** -r.uniform(0, 60),
                         r.choice((-1, 1)) * (math.pi / 2 - 10 ** r.uniform(-15, -1))))
    for _ in range(200):                                    # turned by next to nothing, and next to no chord in the span
        ns, nc = r.randrange(1, 20), r.randrange(1, 8)
        span = 10 ** r.uniform(-2, 2)
        root = span * 10 ** r.choice((r.uniform(-3, 1), r.uniform(-300, 0)))
        out.append((span, root, root * r.choice((0.0, 1.0, r.uniform(0.0, 1.2))), turn(1.4), turn(1.4),
                    r.choice((-1, 1)) * r.choice((2.0 ** -r.uniform(0, 1074), 2.0 ** -r.uniform(395, 405))), ns, nc,
                    r.randrange(2 * ns * nc)))
    return [tuple(map(float, x)) for x in out if x[1] > 0 and x[2] < math.inf]


@spec(147, lattices, whole=(6, 7, 8), send=lambda args: ([(147, (*args, float(part))) for part in range(7)], slice(None)))
def vlm_generate_panels(span, root, tip, sweep, dihedral, twist, ns, nc, k):
    """Panel k: its corners from the left front one round, its bound vortex, its control point, its normal, its area, chord and width.
    The corners are on the twisted sheet, which falls by the tangent of the twist a metre back; the vortex and the control point are on
    the sheet without twist."""
    with room(*extents(span, root, tip, sweep, dihedral, twist)):
        strips, nc = 2 * int(float(ns)), int(float(nc))
        i, j = divmod(int(float(k)), nc)
        step = span / (2 * strips + 1)                          # half a strip's width: a quarter is left at each tip

        def chord(at):
            return root + (tip - root) * 2 * abs(at * step) / span

        def point(at, quarters, turned=1):
            y, back = at * step, chord(at) * (4 * j + quarters) / (4 * nc)
            return [abs(y) * R.tan(sweep) + back, y,
                    abs(y) * R.tan(dihedral) - back * R.tan(twist * 2 * abs(y) / span) * turned]
        left, right = Real(2 * i - strips), Real(2 * i + 2 - strips)
        corners = [point(left, 0), point(right, 0), point(right, 4), point(left, 4)]
        normal = R.cross(minus(corners[3], corners[1]), minus(corners[2], corners[0]))
        size = R.sqrt(R.dot(normal, normal))
        return (sum(corners, []) + point(left, 1, 0) + point(right, 1, 0) + point(left + 1, 3, 0)
                + [x / size for x in normal] + [size / 2, (chord(left) + chord(right)) / 2 / nc, 2 * step])


@spec(148, reaching(rows(200, *([pick(flat(-1.0, 1.0), signed(usual))] * 6), pick(0.0, 1.0),
                         edges=[(0, 0, 1, 0.00126, 1, -0.00126, 0), (0, 0, 1, 0.00126, 1, -0.00126, 1),
                                (0, 0, 0, 0, 1, 0, 0), (0, 0, 0, 0, 1, 0, 1),
                                (0, 0, 1e-318, -1e-319, 1e-318, 2e-320, 0), (0, 0, 1e-318, -1e-319, 1e-318, 2e-320, 1),
                                (-1e308, 0, 1e308, 1e307, 1.7e308, -1e308, 0),
                                (-1e308, 0, 1e308, 1e307, 1.7e308, -1e308, 1)]),
                    200, *([either] * 6), pick(0.0, 1.0)),
      whole=(6,), send=lambda args: ([(148, (*args, float(part))) for part in range(3)], slice(None)))
def panels_from_surface(x0, y0, x1, y1, x2, y2, k):
    """Panel k from the end of an upper side to the nose and on along a lower one: [start, end, middle, normal, tangent,
    length]. A side no longer than 2^-52 of the chord, the upper one, is left out."""
    def square(s):
        return (s[2] - s[0]) * (s[2] - s[0]) + (s[3] - s[1]) * (s[3] - s[1])
    least = square((x0, y0, x1, y1)) / Real(2) ** 104
    sides = [s for s in ((x1, y1, x0, y0), (x0, y0, x2, y2)) if square(s) > least]
    if k >= len(sides):
        return [0.0] * 11
    ax, ay, bx, by = sides[int(float(k))]
    s = R.sqrt(square(sides[int(float(k))]))
    tx, ty = (bx - ax) / s, (by - ay) / s
    return [ax, ay, bx, by, (ax + bx) / 2, (ay + by) / 2, ty, -tx, tx, ty, s]


@spec(149, rows(200, *([lambda r: r.randrange(10)] * 4), edges=[(2, 4, 1, 2), (0, 0, 0, 6), (12, 34, 56, 78)]), whole=(0, 1, 2, 3))
def naca_from_digits(a, b, c, d):
    return [a / 100, b / 10, (10 * c + d) / 100]


@spec(150, rows(0, edges=[(0,), (1,), (2,)]), whole=(0,))
def naca_presets(which):
    """The sections 0012, 2412 and 4415."""
    m, p, t = ((0, 0, 12), (2, 4, 12), (4, 4, 15))[int(float(which))]
    return [Real(m) / 100, Real(p) / 10, Real(t) / 100]


def profile_stations(name):
    """Beside the ends of the chord too, where half the sum of the two surfaces is left with their rounding."""
    ends = [(0.02, 0.4, 0.12, n, i) for n in (50, 100, 200, 1000) for i in (1, n - 2)]
    ends += [(0.01, 0.4, 0.18, 200, i) for i in (1, 2, 197, 198)] + [(0.04, 0.4, 0.15, 100, i) for i in (1, 98)]
    return [tuple(map(float, x)) for x in ends + [(0.02, 0.4, 0.12, 1, 0), (0.05, 0.0, 0.12, 9, 4)]] + stations(150)(name)


@spec(111, profile_stations, whole=(3, 4), send=lambda args: ([(111, (*args, 0.0)), (111, (*args, 1.0))], slice(None)))
def airfoil_profile(m, p, t, n, i):
    """[the camber line's x and y, the chord, the points of a line, the upper surface's x and y, the lower one's]."""
    x = (1 - R.cos(R.pi() * i / (n - 1 if n > 1 else 1))) / 2
    yt, yc, slope = section(m, p, t, x)
    c = 1 / R.sqrt(1 + slope * slope)
    s = slope * c
    return [x, yc, Real(1), n, x - yt * s, yc + yt * c, x + yt * s, yc - yt * c]


def plate_stations(name):
    r = random.Random("pavan " + name)
    out = [(1.0, 1e6, 10.0, float(i)) for i in range(10)] + [(1.0, 1e6, 5.0, 2.0), (2.0, 1e5, 0.0, 1.0), (1.0, 0.0, 4.0, 1.0)]
    for _ in range(300):
        n = r.choice((1, 2, 3, 10, 50, 1000, 20000))
        re = r.choice((10 ** r.uniform(0, 12), 10 ** r.uniform(5, 7)))
        out.append((10 ** r.uniform(-3, 2), re, float(n), float(r.randrange(max(n, 2)))))
    # A station and its Reynolds number may be below 2^-1022, and the thickness and the friction not.
    out += [(1e-307, 1e-10, 1e5, 0.0), (1e-307, 1e-20, 1000.0, 0.0), (1.0, 1e-307, 1000.0, 0.0),
            (1e-305, 1e-305, 1e5, 0.0), (160.789, 2.51e-321, 10.0, 0.0), (1e-303, 1e12, 1e5, 0.0)]
    low = logs(5e-324, 1e-300)
    for chord, re in ((any_f64, any_f64), (low, any_f64), (any_f64, low), (low, low)):
        for _ in range(100):
            n = r.choice((1, 2, 10, 1000, 20000))
            out.append((chord(r), re(r), float(n), float(r.choice((0, r.randrange(max(n, 2)))))))
    return out


@spec(152, plate_stations, whole=(2, 3))
def boundary_layer_flat_plate(chord, re, n, i):
    """[the station, the thickness, 1 where laminar, the skin friction]."""
    share = (2 * i + 1) / (2 * (n if n > 2 else Real(2)))
    x, re = share * chord, share * re
    if re <= 0:
        return [x, Real(0), Real(1), Real(0)]
    if re > 500000:
        return [x, turbulent_thickness(x, re), Real(0), skin_friction_turbulent(re)]
    return [x, blasius_thickness(x, re), Real(1), skin_friction_laminar(re)]


def grids(name):
    r = random.Random("pavan " + name)
    draw = signed(usual)
    out = [(0, 5, 0, 0, 1, 3, 4, 0), (-3, 4, 0, 0, 1, 3, 4, 0), (3, 2, -1, -2, 0.5, 3, 4, 6)]            # none, none, and one too far
    for _ in range(150):
        nx, ny = r.randrange(1, 30), r.randrange(1, 30)
        out.append((nx, ny, draw(r), draw(r), usual(r), draw(r), draw(r), r.randrange(nx * ny)))
    return [tuple(map(float, x)) for x in out]


@spec(153, grids, whole=(0, 1, 7), send=lambda args: ([(153, (*args, float(part))) for part in range(3)], slice(None)))
def flow_field_uniform(nx, ny, x, y, spacing, u, v, i):
    """[the velocity and the speed at point i, the greatest speed; the points each way, the origin; the spacing and how many points]."""
    nx, ny = max(0, int(float(nx))), max(0, int(float(ny)))
    speed = R.sqrt(u * u + v * v)
    here = [u, v, speed] if i < nx * ny else [0.0] * 3
    return here + [speed, Real(nx), Real(ny), x, y, spacing, Real(nx * ny), Real(nx * ny)]


def meshes(name):
    """(upper points, lower points, C_l, C_d, x, y, …, c_p, …): any points and any pressures."""
    r = random.Random("pavan " + name)
    draw = signed(usual)
    out = [(1.0, 2.0, 0.5, 0.01, *([0.25] * 6)), (2.0, 2.0, 0.5, 0.01, 0.0, 0.0, 1.0, 0.1, 0.0, 0.0, 1.0, -0.1, -0.5, -0.25)]
    for _ in range(30):
        nu, nl = r.randrange(2, 8), r.randrange(2, 8)
        out.append((float(nu), float(nl), *(draw(r) for _ in range(2 + 2 * (nu + nl) + nu + nl - 2))))
    return out


def send_mesh(args):
    nu, nl = int(args[0]), int(args[1])
    pts, cps = args[4:4 + 2 * (nu + nl)], args[4 + 2 * (nu + nl):]
    fill = ([(119, ())] + [(118, (float(k >= nu), pts[2 * k], pts[2 * k + 1])) for k in range(nu + nl)] + [(118, (2.0, c)) for c in cps])
    n = nu + nl - 2 if nu > 1 and nl > 1 else 0
    parts = 1 + -(-((2 * n + 2 if n else 0) + len(cps)) // 4)
    return fill + [(154, (args[2], args[3], float(k))) for k in range(parts)], slice(4 * len(fill), None)


@spec(154, meshes, whole=range(1000), send=send_mesh)
def panel_mesh_from_solution(*args):
    """[C_l, C_d, the least and the greatest c_p, the polygon's points…, c_p…]."""
    nu, nl = int(float(args[0])), int(float(args[1]))
    pts = [list(args[4 + 2 * k:6 + 2 * k]) for k in range(nu + nl)]
    cps = list(args[4 + 2 * (nu + nl):])
    loop = pts[:nu][::-1] + pts[nu + 1:] if nu > 1 and nl > 1 else []
    return [args[2], args[3], min(cps, default=0.0), max(cps, default=0.0)] + sum(loop, []) + cps


@spec(155, rows(200, logs(1e2, 1e7), logs(1.0, 1e3), flat(0.0, 80000.0), logs(1.0, 1e3), flat(-0.2, 0.2), flat(-3.0, 1.0),
                flat(-3.0, -0.1), flat(3.0, 7.0)))
def trim_at_speed_coefficients(w, v, h, s, cm0, cma, cmd, cla):
    """[C_L, C_D]: the drag is not modelled."""
    return [w / (density(h) * v * v / 2 * s), 0.0]


# ── the loads of a wing ─────────────────────────────────────────────────────────────────────────────────────────────

def load_at(gammas, span, rho, v, y):
    """[∫ ρVΓ dy′, ∫ ρVΓ (y′ − |y|) dy′] outboard of the station y, by each strip's own ends in metres; `gammas` are the strips' from
    the left tip on, the edges b k/(2N + 1) with k even (vlm.cyr). 0 is on the right half."""
    if not (rho > 0 and v > 0 and span > 0 and 2 * abs(y) <= span):
        raise Skip
    n, here = len(gammas), abs(y)
    shear, moment = Real(0), Real(0)
    for i in range(n // 2):
        k = 2 * i
        g = gammas[n // 2 - 1 - i] if y < 0 else gammas[n // 2 + i]
        start, end = span * k / (2 * n + 1), span * (k + 2) / (2 * n + 1)
        if end <= here:
            continue
        a, c = max(start, here) - here, end - here
        shear += rho * v * g * (c - a)
        moment += rho * v * g * (c * c - a * a) / 2
    held(shear, moment)
    return [shear, moment]


def strips_of(args, strips):
    """The strips' circulations, each the sum of its panels'."""
    deep = 6 // strips
    return [sum(args[deep * i + 1:deep * (i + 1)], args[deep * i]) for i in range(strips)]


def span_loads(strips):
    """Rows of six circulations that are alike, of any size, at an end of the f64s or cancel, a span, a density, a speed, and a station anywhere on
    the wing: on the edges of the strips and next to them, at the root and at a tip; and with loads next to an end of the f64s."""
    def make(name):
        r, out = random.Random("pavan " + name), []

        def row():
            kind, b = r.randrange(5), pick(flat(1.0, 80.0), wide)(r)
            size = pick(flat(0.1, 100.0), wide)(r)
            g = [size * r.uniform(-1, 1) for _ in range(6)]
            if kind == 0:
                g = [size * r.uniform(0.9, 1.1) for _ in range(6)]
            elif kind == 1:                                  # each half's cancel, but for what rounding leaves
                g[2], g[3] = -(g[0] + g[1]), -(g[4] + g[5])
            elif kind == 2:
                g = [either(r) for _ in range(6)]
            air, speed = pick(1.225, wide)(r), pick(flat(1.0, 300.0), wide)(r)
            if kind == 3:                                    # their sum may be past the f64s, or they are next to the least of them
                size, air = r.choice(((1.7e308, logs(1e-300, 1e-250)(r)), (1e-322, logs(1e200, 1e300)(r)), (1e-307, 1e300)))
                g = [size * r.uniform(-0.2, 1) for _ in range(6)]
            edge = r.randrange(0, strips + 1, 2) * b / (2 * strips + 1)
            for _ in range(r.randrange(3)):
                edge = math.nextafter(edge, r.choice((0.0, b)))
            if r.random() < 0.5:
                edge *= 1 - logs(1e-15, 0.1)(r)
            y = pick(flat(-0.5, 0.5), flat(-0.5, 0.5), 0.5, 0.0, signed(logs(1e-300, 0.5)))(r) * b
            return (*g, b, air, speed, y if r.random() < 0.6 else r.choice((-edge, edge)))

        while len(out) < 400:
            out.append(row())
        while len(out) < 800:                                # by the density, the speed or both
            x = list(row())
            try:
                w = load_at(strips_of(list(map(Real, x[:6])), strips), *map(Real, x[6:]))[r.randrange(2)]
            except Skip:
                continue
            i = r.choice((7, 8))
            e = r.choice(ENDS) + r.uniform(-4, 4) - (size(w) - math.log2(x[i])) if w != 0 else 5000
            new = sized(e) if -1080 < e < 1024 else None
            if new:
                x[i] = new
                out.append(tuple(x))
        return out
    return make


NO_LIFT = (0, 0, 0, 0, 0, 0, 10, 1.225, 60)
LIFTS = (1.5, 3, 4, -5, 2, 1.25, 10, 1.225, 60)


def edges(strips):
    return [(*NO_LIFT, 1), *((*LIFTS, y) for y in (0, -0.0, 1e-300, -1e-300, 5, -5, 4.8, 10 * strips / (2 * strips + 1)))]


def some_spans(strips):
    make = span_loads(strips)
    return answered(reaching(lambda name: [tuple(map(float, e)) for e in edges(strips)] + make(name), 200,
                             *[either] * 6, any_f64, any_f64, any_f64, either), lambda *a: load_at(strips_of(a[:6], strips), *a[6:]))


@spec(180, some_spans(6))
def vlm_span_load(*args):
    return load_at(strips_of(args[:6], 6), *args[6:])


@spec(181, some_spans(2))
def vlm_span_load_chordwise(*args):
    """The same for strips of three panels."""
    return load_at(strips_of(args[:6], 2), *args[6:])


REFUSED = [(44, 0.5, 1.4, 1), (44, 2, 0.9, 1), (51, 0.5, 0.1, 1.4, 0), (51, 2, 1, 1.4, 0), (54, -0.1, 1.4), (54, 10, 1.4),
           (80, -50000, 1e-5, 0), (80, 50000, -1e-5, 0), (81, 119000, 1.1, 1.9, 60, 0), (81, 119000, 0.8, 0, 60, 0),
           (81, 0, 0.8, 1.9, 60, 0), (95, 0.5, 0.05, -1, 0, 5), (95, 0.5, 0.05, -1, -1.5, 0), (96, 10000, 0, 0, 16.2, 0.05, -1, -1.5, 5),
           (96, 10000, 60, 0, 0, 0.05, -1, -1.5, 5), (96, 10000, 60, 0, 16.2, 0.05, -1, 0, 5), (130, 0, 1, 1, 0, 0, 0, 1, 1, 0.1, 50),
           (130, 8, 1, 1, 0, 2, 0, 1, 1, 0.1, 50)]


@spec(156, rows(0, edges=REFUSED), whole=range(11), send=lambda args: ([(int(args[0]), args[1:])], slice(None)))
def refusals(*args):
    """Arguments that a function refuses, behind its number: the program gives a NaN and nothing else, on each target."""
    return [NAN, 0.0, 0.0, 0.0]


# ── the bridge to impetus: the force on a surface of a rigid body (ADR 004) ──────────────────────────────────────────
# Rows of more numbers than the program takes at once: one row keeps the surface, one the body, and the last two give the
# force and the torque.

def turned(q, v):
    """v turned by the quaternion (x, y, z, w) at a length of 1: by b = (x, y, z), ((w² − b²) v + 2 (b·v) b + 2 w b × v)/(w² + b²), with
    the square of each component of b that v's own component meets twice taken out, so that a quarter turn is one to the last bit."""
    *b, w = q
    size = sum((x * x for x in q), Real(0))
    out = []
    for k in range(3):
        i, j = (k + 1) % 3, (k + 2) % 3
        own = (w - b[i]) * (w + b[i]) + (b[k] - b[j]) * (b[k] + b[j])
        out.append((own * v[k] + 2 * ((b[k] * b[i] - w * b[j]) * v[i] + (b[k] * b[j] + w * b[i]) * v[j])) / size)
    return out


def cross3(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def dot3(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def digits_of(surface, body, wind):
    """As many bits as the longest product here takes to be exact, r × (u × (n × u)) of a turned and spinning body, and 400 more."""
    def span(v):
        sizes = [math.frexp(float(x) or 5e-324)[1] for x in v if x != 0] or [0]
        return max(sizes) - min(sizes) + 56
    turn = 2 * span(body[:4]) + 4
    stream = max(span((*wind, *body[4:7])) + turn, span(body[7:10]) + span(surface[7:10]) + turn) + 4
    return 400 + 512 * ((3 * stream + span(surface[4:7]) + span(surface[7:10]) + 2 * turn) // 512 + 1)


def on_a_surface(surface, body, wind, rho):
    with R.at(digits_of(surface, body, wind)):
        return force_and_torque(surface, body, wind, rho)


def force_and_torque(surface, body, wind, rho):
    """The force and the torque by the text of ADR 004: û, sin α = û · n, C_L = C_Lα sin α cos α and its induced
    drag. The lift's direction n − (û · n) û is û × (n × û), which holds where cos α is under the last of the bits here."""
    s, cd0, ar, e, *more = surface
    n, arm = turned(body[:4], more[:3]), turned(body[:4], more[3:])
    size = R.sqrt(dot3(n, n))
    n = [x / size for x in n] if size > 0 else n
    u = [a - b - c for a, b, c in zip(wind, body[4:7], cross3(body[7:10], arm))]
    speed = R.sqrt(dot3(u, u))
    if speed == 0:
        return [Real(0)] * 3, [Real(0)] * 3
    u = [x / speed for x in u]
    sine = dot3(u, n)
    up = cross3(u, cross3(n, u))                             # its length is cos α
    slope = helmbold(R.tau(), ar) if ar > 0 else R.tau()
    cl2 = slope * slope * sine * sine * dot3(up, up)
    cd = cd0 + cl2 / (R.pi() * e * ar) if ar > 0 and e > 0 else cd0
    q = rho * speed * speed / 2
    force = [q * s * (cd * a + slope * sine * b) for a, b in zip(u, up)]
    return force, cross3(arm, force)


def answer_of(given):
    """The answers of a row, whose surface, body, wind and density `given` makes: the force in the first row's slots, then the torque."""
    def exact(*args):
        force, torque = on_a_surface(*given(*args))
        return force + [0.0] + torque
    return exact


def unit(r, n):
    v = [r.gauss(0, 1) for _ in range(n)]
    size = math.sqrt(sum(x * x for x in v))
    return [x / size for x in v]


def by_f64s(f, *args):
    return [float(x) for x in f(*([Real(x) for x in v] for v in args))]


def over_a_ground(ground, x, y, z, *down):
    """The altitude of a place in a world of this gravity: y is up where there is none."""
    size = R.sqrt(dot3(down, down))
    return ground - dot3((x, y, z), down) / size if size > 0 else ground + y


def physics_rows(n, air):
    """n of each of six kinds; `air(r)` draws what is known of the air but for the wind."""
    def make(name):
        r = random.Random("pavan " + name)
        half = math.sqrt(0.5)

        def vec(size, zeros=0.3):
            return [0.0 if r.random() < zeros else r.uniform(-size, size) for _ in range(3)]

        def rotation():
            return r.choice(([0.0, 0.0, 0.0, 1.0], [0.5, 0.5, 0.5, 0.5], [0.0, half, 0.0, half], [0.6, 0.0, 0.0, 0.8],
                             [1.0, 0.0, 0.0, 0.0], unit(r, 4), unit(r, 4), unit(r, 4), unit(r, 4)))

        def surface():
            faces = r.choice(([0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 0.0], unit(r, 3), unit(r, 3), unit(r, 3)))
            return [10.0 ** r.uniform(-2, 2), r.choice((0.0, r.uniform(0.005, 0.1), 0.47)),
                    r.choice((r.uniform(1, 40), r.uniform(1, 40), 0.0, 0.1)), r.uniform(0.5, 1), *faces, *vec(5.0)]
        out = []
        for _ in range(n):                                   # flight, at any attitude and spin
            out.append((surface(), rotation(), vec(60.0), vec(5.0), vec(20.0)))
        for _ in range(n):                                   # a stream nearly square to the surface, or nearly along it
            s, q, w = surface(), rotation(), vec(5.0, 0.6)
            s[4:7] = unit(r, 3)
            faces, arm = by_f64s(turned, q, s[4:7]), by_f64s(turned, q, s[7:10])
            speed, off = r.uniform(1, 80) * r.choice((-1, 1)), 10.0 ** r.uniform(-17, -1)
            way = [a + off * b for a, b in zip(faces, unit(r, 3))]
            if r.random() < 0.5:
                way = [a + off * b for a, b in zip(by_f64s(cross3, faces, unit(r, 3)), faces)]
            out.append((s, q, [-speed * a - b for a, b in zip(way, by_f64s(cross3, w, arm))], w, [0.0] * 3))
        for _ in range(n):                                   # a surface that moves nearly as the air does
            s, q, w, wind = surface(), rotation(), vec(5.0), vec(20.0)
            arm, off = by_f64s(turned, q, s[7:10]), 10.0 ** r.uniform(-16, 0)
            out.append((s, q, [a - b + off * c for a, b, c in zip(wind, by_f64s(cross3, w, arm), unit(r, 3))], w, wind))
        for _ in range(n):                                   # numbers of any size, and directions of any length
            s, q, w, wind = surface(), rotation(), vec(5.0), vec(20.0)
            v, a, b, c, d, e = vec(60.0, 0.1), *(10.0 ** r.uniform(-k, k) for k in (100, 100, 60, 60, 60))
            s[0] = 10.0 ** r.uniform(-100, 100)
            s[4:7], q = [a * x for x in s[4:7]], [b * x for x in q]
            s[7:10], w = [c * x for x in s[7:10]], [d / c * x for x in w]
            out.append((s, q, [d * x for x in v], w, [r.choice((d, e)) * x for x in wind]))
        out = [(*row, air(r)) for row in out]
        while len(out) < 5 * n:                              # a force near an end of the f64s, by an area of any size
            s, q, v, size, known = surface(), rotation(), vec(1.0, 0.1), 10.0 ** r.uniform(-140, 140), air(r)
            rho = known[0] if len(known) == 1 else float(density(over_a_ground(*map(Real, known))))
            area = r.choice((r.uniform(-323, -290), r.uniform(-323, 300), r.uniform(290, 305))) - 2 * math.log10(size)
            if any(v) and rho > 1e-300 and -300 < area - math.log10(rho) < 300:
                area -= math.log10(rho)
                s[0] = 10.0 ** area
                out.append((s, q, [size * x for x in v], [size * x for x in vec(0.1)], [0.0] * 3, known))

        def apart(k):                                        # each number of a size of its own
            return [r.choice((0.0, 1.0, -1.0, *(r.choice((-1, 1)) * 10.0 ** r.uniform(-k, k) for _ in range(5)))) for _ in range(3)]
        while len(out) < 6 * n:
            s = [10.0 ** r.uniform(-300, 300), r.choice((0.0, 10.0 ** r.uniform(-300, 300), 0.02)), r.choice((8.0, 10.0 ** r.uniform(-300, 300))),
                 r.choice((0.9, 10.0 ** r.uniform(-300, 300))), *apart(300), *apart(100)]
            q = r.choice((rotation(), [*apart(300), r.choice((0.0, 1.0, 10.0 ** r.uniform(-300, 300)))]))
            row = (s, q, *r.choice(((apart(300), [0.0] * 3, [0.0] * 3), (apart(150), apart(100), apart(150)))), air(r))
            if any(q) and any((*row[2], *row[4])):
                known = [Real(x) for x in row[5]]
                rho = known[0] if len(known) == 1 else density(over_a_ground(*known))
                force, torque = on_a_surface(*([Real(x) for x in v] for v in (s, (*q, *row[2], *row[3]), row[4])), rho)
                if all(abs(x) < Real(2) ** 1023 for x in (*force, *torque)):       # else refused, past the f64s
                    out.append(row)
        return [tuple(float(x) for x in (*s, *q, *v, *w, *wind, *known)) for s, q, v, w, wind, known in out]
    return make


@spec(190, rows(200, *[signed(pick(0.0, flat(0.0, 1.0), usual))] * 3,
                edges=[(0, 0, 0), (0, 3, 4), (1e308, 1e308, -1e308), (5e-324, 0, 0), (1e-310, 2e-310, 1e-300), (0, -7, 0)]))
def surface_new(x, y, z):
    size = R.sqrt(x * x + y * y + z * z)
    return [a / size if size > 0 else a for a in (x, y, z)]


def send_physics(number):
    return lambda args: ([(191, args[:10]), (192, args[10:20]), (number, args[20:] + (0.0,)), (number, args[20:] + (1.0,))],
                         slice(8, 16))


def in_the_air(*x):
    return x[:10], x[10:20], x[20:23], x[23]


def over_the_ground(*x):
    return x[:10], x[10:20], x[20:23], density(over_a_ground(*x[23:]))


def places(r):
    down = r.choice(([0.0, -9.81, 0.0], [0.0, -9.81, 0.0], [0.0, 0.0, -9.80665], [0.0, 0.0, 0.0], [9.81 * x for x in unit(r, 3)]))
    size = r.choice((100.0, 3000.0, 3000.0, 60000.0, 6e6))
    return [r.choice((0.0, 0.0, r.uniform(-500, 3000), r.uniform(0, 80000))), *(r.uniform(-size, size) for _ in range(3)), *down]


def one_density(r):
    return [r.choice((1.225, 1.225, r.uniform(0.001, 1.5), 10.0 ** r.uniform(-60, 60)))]


@spec(193, physics_rows(300, one_density), send=send_physics(193))
def physics_force(*x):
    return answer_of(in_the_air)(*x)


@spec(194, physics_rows(150, places), send=send_physics(194))
def physics_force_in_standard_air(*x):
    return answer_of(over_the_ground)(*x)


# ── the air as it is: a density in the place of an altitude ─────────────────────────────────────────────────────────

BASES = [layer[4] for layer in S.layers()]                      # the densities (kg/m³) that the layers start with
densities = pick(logs(1e-6, 2.0), flat(0.3, 1.5), *(near(float(rho), 1e-15 * float(rho), 0.1 * float(rho)) for rho in BASES))


@spec(160, rows(900, pick(densities, densities, logs(1.0, 1000.0), logs(1e-60, 1e10), any_f64),
                edges=[(float(rho),) for rho in BASES] + [(math.nextafter(float(rho), to),) for rho in BASES for to in (0, 9)]
                + [(1.293,), (1.146,), (200,), (math.nextafter(200, 201),), (5e-324,), (2.2250738585072014e-308,), (1.7e308,)]))
def density_altitude(rho):
    """ρ/ρ_b = (T/T_b)^(−g/(R L) − 1) in a gradient layer and e^(−g (h − h_b)/(R T_b)) in an isothermal one, for h."""
    layer = S.layers()[0]
    for other in S.layers()[1:]:
        if rho < other[4]:
            layer = other
    h0, t0, lapse, _, rho0 = layer
    g, r = S.const("g"), S.const("gas_constant_air")
    if lapse == 0:
        return h0 + r * t0 / g * R.log(rho0 / rho)
    return h0 + t0 / lapse * (power(rho0 / rho, 1 / (g / (r * lapse) + 1)) - 1)


@spec(161, reaching(rows(400, usual, densities, angles, usual, flat(0.005, 0.1), flat(1.0, 40.0), flat(0.5, 1.0),
                         edges=[(60, 1.146, 0.05, 16.2, 0.027, 7.5, 0.8), (60, 1.225, 0, 16.2, 0.027, 7.5, 0.8),
                                (1e160, 1e-315, 0.05, 1, 0.027, 7.5, 0.8), (1e-100, 1e300, 0.1, 1, 0.027, 7.5, 0.8),
                                (60, 0, 0.05, 16.2, 0.027, 7.5, 0.8), (1e200, 1, 0.05, 1e-200, 0.027, 7.5, 0.8),
                                (60, 1.146, 0.05, 16.2, 0.027, 1e-320, 1e-10)]),
                    400, any_f64, any_f64, either, any_f64, pick(0.0, any_f64), any_f64, any_f64))
def aero_body_compute_forces_in_air(v, rho, a, s, cd0, ar, e):
    q = rho * v * v / 2
    cl = helmbold(R.tau(), ar) * R.sin(a)
    return [q * s * cl, q * s * (cd0 + cl * cl / (R.pi() * e * ar))]


@spec(162, answered(rows(400, logs(1e2, 1e7), logs(1.0, 1e3), densities, logs(1.0, 1e3), flat(-0.2, 0.2), flat(-3.0, 1.0),
                         flat(-3.0, -0.1), flat(3.0, 7.0),
                         edges=[(10000, 60, 1.146, 16.2, 0.05, -1.0, -1.5, 5.0), (1e200, 1e100, 1, 1e200, 0.05, -1.0, -1.5, 5.0),
                                (1e-100, 1e50, 1, 1e250, 0, 1e200, -1e-150, 1e-10), (1e4, 1e160, 3e-308, 1, 0.05, -1.0, -1.5, 5.0),
                                (1e4, 1.5, 2.3e-308, 1e300, 0.05, -1.0, -1.5, 5.0)]
                         + [(w, math.sqrt(v), rho, s, 0, cma, cmd, cla) for w, v, rho, s, cma, cmd, cla in anywhere(300, 7)]),
                    lambda *a: trim_at_speed_in_air(*a)),
      after=lambda args, got: residual(args[3:], got))
def trim_at_speed_in_air(w, v, rho, s, cm0, cma, cmd, cla):
    q = rho * v * v / 2
    if rho < Real(2) ** -1022 or q < Real(2) ** -1022:              # refused, as by trim_at_speed
        raise Skip
    held(q, w / (q * s))
    return trim(w / (q * s), cm0, cma, cmd, cla)


@spec(163, rows(200, logs(1e2, 1e7), logs(1.0, 1e3), densities, logs(1.0, 1e3), flat(-0.2, 0.2), flat(-3.0, 1.0), flat(-3.0, -0.1),
                flat(3.0, 7.0)))
def trim_in_air_coefficients(w, v, rho, s, cm0, cma, cmd, cla):
    """[C_L, C_D]: the drag is not modelled."""
    return [w / (rho * v * v / 2 * s), 0.0]


@spec(164, rows(0, edges=[(10000, 0, 1.2, 16.2, 0.05, -1, -1.5, 5), (10000, 60, 1.2, 0, 0.05, -1, -1.5, 5),
                          (10000, 60, 0, 16.2, 0.05, -1, -1.5, 5), (10000, 60, -1.2, 16.2, 0.05, -1, -1.5, 5),
                          (10000, 60, 1e-310, 16.2, 0.05, -1, -1.5, 5), (10000, 1e200, 1.2, 16.2, 0.05, -1, -1.5, 5),
                          (10000, 60, 1.2, 16.2, 0.05, -1, 0, 5), (10000, 60, 1.2, 16.2, 0.05, -1, -1.5, 0)]),
      whole=range(8), send=lambda args: ([(162, args)], slice(None)))
def refusals_in_air(*args):
    """Trims in air that are refused: a NaN and nothing else."""
    return [NAN, 0.0, 0.0, 0.0]


# ── the public functions ────────────────────────────────────────────────────────────────────────────────────────────

# The functions of a spec that is not named after its one function.
ANSWERS = {
    "naca_surface": "naca_surface_coordinates",
    "naca_presets": "naca0012 naca2412 naca4415",
    "airfoil_profile": "airfoil_profile_from_naca",
    "wind_chill_outside": "wind_chill",
    "wing_planform": "wing_reference_area wing_aspect_ratio wing_total_panels",
    "compute_thrust_jet": "compute_thrust",
    "compute_thrust_propeller": "compute_thrust",
    "longitudinal_stability": "longitudinal_stability_new",
    "trim_at_speed_coefficients": "trim_at_speed",
    "physics_force": "physics_force physics_air_uniform",
    "physics_force_in_standard_air": "physics_force physics_air_standard",
    "vlm_span_load_chordwise": "vlm_span_load",
    "refusals": "",                                          # no function's values: each has its own spec for those
    "trim_in_air_coefficients": "trim_at_speed_in_air",
    "refusals_in_air": "",
}

# The specs whose function refuses a result that is past the f64s, where the others give an infinity.
REFUSE_PAST = ("mach_from_area_ratio",)

# The records with a pavan_*_to_json and a pavan_*_from_json.
RECORDS = ("naca aero_force wind_field aero_body propulsion thrust_result longitudinal_stability control_surface trim_solution panel "
           "wing panel_solution vlm_solution panel_mesh airfoil_profile flow_field boundary_layer vortex_filament vortex_set "
           "airfoil_cfd_config cfd_snapshot bl_mesh_params span_load surface physics_air")

# The public functions that have no spec, and why: {name: reason}. truth.py stops at one that is neither here nor answered.
NO_SPEC = {f"pavan_{name}": why for why, names in (
    ("ADR 002: no exact solution to compare the CFD with; tests/cfd.tcyr holds it to published "
     "solutions and to what it must satisfy",
     "airfoil_cfd_new airfoil_cfd_drop airfoil_cfd_config_default_for airfoil_cfd_snapshot airfoil_cfd_step airfoil_cfd_run "
     "airfoil_cfd_pressure_field airfoil_cfd_velocity_field airfoil_cfd_surface_cell_count airfoil_cfd_grid_size "
     "airfoil_cfd_init_from_panel"),
    ("text, which tests/records.tcyr and tests/cfd.tcyr hold to serde_json's",
     " ".join(f"{name}_{way}_json" for name in RECORDS.split() for way in ("to", "from"))),
    ("the same solution as the solver of one angle, bit for bit: tests/solvers.tcyr", "panel_solve_multi vlm_solve_multi"),
    ("copies its arguments into a record",
     "naca_new aero_body_new propulsion_jet propulsion_propeller wing_tapered wing_rectangular control_surface_new"),
    ("the numbers of a typical aircraft, which nothing derives: tests/flow.tcyr", "aero_body_light_aircraft aero_body_glider"),
    ("compares with 0", "naca_is_symmetric"),
    ("an address, not a number", "point_at panel_at panel_solution_at vlm_panel_at vlm_solution_at vortex_filament_at"),
    ("hands physics_force's answers to impetus, and moves its world: tests/physics.tcyr holds what it does to numbers",
     "physics_apply physics_step"),
    ("memory",
     "buf_init buf_drop buf_add_f64 buf_add_point panel_solution_init panel_solution_drop panel_solutions_drop "
     "vlm_solution_init vlm_solution_drop "
     "vlm_solutions_drop panel_mesh_init panel_mesh_drop airfoil_profile_init airfoil_profile_drop flow_field_init flow_field_drop "
     "boundary_layer_init boundary_layer_drop vortex_set_init vortex_set_drop vortex_set_add"),
    ("errors and messages", "error_init error_drop error_set error_name error_display log_init"),
) for name in names.split()}
