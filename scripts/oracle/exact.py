"""The exact value of every function pavan computes, on Reals, from the formula its source prints (ADR 002), and the rows to try it
on. Nothing here is rearranged for rounding's sake: at 400 bits the printed form is accurate as it stands.

A Spec has the id tests/truth.cyr knows the function by, its rows, and `exact(*args)`: a Real or a list of them, in the order of the
program's outputs. An `exact` that raises Skip has no answer to compare with there: a refusal, or a row on a decision's edge.
"""
import math
import random

import real as R
import sources as S
from real import Real


class Skip(Exception):
    pass


class Spec:
    def __init__(self, ident, name, exact, rows, whole=(), after=None, send=None):
        self.ident, self.name, self.exact, self.rows, self.whole, self.after = ident, name, exact, rows, whole, after
        self.send = send or (lambda args: ([(ident, args)], slice(None)))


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


def near(x, lo=1e-15, hi=0.1):
    off = signed(logs(lo, hi))
    return lambda r: x + off(r)


wide = logs(1e-60, 1e60)
usual = logs(1e-6, 1e6)
gammas = pick(1.4, 1.4, 1.4, 5.0 / 3.0, 1.33, 1.0001, flat(1.02, 3.0), 10.0)
machs = pick(flat(0.0, 5.0), near(1.0), logs(1e-6, 1e6))
sup = pick(flat(1.0, 6.0), lambda r: 1.0 + 10.0 ** r.uniform(-14, -1), logs(1.0, 1e6))
sub = pick(flat(0.0, 1.0), lambda r: 1.0 - 10.0 ** r.uniform(-14, -1), logs(1e-6, 1.0))
heights = pick(flat(-2000.0, 95000.0), flat(0.0, 12000.0), logs(1e-6, 1e5), near(11000.0), near(47000.0))
angles = pick(flat(-3.2, 3.2), signed(logs(1e-9, 1.0)), flat(-0.35, 0.35))
LEVELS = [(h,) for h in (0, 1000, 5000, 11000, 15000, 20000, 25000, 32000, 40000, 47000, 50000, 51000, 60000, 71000, 80000, 84852,
                         90000, 200000, -610)]


def power(x, y):
    return R.exp(y * R.log(x))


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


@spec(2, rows(400, heights, edges=LEVELS))
def standard_pressure(h):
    return isa(h)[1]


@spec(3, rows(400, heights, edges=LEVELS))
def standard_density(h):
    return density(h)


@spec(4, rows(200, wide, signed(wide)))
def dynamic_pressure(rho, v):
    return rho * v * v / 2


@spec(5, rows(200, wide, edges=[(288.15,), (216.65,)]))
def speed_of_sound(t):
    return R.sqrt(S.const("gamma") * S.const("gas_constant_air") * t)


@spec(6, rows(200, signed(wide), wide))
def mach_number(v, t):
    return v / speed_of_sound(t)


@spec(7, rows(400, pick(logs(1e-3, 2e5), flat(1.0, 120000.0), near(101325.0), logs(1e-60, 1e10)),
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
        raise Skip
    return r0 * z / (r0 + z)


@spec(9, rows(300, pick(flat(-1e7, 6.3e6), flat(0.0, 1e5), logs(1e-60, 1e6), lambda r: -10.0 ** r.uniform(-60, 60)),
              edges=[(84852,), (11000,)]))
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
    k = a0 / R.pi()
    return a0 * ar / (k + R.sqrt(ar * ar + k * k))


@spec(11, rows(300, pick(math.tau, flat(3.0, 7.0), signed(usual)), pick(flat(0.1, 40.0), usual)))
def finite_wing_lift_slope(a0, ar):
    return helmbold(a0, ar)


@spec(12, rows(300, pick(flat(0.005, 0.1), signed(usual)), signed(usual), usual, pick(flat(0.6, 1.0), usual)))
def drag_coefficient(cd0, cl, ar, e):
    return cd0 + cl * cl / (R.pi() * e * ar)


@spec(13, rows(100, signed(wide), signed(wide)))
def lift_to_drag_ratio(cl, cd):
    return cl / cd


@spec(14, rows(200, wide, wide, usual))
def max_lift_to_drag_ratio(cd0, ar, e):
    return R.sqrt(R.pi() * e * ar / cd0) / 2


@spec(15, rows(200, wide, wide, usual))
def cl_at_max_ld(cd0, ar, e):
    return R.sqrt(R.pi() * e * ar * cd0)


@spec(16, rows(100, signed(wide), wide, signed(wide)))
def lift(q, s, c):
    return q * s * c


@spec(17, rows(100, signed(wide), wide, signed(wide)))
def drag(q, s, c):
    return q * s * c


@spec(18, rows(200, wide, signed(wide), wide, wide))
def reynolds_number(rho, v, length, mu):
    return rho * v * length / mu


@spec(19, rows(300, pick(flat(100.0, 2000.0), usual), edges=[(273.15,), (288.15,), (216.65,)]))
def air_dynamic_viscosity(t):
    return S.const("sutherland_beta") * t * R.sqrt(t) / (t + S.const("sutherland_s"))


@spec(20, rows(200, usual, signed(usual), usual, signed(usual), usual, signed(usual), usual))
def compute_aero_force(rho, v, s, cl, cd, cm, c):
    q = rho * v * v / 2
    return [q * s * cl, q * s * cd, q * s * c * cm]


@spec(21, rows(400, signed(usual), signed(usual), angles))
def body_to_wind(cn, ca, a):
    return [cn * R.cos(a) - ca * R.sin(a), cn * R.sin(a) + ca * R.cos(a)]


# ── the boundary layer ──────────────────────────────────────────────────────────────────────────────────────────────

@spec(22, rows(200, usual, wide))
def blasius_thickness(x, re):
    return S.blasius()[1] * x / R.sqrt(re)


@spec(23, rows(200, usual, wide))
def turbulent_thickness(x, re):
    return Real("0.37") * x / power(re, Real(1) / 5)


@spec(24, rows(200, wide))
def skin_friction_laminar(re):
    return 2 * S.blasius()[0] / R.sqrt(re)


@spec(25, rows(200, wide))
def skin_friction_turbulent(re):
    return Real("0.027") / power(re, Real(1) / 7)


@spec(133, rows(300, logs(1e-3, 1e2), logs(1e-2, 1e3), heights, logs(1e-1, 1e2), flat(0.9, 1.5)))
def bl_mesh_params(chord, v, h, y_plus, ratio):
    nu = air_dynamic_viscosity(standard_temperature(h)) / density(h)
    re = v * chord / nu
    turbulent = re > 500000
    thick = turbulent_thickness(chord, re) if turbulent else blasius_thickness(chord, re)
    cf = skin_friction_turbulent(re) if turbulent else skin_friction_laminar(re)
    first = y_plus * nu / (v * R.sqrt(cf / 2))
    ratio = ratio if ratio > Real("1.01") else Real("1.01")
    if first >= thick:
        return [first, Real(10), ratio, thick]
    n = R.log(1 + thick * (ratio - 1) / first) / R.log(ratio)
    if abs(float(n) - round(float(n))) < 1e-6:              # which side of a whole number it is on is anyone's guess
        return [first, None, ratio, thick]
    return [first, Real(max(5, math.ceil(float(n)))), ratio, thick]


# ── wind ────────────────────────────────────────────────────────────────────────────────────────────────────────────

@spec(26, rows(200, usual, angles))
def wind_from_speed_direction(v, d):
    return [v * R.cos(d), v * R.sin(d)]


@spec(27, rows(200, signed(wide), signed(wide), signed(wide), edges=[(3, 4, 0), (1e-200, 1e-200, 0), (1e200, 1e200, 1e200)]))
def wind_speed(x, y, z):
    return R.sqrt(x * x + y * y + z * z)


@spec(28, rows(400, usual, logs(1.0, 1e4), logs(1.0, 1e4), logs(1e-6, 1.0), edges=[(10, 1.0001, 10, 1), (10, 50, 1.0000001, 1)]))
def log_wind_profile(v, z, zr, z0):
    if not (z > z0 and zr > z0):
        raise Skip
    return v * R.log(z / z0) / R.log(zr / z0)


@spec(29, rows(400, usual, usual, usual, pick(0.14, 0.3, flat(-1.0, 2.0))))
def power_law_wind_profile(v, z, zr, a):
    return v * power(z / zr, a)


@spec(30, rows(800, flat(-60.0, 10.0), pick(flat(4.8, 120.0), logs(4.8, 1e6)), edges=[(-10, 20), (0, 0), (15, 30), (10, 4.8)]))
def wind_chill(t, v):
    if t > 10 or v < 4.8:
        return t
    p = power(v, Real("0.16"))
    return Real("13.12") + Real("0.6215") * t - Real("11.37") * p + Real("0.3965") * t * p


@spec(31, rows(400, usual, flat(0.0, 80000.0), angles, usual, flat(0.005, 0.1), flat(1.0, 40.0), flat(0.5, 1.0),
               edges=[(60, 1000, 0.05, 16.2, 0.027, 7.5, 0.8)]))
def aero_body_compute_forces(v, h, a, s, cd0, ar, e):
    q = density(h) * v * v / 2
    cl = helmbold(R.tau(), ar) * R.sin(a)
    return [q * s * cl, q * s * (cd0 + cl * cl / (R.pi() * e * ar))]


# ── compressible flow: NACA Report 1135 ─────────────────────────────────────────────────────────────────────────────

@spec(40, rows(300, machs, gammas, edges=[(0, 1.4), (1, 1.4), (2, 1.4)]))
def isentropic_temperature_ratio(m, g):
    return 1 / (1 + (g - 1) / 2 * m * m)


@spec(41, rows(400, machs, gammas, edges=[(0, 1.4), (1, 1.4), (2, 1.4), (0.5, 1.0)]))
def isentropic_pressure_ratio(m, g):
    if g == 1:
        return R.exp(-m * m / 2)
    return power(1 + (g - 1) / 2 * m * m, -g / (g - 1))


@spec(42, rows(400, machs, gammas, edges=[(0, 1.4), (1, 1.4), (2, 1.4), (0.5, 1.0)]))
def isentropic_density_ratio(m, g):
    if g == 1:
        return R.exp(-m * m / 2)
    return power(1 + (g - 1) / 2 * m * m, -1 / (g - 1))


def area_ratio(m, g):
    return power((2 + (g - 1) * m * m) / (g + 1), (g + 1) / (2 * (g - 1))) / m


@spec(43, rows(500, machs, gammas, edges=[(1, 1.4), (1.5, 1.4), (1e-12, 1.4), (1e-60, 1.4), (-2, 1.4)]))
def isentropic_area_ratio(m, g):
    if m == 0:
        raise Skip
    return area_ratio(m, g)


def solve(f, lo, hi):
    """The root of f in [lo, hi]: f changes sign once there. Halving, then the secant's steps."""
    a, b = Real(lo), Real(hi)
    x = R.bisect(f, a, b, 70)
    step = (abs(x) + Real(2) ** -900) * Real(2) ** -72
    for _ in range(12):
        f0, f1 = f(x), f(x + step)
        if f1 == f0:
            return x
        move = f0 * step / (f1 - f0)
        x = x - move
        if abs(move) <= abs(x) * Real(2) ** -330:
            return x
        step = move
    return x


@spec(44, rows(260, pick(flat(1.0, 10.0), lambda r: 1.0 + 10.0 ** r.uniform(-14, -1), logs(1.0, 1e8), logs(1.0, 1e60)), gammas,
               pick(0.0, 1.0), edges=[(1, 1.4, 1), (1.17616705, 1.4, 1), (1.6875, 1.4, 1), (1.6875, 1.4, 0)]), whole=(2,))
def mach_from_area_ratio(ar, g, supersonic):
    if ar == 1:
        return Real(1)
    if ar < 1:
        raise Skip

    def f(l):
        m2 = R.exp(2 * l)
        return R.log((2 + (g - 1) * m2) / (g + 1)) * (g + 1) / (2 * (g - 1)) - l - R.log(ar)
    # ln M: below, A/A* > (2/(γ+1))^e/M; above, A/A* ≥ (κ M²)^(1/(2κ))/M = κ^(1/2κ) M^(2/(γ−1)).
    if supersonic == 0:
        return R.exp(solve(f, R.log(ar) * -1 - 40, Real(0) - Real(2) ** -80))
    top = (R.log(ar) + (g + 1) / (2 * (g - 1)) * R.log((g + 1) / (g - 1))) * (g - 1) / 2 + 1
    return R.exp(solve(f, Real(2) ** -80, top))


@spec(45, rows(300, sup, gammas, edges=[(1, 1.4), (2, 1.4), (0.5, 1.4)]))
def normal_shock_mach(m, g):
    if m < 1:
        return m
    return R.sqrt((1 + (g - 1) / 2 * m * m) / (g * m * m - (g - 1) / 2))


@spec(46, rows(300, sup, gammas, edges=[(1, 1.4), (2, 1.4), (0.5, 1.4)]))
def normal_shock_pressure_ratio(m, g):
    return Real(1) if m < 1 else 1 + 2 * g * (m * m - 1) / (g + 1)


@spec(47, rows(300, sup, gammas, edges=[(1, 1.4), (2, 1.4), (0.5, 1.4)]))
def normal_shock_temperature_ratio(m, g):
    if m < 1:
        return Real(1)
    w = m * m
    return (2 * g * w - (g - 1)) * ((g - 1) * w + 2) / ((g + 1) ** 2 * w)


@spec(48, rows(300, sup, gammas, edges=[(1, 1.4), (2, 1.4), (0.5, 1.4)]))
def normal_shock_density_ratio(m, g):
    return Real(1) if m < 1 else (g + 1) * m * m / ((g - 1) * m * m + 2)


@spec(49, rows(500, sup, gammas, edges=[(1, 1.4), (2, 1.4), (0.5, 1.4), (1.0000001, 1.4)]))
def normal_shock_total_pressure_ratio(m, g):
    if m < 1:
        return Real(1)
    w = m * m
    return (power((g + 1) * w / ((g - 1) * w + 2), g / (g - 1))
            * power((g + 1) / (2 * g * w - (g - 1)), 1 / (g - 1)))


def w_at_most(m, g):
    """M² sin² β − 1 at the greatest deflection: NACA 1135 eq. 168."""
    w = m * m
    root = R.sqrt((g + 1) * ((g + 1) * w * w + 8 * (g - 1) * w + 16))
    return ((g + 1) * w - 4 + root) / (4 * g) - 1


def tan_deflection(w, m, g):
    """tan δ by eq. 139a, at M² sin² β = 1 + w."""
    s2 = (1 + w) / (m * m)
    if s2 >= 1:
        return Real(0)
    return 2 * R.sqrt((1 - s2) / s2) * w / (2 + m * m * (g + 1 - 2 * s2))


@spec(50, rows(400, pick(flat(1.0, 6.0), lambda r: 1.0 + 10.0 ** r.uniform(-14, -1), logs(1.0, 1e6)), gammas,
               edges=[(1, 1.4), (2, 1.4), (0.5, 1.4), (1e30, 1.4)]))
def max_deflection_angle(m, g):
    if m <= 1:
        return Real(0)
    return R.atan(tan_deflection(w_at_most(m, g), m, g))


def deflections(n):
    def make(name):
        r = random.Random("pavan " + name)
        out = [(2.0, 0.17453292519943295, 1.4, 0.0), (2.0, 0.17453292519943295, 1.4, 1.0), (2.0, 0.0, 1.4, 0.0), (2.0, 0.0, 1.4, 1.0),
               (1.0, 0.0, 1.4, 0.0), (3.0, 1e-12, 1.4, 0.0), (3.0, 1e-12, 1.4, 1.0)]
        for _ in range(n):
            m, g = float(sup(r)), float(gammas(r))
            if m <= 1:
                continue
            most = float(max_deflection_angle(Real(m), Real(g)))
            share = r.choice((r.uniform(0, 1), 10 ** r.uniform(-9, 0), 1 - 10 ** r.uniform(-9, -1)))
            out.append((m, most * share, g, float(r.randrange(2))))
        return out
    return make


@spec(51, deflections(260), whole=(3,))
def oblique_shock_angle(m, th, g, strong):
    if m == 1 and th == 0:
        return R.pi() / 2
    if th == 0:
        return R.pi() / 2 if strong == 1 else R.asin(1 / m)
    top, t = w_at_most(m, g), R.tan(th)
    if tan_deflection(top, m, g) <= t:
        raise Skip

    def f(w):
        return tan_deflection(w, m, g) - t
    if strong == 1:
        # in √(M² cos² β): β = acos of it over M keeps its digits near π/2
        r = solve(lambda c: f(m * m - 1 - c * c), Real(0), R.sqrt(m * m - 1 - top))
        return R.acos(r / m)
    return R.asin(R.sqrt(1 + solve(f, Real(0), top)) / m)


@spec(52, rows(300, flat(1.05, 6.0), flat(0.6, 1.5), flat(0.0, 0.5), gammas))
def oblique_shock_mach(m, b, th, g):
    across = m * R.sin(b)
    if abs(across - 1) < Real(2) ** -40:
        raise Skip
    return normal_shock_mach(across, g) / R.sin(b - th)


def prandtl_meyer(m, g):
    k = (g - 1) / (g + 1)
    x = R.sqrt(m * m - 1)
    return R.atan(R.sqrt(k) * x) / R.sqrt(k) - R.atan(x)


@spec(53, rows(500, sup, gammas, edges=[(1, 1.4), (2, 1.4), (0.5, 1.4), (1e200, 1.4), (1.5, 1.4)]))
def prandtl_meyer_angle(m, g):
    return Real(0) if m <= 1 else prandtl_meyer(m, g)


def expansions(n):
    def make(name):
        r = random.Random("pavan " + name)
        out = [(0.0, 1.4), (0.46041367, 1.4), (1e-12, 1.4)]
        for _ in range(n):
            g = float(gammas(r))
            most = (math.sqrt((g + 1) / (g - 1)) - 1) * math.pi / 2
            share = r.choice((r.uniform(0, 1), 10 ** r.uniform(-15, 0), 1 - 10 ** r.uniform(-9, -1)))
            out.append((most * share, g))
        return out
    return make


@spec(54, expansions(260))
def mach_from_prandtl_meyer(nu, g):
    if nu == 0:
        return Real(1)
    k = R.sqrt((g - 1) / (g + 1))
    most = R.pi() / 2 * (1 / k - 1)
    if nu >= most * (1 - Real(2) ** -50):
        raise Skip
    # in the angle φ = atan(k √(M² − 1)): ν = φ/k − atan(tan φ/k)
    phi = solve(lambda p: p / k - R.atan(R.tan(p) / k) - nu, Real(0), R.pi() / 2 - Real(2) ** -80)
    x = R.tan(phi) / k
    return R.sqrt(1 + x * x)


@spec(55, rows(600, machs, gammas, edges=[(1, 1.4), (2, 1.4), (0.5, 1.4), (1e-6, 1.4), (1.0000001, 1.4)]))
def fanno_parameter(m, g):
    if m == 0:
        raise Skip
    w = m * m
    return (1 - w) / (g * w) + (g + 1) / (2 * g) * R.log((g + 1) * w / (2 + (g - 1) * w))


@spec(56, rows(300, machs, gammas, edges=[(1, 1.4), (2, 1.4), (0, 1.4)]))
def fanno_temperature_ratio(m, g):
    return (g + 1) / (2 + (g - 1) * m * m)


@spec(57, rows(300, machs, gammas, edges=[(1, 1.4), (2, 1.4), (1e-15, 1.4)]))
def fanno_pressure_ratio(m, g):
    if m == 0:
        raise Skip
    return R.sqrt(fanno_temperature_ratio(m, g)) / m


@spec(58, rows(300, machs, gammas, edges=[(1, 1.4), (2, 1.4), (0, 1.4)]))
def rayleigh_temperature_ratio(m, g):
    return ((g + 1) * m / (1 + g * m * m)) ** 2


@spec(59, rows(300, machs, gammas, edges=[(1, 1.4), (2, 1.4), (0, 1.4)]))
def rayleigh_pressure_ratio(m, g):
    return (g + 1) / (1 + g * m * m)


@spec(60, rows(400, machs, gammas, edges=[(1, 1.4), (2, 1.4), (0, 1.4), (-2, 1.4)]))
def rayleigh_total_temperature_ratio(m, g):
    w = m * m
    return 2 * (g + 1) * w * (1 + (g - 1) / 2 * w) / (1 + g * w) ** 2


# ── propulsion ──────────────────────────────────────────────────────────────────────────────────────────────────────

def sigma(h):
    return density(h) / density(Real(0))


def gagg_ferrar(s):
    return s - (1 - s) / Real("7.55")


@spec(70, rows(300, usual, heights, pick(0.7, 1.0, flat(0.0, 1.5))))
def jet_thrust_at_altitude(t, h, n):
    return t * power(sigma(h), n)


@spec(71, rows(100, usual, usual))
def jet_fuel_flow(c, t):
    return c * t


@spec(72, rows(100, usual, usual, usual))
def jet_specific_range(v, c, t):
    return v / (c * t)


@spec(73, rows(400, usual, pick(flat(0.0, 17000.0), heights), edges=[(119000, 3048), (119000, 0)]))
def piston_power_at_altitude(p, h):
    ratio = gagg_ferrar(sigma(h))
    return p * ratio if ratio > 0 else Real(0)


@spec(74, rows(100, signed(usual), usual, usual))
def advance_ratio(v, n, d):
    return v / (n * d)


@spec(75, rows(300, pick(flat(0.0, 2.0), logs(1e-15, 10.0)), flat(0.5, 1.0), flat(3.0, 7.0)))
def propeller_efficiency(j, eta, k):
    return eta * (1 - R.exp(-k * j))


@spec(76, rows(100, usual, flat(0.0, 1.0), usual))
def propeller_thrust(p, eta, v):
    return eta * p / v


def ideal_thrust(p, v, a, rho):
    """T with P = T (V + v_i), T = 2ρA v_i (V + v_i): the root in v_i."""
    if v < 0:
        v = Real(0)
    top = power(p / (2 * rho * a), Real(1) / 3) * 2 + Real(2) ** -900
    vi = solve(lambda u: 2 * rho * a * u * (v + u) ** 2 - p, Real(0), top)
    return p / (v + vi)


@spec(77, rows(260, usual, pick(flat(0.0, 100.0), logs(1e-6, 1e6), 0.0), logs(1e-3, 1e3), logs(1e-4, 1e2),
               edges=[(119000, 0, 2.835, 1.225), (119000, 60, 2.835, 1.225), (119000, -5, 2.835, 1.225)]))
def ideal_propeller_thrust(p, v, a, rho):
    return ideal_thrust(p, v, a, rho)


def froude(t, v, a, rho):
    return 2 / (1 + R.sqrt(1 + t / (rho * v * v / 2 * a)))


@spec(78, rows(300, usual, usual, usual, usual))
def froude_efficiency_at_density(t, v, a, rho):
    return froude(t, v, a, rho)


@spec(79, rows(200, usual, usual, usual))
def froude_efficiency(t, v, a):
    return froude(t, v, a, S.const("sea_level_density"))


@spec(80, rows(200, usual, logs(1e-9, 1e-3), heights))
def compute_thrust_jet(t, c, h):
    out = t * power(sigma(h), Real("0.7"))
    return [out, c * out, Real(1)]


@spec(81, rows(300, logs(1e3, 1e7), flat(0.5, 1.0), flat(0.5, 6.0), pick(flat(0.0, 150.0), logs(1e-6, 1e3), 0.0),
               pick(flat(0.0, 16000.0), 0.0), edges=[(119000, 0.8, 1.9, 60, 0), (119000, 0.8, 1.9, 0, 0), (119000, 0.8, 1.9, 60, 3048)]))
def compute_thrust_propeller(p, eta_max, d, v, h):
    power_here = p * gagg_ferrar(sigma(h))
    if power_here <= 0:
        return [Real(0)] * 3
    eta = eta_max * (1 - R.exp(-5 * v / (Real(2500) / 60 * d)))
    ideal = ideal_thrust(power_here, v, R.pi() / 4 * d * d, density(h))
    t = eta * power_here / v if v > 0 else ideal
    if t >= ideal:
        t, eta = ideal, ideal * v / power_here
    return [t, Real("8.5e-8") * power_here, eta]


# ── stability ───────────────────────────────────────────────────────────────────────────────────────────────────────

@spec(90, rows(200, signed(usual), signed(usual), flat(0.0, 1.0)))
def neutral_point(cla, cma, x):
    return x - cma / cla


@spec(91, rows(200, signed(usual), signed(usual), flat(0.0, 1.0)))
def longitudinal_stability(cla, cma, x):
    return [x - cma / cla, -cma / cla]


@spec(92, rows(400, flat(3.0, 7.0), flat(0.2, 0.3), flat(0.1, 0.5), flat(0.0, 1.5), flat(2.0, 6.0), flat(0.8, 1.0), flat(0.0, 0.9),
               edges=[(5.0, 0.25, 0.3, 0.6, 4.0, 0.9, 0.4)]))
def cm_alpha(aw, xw, xc, vh, at, eta, de):
    return aw * (xc - xw) - eta * vh * at * (1 - de)


def tau(cf):
    th = R.acos(2 * cf - 1)
    return 1 - (th - R.sin(th)) / R.pi()


@spec(93, rows(400, pick(flat(0.0, 1.0), logs(1e-30, 1.0), lambda r: 1.0 - 10.0 ** r.uniform(-15, -1)), edges=[(0.5,), (0.25,), (1,)]))
def flap_effectiveness(cf):
    return tau(cf)


@spec(94, rows(200, flat(2.0, 6.0), flat(0.01, 1.0), flat(0.0, 1.5), flat(0.8, 1.0)))
def elevator_effectiveness(at, cf, vh, eta):
    return -eta * vh * at * tau(cf)


def residual(args, got):
    """C_m of the returned angles."""
    _, cm0, cma, cmd = args[:4]
    return {2: cm0 + cma * Real(got[0]) + cmd * Real(got[1])}


@spec(95, rows(300, flat(-0.5, 2.0), flat(-0.2, 0.2), flat(-3.0, 1.0), flat(-3.0, -0.1), flat(3.0, 7.0),
               edges=[(0.5, 0.05, -1.0, -1.5, 5.0)]), after=residual)
def trim(cl, cm0, cma, cmd, cla):
    a = cl / cla
    return [a, -(cm0 + cma * a) / cmd]


@spec(96, rows(300, logs(1e2, 1e7), logs(1.0, 1e3), flat(0.0, 80000.0), logs(1.0, 1e3), flat(-0.2, 0.2), flat(-3.0, 1.0),
               flat(-3.0, -0.1), flat(3.0, 7.0), edges=[(10000, 60, 0, 16.2, 0.05, -1.0, -1.5, 5.0)]))
def trim_at_speed(w, v, h, s, cm0, cma, cmd, cla):
    return trim(w / (density(h) * v * v / 2 * s), cm0, cma, cmd, cla)


# ── the bridge ──────────────────────────────────────────────────────────────────────────────────────────────────────

@spec(100, rows(400, *([signed(usual)] * 3), *([logs(1e-3, 1.0)] * 3), *([flat(-1.0, 1.0)] * 3), usual))
def cp_to_lift_per_span(a, b, c, la, lb, lc, na, nb, nc, q):
    return -(a * la * na + b * lb * nb + c * lc * nc) * q


@spec(101, rows(100, signed(usual), usual, usual, usual))
def flow_to_reynolds(v, rho, length, mu):
    return rho * abs(v) * length / mu


@spec(102, rows(400, signed(pick(flat(1.0, 400.0), wide)), pick(1.225, wide), pick(340.0, wide), pick(flat(0.0, 1.0), 2.0),
                pick(flat(0.1, 10.0), wide), edges=[(100, 1.225, 340.294, 0.05, 1), (1e-70, 1e-70, 340, 1e-5, 1e-9)]))
def flow_to_aeroacoustic_power_db(v, rho, c, ti, length):
    ti = Real(1) if ti > 1 else ti
    return 10 * R.log10(rho * abs(v) ** 3 * length ** 2 * (abs(v) / c) ** 5 * ti ** 2 / Real("1e-12"))


@spec(103, rows(200, flat(0.0, 2.0), edges=[(0.8,), (1.5,), (1.2,)]))
def mach_to_shock_noise_db(m):
    return Real(0) if m <= Real("0.8") else Real(20) if m >= 1.5 else (m - Real("0.8")) / Real("0.7") * 20


@spec(104, rows(200, usual, usual, usual))
def stagnation_to_heat_flux(t0, tw, h):
    return h * (t0 - tw)


@spec(105, rows(200, machs, usual))
def mach_to_stagnation_temperature(m, t):
    return t * (1 + Real("0.2") * m * m)


@spec(106, rows(200, usual, usual, usual, usual, signed(usual)))
def skin_friction_to_heat_flux(cf, q, v, cp, dt):
    return cf / 2 * (2 * q / v) * cp * dt


# ── NACA four-digit sections ────────────────────────────────────────────────────────────────────────────────────────

def section(m, p, t, x):
    """(y_t, y_c, dy_c/dx) at x: NACA Report 460."""
    yt = 5 * t * (Real("0.2969") * R.sqrt(x) - Real("0.1260") * x - Real("0.3516") * x ** 2 + Real("0.2843") * x ** 3
                  - Real("0.1015") * x ** 4)
    if m == 0 or p == 0:
        return yt, Real(0), Real(0)
    if x < p:
        return yt, m / p ** 2 * (2 * p * x - x * x), 2 * m / p ** 2 * (p - x)
    q = (1 - p) ** 2
    return yt, m / q * (1 - 2 * p + 2 * p * x - x * x), 2 * m / q * (p - x)


def stations(n):
    def make(name):
        r = random.Random("pavan " + name)
        out = [(d1 / 100, d2 / 10, t / 100, 11.0, float(i)) for d1, d2, t in ((0, 0, 12), (2, 4, 12), (4, 4, 15)) for i in range(11)]
        for _ in range(n):
            count = r.choice((2, 5, 50, 101, 1000, 100000))
            i = r.choice((r.randrange(count), 1, count - 2 if count > 2 else 0))
            out.append((r.choice((0.0, r.randrange(10) / 100)), r.randrange(1, 10) / 10, r.randrange(1, 41) / 100, float(count), float(i)))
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


def polygons(cases):
    """(upper points, lower points, α, x, y, …): sections of a few points, their coordinates rounded."""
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
        return out
    return make


def send_section(args):
    nu, nl = int(args[0]), int(args[1])
    pts = args[3:]
    out = [(119, ())] + [(118, (float(k >= nu), pts[2 * k], pts[2 * k + 1])) for k in range(nu + nl)] + [(120, (args[2],))]
    from_row = len(out) - 1
    n = nu + nl - 2
    return out + [(121, (float(k),)) for k in range(0, n, 4)], slice(4 * from_row, 4 * from_row + 4 + n)


@spec(120, polygons(36), whole=(0, 1), send=send_section)
def panel_solve(*args):
    """Hess and Smith's system for the polygon itself: [C_l, C_d, C_m, γ, C_p…]."""
    nu, nl, alpha = int(float(args[0])), int(float(args[1])), args[2]
    pts = [(args[3 + 2 * k], args[4 + 2 * k]) for k in range(nu + nl)]
    loop = pts[:nu][::-1] + pts[nu + 1:]
    n = len(loop) - 1
    panels = []
    for (x0, y0), (x1, y1) in zip(loop, loop[1:]):
        dx, dy = x1 - x0, y1 - y0
        s = R.sqrt(dx * dx + dy * dy)
        panels.append((x0, y0, (x0 + x1) / 2, (y0 + y1) / 2, dx / s, dy / s, s, dx, dy))
    ca, sa, two_pi = R.cos(alpha), R.sin(alpha), R.tau()
    nor, tan = [], []
    for i, (_, _, cx, cy, tix, tiy, _, _, _) in enumerate(panels):
        rn, rt = [], []
        for j, (x0, y0, _, _, tx, ty, s, _, _) in enumerate(panels):
            if i == j:
                rn.append(Real(1) / 2)
                rt.append(Real(0))
                continue
            xi, eta = (cx - x0) * tx + (cy - y0) * ty, (cx - x0) * ty - (cy - y0) * tx
            r1, r2 = xi * xi + eta * eta, (xi - s) * (xi - s) + eta * eta
            u = R.log(r1 / r2) / 2 / two_pi
            turn = R.atan2(eta, xi - s) - R.atan2(eta, xi)
            v = turn / two_pi
            vx, vy = u * tx + v * ty, u * ty - v * tx
            rn.append(vx * tiy - vy * tix)
            rt.append(vx * tix + vy * tiy)
        nor.append(rn)
        tan.append(rt)
    add = lambda row: sum(row[1:], row[0])                  # noqa: E731
    a = [nor[i] + [-add(tan[i])] for i in range(n)]
    a.append([tan[0][j] + tan[n - 1][j] for j in range(n)] + [add(nor[0]) + add(nor[n - 1])])
    b = [-(ca * p[5] - sa * p[4]) for p in panels]
    b.append(-(ca * (panels[0][4] + panels[-1][4]) + sa * (panels[0][5] + panels[-1][5])))
    swirl = [add(row) for row in nor]
    x = gauss(a, b)
    cp, cn, cx_, cm = [], Real(0), Real(0), Real(0)
    for i, p in enumerate(panels):
        vt = ca * p[4] + sa * p[5] + x[n] * swirl[i] + add([x[j] * tan[i][j] for j in range(n)])
        c = 1 - vt * vt
        cp.append(c)
        cn, cx_ = cn + c * p[7], cx_ - c * p[8]
        cm = cm - c * ((p[2] - Real("0.25")) * p[7] + p[3] * p[8])
    return [cn * ca - cx_ * sa, cn * sa + cx_ * ca, cm, x[n], *cp]


# ── the vortex lattice ──────────────────────────────────────────────────────────────────────────────────────────────

CORE = Real("1e-8")


def minus(a, b):
    return [p - q for p, q in zip(a, b)]


def segment(p, a, b):
    """4π times Biot and Savart's velocity at p for the segment a→b: r₁ × r₂/|r₁ × r₂|² r₀·(r₁/|r₁| − r₂/|r₂|)."""
    r1, r2, r0 = minus(p, a), minus(p, b), minus(b, a)
    c = R.cross(r1, r2)
    cc, s1, s2 = R.dot(c, c), R.dot(r1, r1), R.dot(r2, r2)
    if cc <= CORE * R.dot(r0, r0) * (s1 if s1 < s2 else s2):
        return [Real(0)] * 3
    l1, l2 = R.sqrt(s1), R.sqrt(s2)
    f = R.dot(r0, [u / l1 - v / l2 for u, v in zip(r1, r2)]) / cc
    return [f * x for x in c]


def leg(p, a):
    """4π times the velocity of a vortex from a along +x to infinity: û × r/|û × r|² (1 + û·r/|r|)."""
    x, y, z = minus(p, a)
    h = y * y + z * z
    s = x * x + h
    if h <= CORE * s:
        return [Real(0)] * 3
    f = (1 + x / R.sqrt(s)) / h
    return [Real(0), -z * f, y * f]


@spec(129, rows(300, *([signed(logs(1e-2, 1e2))] * 9), edges=[(0, 1, 0, -1, 0, 0, 1, 0, 0), (0, 1e-3, 0, -1, 0, 0, 1, 0, 0)]))
def biot_savart_segment(px, py, pz, ax, ay, az, bx, by, bz):
    return [x / (2 * R.tau()) for x in segment([px, py, pz], [ax, ay, az], [bx, by, bz])]


def wings(name):
    r = random.Random("pavan " + name)
    out = [(8.0, 1.0, 1.0, 0.0, 0.0, 0.0, 4.0, 1.0, 0.08726646259971647, 50.0),
           (10.0, 1.5, 0.7, 0.4, 0.08, -0.05, 6.0, 2.0, 0.1, 30.0)]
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


@spec(130, wings, whole=(6, 7), send=send_wing)
def vlm_solve(span, root, tip, sweep, dihedral, twist, ns, nc, alpha, v):
    """The lattice of the wing itself: [C_L, C_Di, C_m, e, strips' C_l…, circulations…], None where there is nothing to compare."""
    ns, nc = int(float(ns)), int(float(nc))
    strips, n = 2 * ns, 2 * ns * nc
    half = span / 2
    inner = half / (1 + Real(1) / (2 * strips))

    def point(eta, share):
        y = eta * inner
        f = abs(y) / half
        c = root + (tip - root) * f
        return [f * half * R.tan(sweep) + share * c, y, abs(y) * R.tan(dihedral) - share * c * R.sin(twist * f)], c

    panels = []
    for i in range(strips):
        left, right = Real(2 * i - strips) / strips, Real(2 * i + 2 - strips) / strips
        for j in range(nc):
            at = lambda eta, quarter: point(eta, Real(4 * j + quarter) / (4 * nc))[0]           # noqa: B023, E731
            normal = R.cross(minus(at(left, 4), at(right, 0)), minus(at(right, 4), at(left, 0)))
            size = R.sqrt(R.dot(normal, normal))
            panels.append((at(left, 1), at(right, 1), at((left + right) / 2, 3), [x / size for x in normal],
                           (point(left, 0)[1] + point(right, 0)[1]) / 2 / nc))
    a = []
    for _, _, p, normal, _ in panels:
        row = []
        for q0, q1, _, _, _ in panels:
            v3 = [b - c + d for b, c, d in zip(segment(p, q0, q1), leg(p, q0), leg(p, q1))]
            row.append(R.dot(v3, normal) / (2 * R.tau()))
        a.append(row)
    ca, sa = R.cos(alpha), R.sin(alpha)
    g = gauss(a, [-(ca * p[3][0] + sa * p[3][2]) for p in panels])
    area = span * (root + tip) / 2
    mac = Real(2) / 3 * (root * root + root * tip + tip * tip) / (root + tip)
    dy = 2 * inner / strips
    strip = [sum(g[i * nc:(i + 1) * nc][1:], g[i * nc]) for i in range(strips)]
    cl = sum((s * dy * 2 / area for s in strip), Real(0))
    cm = sum((-(p[0][0] + p[1][0]) / 2 * s * dy * 2 / area / mac for p, s in zip(panels, g)), Real(0))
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
    return ([cl, cdi, cm, e] + pad4([2 * s / (nc * panels[i * nc][4]) for i, s in enumerate(strip)]) + pad4([v * x for x in g]))
