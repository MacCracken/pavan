"""What pavan's numbers stand on: the cited constants, as the sources print them, and the exact quantities derived from them.

Nothing here comes from an implementation's output (ADR 002). `const(name)` gives a Real; the names are gen.py's and truth.py's.
"""
import real as R
from real import Real

US76 = "US76"                    # U.S. Standard Atmosphere, 1976 (NOAA-S/T 76-1562): ntrs.nasa.gov/citations/19770009539
ICAO = "ICAO Doc 7488/3"         # Manual of the ICAO Standard Atmosphere, 3rd ed. (1993); ISO 2533:1975 has the same
                                 # constants and equations

# name → (decimal text, source)
CITED = {
    "sea_level_temperature": ("288.15", f"{US76}, table 2: T0"),
    "sea_level_pressure": ("101325", f"{US76}, table 2: P0"),
    "sea_level_density": ("1.225", f"{ICAO}, table A, a primary constant: ρ0"),
    "lapse_rate": ("0.0065", f"{US76}, table 4: L0, its size per metre"),
    "gamma": ("1.4", f"{US76}, table 2: γ"),
    "g": ("9.80665", f"{US76}, table 2: g0"),
    "tropopause": ("11000", f"{US76}, table 4: H1"),
    "tropopause_temperature": ("216.65", f"{US76}, tables 2 and 4: T0 + L0 H1"),
    "earth_radius": ("6356766", f"{ICAO}, 2.3, and {US76}, pp. 4 and 8: r0"),
    "sutherland_beta": ("0.000001458", f"{US76}, eq. 51: β"),
    "sutherland_s": ("110.4", f"{US76}, eq. 51: S (its table 2 prints 110, which its errata sheet corrects)"),
    "conductivity_c": ("0.00264638", f"{US76}, eq. 53: its factor, of T^(3/2)"),
    "conductivity_s": ("245.4", f"{US76}, eq. 53: the constant (K) in its denominator"),
    "conductivity_e": ("12", f"{US76}, eq. 53: what is over T in the exponent of 10 (K)"),
}

# What the sources derive from those: name → (its value, source). Table A's note calls R "Not a primary constant per
# se; derived from primary constants": it follows from the gas law (eq. 3) at sea level, 3860000/13447, and the
# 287.05287 that the standards print is this, rounded.
DERIVED = {
    "gas_constant_air": (
        lambda: const("sea_level_pressure") / (const("sea_level_density") * const("sea_level_temperature")),
        f"{ICAO}, eq. 3 at sea level: R = P0/(ρ0 T0), printed as 287.05287"),
    "specific_heat_air": (
        lambda: const("gamma") / (const("gamma") - 1) * const("gas_constant_air"),
        "c_p = γR/(γ − 1), 7/2 R"),
}

# US76 table 4 (ICAO's table D to 80 km): geopotential height (m) and the gradient above it (K/m). The first gradient
# goes on below sea level, to -5 km by the standards and past it by pavan's extension; above 84 852 m the top is held
# isothermal, pavan's extension too.
LAYERS = [("0", "-0.0065"), ("11000", "0"), ("20000", "0.001"), ("32000", "0.0028"), ("47000", "0"), ("51000", "-0.0028"),
          ("71000", "-0.002"), ("84852", "0")]


def const(name):
    return DERIVED[name][0]() if name in DERIVED else Real(CITED[name][0])


def source(name):
    return (DERIVED if name in DERIVED else CITED)[name][1]


_layers = {}


def layers():
    """[(H_b, T_b, L, p_b, ρ_b)]: the hydrostatic equation integrated upwards from sea level (ICAO eqs. 12 to 14;
    US76's 33a, 33b and 42)."""
    if R.PREC in _layers:
        return _layers[R.PREC]
    g, r = const("g"), const("gas_constant_air")
    out, h0, t, p = [], None, const("sea_level_temperature"), const("sea_level_pressure")
    lapse = None
    for h_text, l_text in LAYERS:
        h = Real(h_text)
        if h0 is not None:
            dh = h - h0
            t, p = t + lapse * dh, p * _ratio(t, lapse, dh, g, r)
        lapse, h0 = Real(l_text), h
        out.append((h, t, lapse, p, p / (r * t)))
    _layers[R.PREC] = out
    return out


def _ratio(t, lapse, dh, g, r):
    if lapse == 0:
        return R.exp(-g * dh / (r * t))
    return R.exp(-g / (r * lapse) * R.log1p(lapse * dh / t))


# ── the Blasius boundary layer: f''' + ½ f f'' = 0, f(0) = f'(0) = 0, f'(∞) = 1 ────────────────────────────────────────

def _blasius_step(c, h, order):
    """One Taylor step of width h from (f, f', f'')."""
    a = [c[0], c[1], c[2] / 2]
    for k in range(order):
        s = sum((a[j] * a[k - j + 2] * ((k - j + 2) * (k - j + 1)) for j in range(1, k + 1)), a[0] * a[k + 2] * ((k + 2) * (k + 1)))
        a.append(-s / (2 * (k + 3) * (k + 2) * (k + 1)))
    f = f1 = f2 = Real(0)
    n = len(a)
    for k in reversed(range(n)):
        f = f * h + a[k]
    for k in reversed(range(1, n)):
        f1 = f1 * h + a[k] * k
    for k in reversed(range(2, n)):
        f2 = f2 * h + a[k] * (k * (k - 1))
    return f, f1, f2


_blasius = {}


def blasius():
    """(f''(0), η₉₉) by Töpfer's scaling: F with F''(0) = 1 is integrated once; f(η) = a F(aη), a = F'(∞)^(−1/2)."""
    if R.PREC in _blasius:
        return _blasius[R.PREC]
    h, order = Real("0.25"), 56
    path = [(Real(0), Real(0), Real(1))]
    while len(path) < 4 * 22:                 # to ξ = 22, where F'' < 1e-100
        path.append(_blasius_step(path[-1], h, order))
    end = path[-1][1]
    a = 1 / R.sqrt(end)
    want = end * Real("0.99")
    k = next(i for i, c in enumerate(path) if c[1] > want) - 1
    x = h / 2
    for _ in range(12):                       # Newton's steps on F'(x) = want, F'' being its derivative
        _, f1, f2 = _blasius_step(path[k], x, order)
        x = x - (f1 - want) / f2
    if abs(f1 - want) > Real(1) / 2 ** (R.PREC - 40):
        raise ArithmeticError("blasius: no convergence")
    _blasius[R.PREC] = (a * a * a, (h * k + x) / a)
    return _blasius[R.PREC]


if __name__ == "__main__":
    f2, eta = blasius()
    print("f''(0)", f2.text()[:40], " 2f''(0)", (2 * f2).text()[:40])
    print("eta99 ", eta.text()[:40])
    with R.at(320):
        g2, e2 = blasius()
        print("at 320 bits:", g2.text()[:40], e2.text()[:40])
    for row in layers():
        print(*(repr(float(x)) for x in row))
