"""Real numbers for the accuracy gate: MPFR through ctypes, with Python's operators (ADR 002).

A Real takes an int, a float (exactly), a Fraction, a decimal text or another Real. Each operation is rounded once at PREC bits, so a
chain of a few thousand keeps all but some 16 bits right: the truth's own error is far below the last bit of a binary64 result. (Taken from
brahmanda 2.1.0's scripts/oracle/truth/real.py.)
"""
import contextlib
import ctypes
import ctypes.util
import math
from fractions import Fraction

_m = ctypes.CDLL(ctypes.util.find_library("mpfr") or "libmpfr.so.6")
_T = ctypes.c_byte * 32
_P = ctypes.c_void_p
PREC = 256


def _f(name, *args, res=ctypes.c_int):
    fn = getattr(_m, name)
    fn.argtypes, fn.restype = args, res
    return fn


_init2 = _f("mpfr_init2", _P, ctypes.c_long, res=None)
_set_d = _f("mpfr_set_d", _P, ctypes.c_double, ctypes.c_int)
_set_str = _f("mpfr_set_str", _P, ctypes.c_char_p, ctypes.c_int, ctypes.c_int)
_set = _f("mpfr_set", _P, _P, ctypes.c_int)
_get_d = _f("mpfr_get_d", _P, ctypes.c_int, res=ctypes.c_double)
_cmp = _f("mpfr_cmp", _P, _P)
_nan = _f("mpfr_nan_p", _P)
_BIN = {k: _f(f"mpfr_{k}", _P, _P, _P, ctypes.c_int) for k in ("add", "sub", "mul", "div", "atan2", "hypot", "pow")}
_UN = {k: _f(f"mpfr_{k}", _P, _P, ctypes.c_int) for k in ("neg", "abs", "sqrt", "cbrt", "sin", "cos", "tan", "asin", "acos", "atan",
                                                          "sinh", "cosh", "tanh", "asinh", "acosh", "atanh", "exp", "expm1", "log",
                                                          "log1p", "log10")}
_floor = _f("mpfr_floor", _P, _P)
_get_str = _f("mpfr_get_str", ctypes.c_char_p, ctypes.POINTER(ctypes.c_long), ctypes.c_int, ctypes.c_size_t, _P, ctypes.c_int,
              res=ctypes.c_void_p)
_free_str = _f("mpfr_free_str", ctypes.c_void_p, res=None)
_const_pi = _f("mpfr_const_pi", _P, ctypes.c_int)


_free = {}                      # precision → numbers no longer used, to be written over: most of an operation was allocating


class Real:
    __slots__ = ("v", "pool")

    def __init__(self, x=None):
        self.pool = _free.setdefault(PREC, [])
        if self.pool:
            self.v = self.pool.pop()
        else:
            self.v = _T()
            _init2(self.v, PREC)
        if x is None:
            return
        if isinstance(x, float):
            _set_d(self.v, x, 0)
        elif isinstance(x, Real):
            _set(self.v, x.v, 0)
        elif isinstance(x, int):
            if _set_str(self.v, str(x).encode(), 10, 0):
                raise ValueError(x)
        elif isinstance(x, Fraction):
            n, d = Real(x.numerator), Real(x.denominator)
            _BIN["div"](self.v, n.v, d.v, 0)
        elif isinstance(x, str):
            if _set_str(self.v, x.encode(), 10, 0):
                raise ValueError(x)
        else:
            raise TypeError(type(x))

    def __del__(self):
        self.pool.append(self.v)

    def __add__(self, o):
        return _bin("add", self, o)

    def __radd__(self, o):
        return _bin("add", o, self)

    def __sub__(self, o):
        return _bin("sub", self, o)

    def __rsub__(self, o):
        return _bin("sub", o, self)

    def __mul__(self, o):
        return _bin("mul", self, o)

    def __rmul__(self, o):
        return _bin("mul", o, self)

    def __truediv__(self, o):
        return _bin("div", self, o)

    def __rtruediv__(self, o):
        return _bin("div", o, self)

    def __neg__(self):
        return _un("neg", self)

    def __abs__(self):
        return _un("abs", self)

    def __pow__(self, n):
        if not isinstance(n, int):
            return _bin("pow", self, n)
        if n < 0:
            return 1 / self ** -n
        out, base = Real(1), self
        while n:
            if n & 1:
                out = out * base
            base, n = base * base, n >> 1
        return out

    def _c(self, o):
        if type(o) is not Real:
            o = Real(o)                      # named, so that its limbs outlive the call
        return _cmp(self.v, o.v)

    def __lt__(self, o):
        return self._c(o) < 0 and not self.is_nan()

    def __le__(self, o):
        return self._c(o) <= 0 and not self.is_nan()

    def __gt__(self, o):
        return self._c(o) > 0 and not self.is_nan()

    def __ge__(self, o):
        return self._c(o) >= 0 and not self.is_nan()

    def __eq__(self, o):
        return self._c(o) == 0 and not self.is_nan()

    __hash__ = None

    def __float__(self):
        return _get_d(self.v, 0)

    def is_nan(self):
        return bool(_nan(self.v))

    def text(self):
        """A decimal text that reads back as this number at PREC bits (MPFR's shortest such)."""
        e = ctypes.c_long()
        p = _get_str(None, ctypes.byref(e), 10, 0, self.v, 0)
        digits = ctypes.string_at(p).decode()
        _free_str(p)
        if digits.lstrip("-") in ("@NaN@", "@Inf@"):
            raise ArithmeticError("text: not a finite number")
        sign = "-" if digits.startswith("-") else ""
        return f"{sign}0.{digits.lstrip('-')}e{e.value}"

    def __repr__(self):
        return f"Real({float(self)!r})"


def _bin(name, a, b):
    if type(a) is not Real:
        a = Real(a)
    if type(b) is not Real:
        b = Real(b)
    r = Real()
    _BIN[name](r.v, a.v, b.v, 0)
    return r


def _un(name, a):
    if type(a) is not Real:
        a = Real(a)
    r = Real()
    _UN[name](r.v, a.v, 0)
    return r


sqrt, cbrt, sin, cos, tan, asin, acos, atan, sinh, cosh, tanh, asinh, acosh, atanh, exp, expm1, log, log1p, log10 = (
    (lambda a, name=name: _un(name, a)) for name in ("sqrt", "cbrt", "sin", "cos", "tan", "asin", "acos", "atan", "sinh", "cosh",
                                                     "tanh", "asinh", "acosh", "atanh", "exp", "expm1", "log", "log1p", "log10"))


def atan2(y, x):
    return _bin("atan2", y, x)


def hypot(a, b):
    return _bin("hypot", a, b)


def power(a, b):
    return _bin("pow", a, b)


def floor(a):
    r = Real()
    _floor(r.v, a.v)
    return r


_pi = {}


def pi():
    if PREC not in _pi:
        r = Real()
        _const_pi(r.v, 0)
        _pi[PREC] = r
    return _pi[PREC]


def tau():
    return 2 * pi()


def dot(a, b):
    return sum((x * y for x, y in zip(a[1:], b[1:])), a[0] * b[0])


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def ulp(x):
    """The spacing of binary64 at a float's magnitude."""
    return math.ulp(x) if math.isfinite(x) else math.inf


def newton(f, df, x, limit=200):
    """The root of f beside x: Newton's steps until they are below 2^-(PREC − 24) of x, or stop shrinking once below
    2^-(PREC · 2/3) of it, where f's own rounding is all that is left."""
    tiny, small = Real(Fraction(1, 2 ** (PREC - 24))), Real(Fraction(1, 2 ** (2 * PREC // 3)))
    last = None
    for _ in range(limit):
        step = f(x) / df(x)
        x = x - step
        if step.is_nan():
            raise ArithmeticError("newton: not a number")
        size, scale = abs(step), abs(x) + tiny
        if size <= tiny * scale or (last is not None and size >= last and size <= small * scale):
            return x
        last = size
    raise ArithmeticError("newton: no convergence")


def bisect(f, lo, hi, steps=64):
    """Narrows [lo, hi], f(lo) and f(hi) of opposite signs, by 2^-steps."""
    up = f(hi) > 0
    if (f(lo) > 0) == up:
        raise ArithmeticError("bisect: no sign change")
    for _ in range(steps):
        mid = (lo + hi) / 2
        if (f(mid) > 0) == up:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


@contextlib.contextmanager
def at(bits):
    """The same arithmetic at another precision."""
    global PREC
    old, PREC = PREC, bits
    try:
        yield
    finally:
        PREC = old
