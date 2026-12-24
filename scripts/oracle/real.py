"""Real numbers for the accuracy gate: MPFR through ctypes, with Python's operators (ADR 002).

A Real takes an int, a float (exactly), a decimal text or another Real. Each operation is rounded once at PREC bits, so a chain of a few
thousand keeps all but some 16 bits right: the truth's own error is far below the last bit of a binary64 result. (From brahmanda 2.1.0's
scripts/oracle/truth/real.py, less what pavan does not use, and with comparisons that a NaN on either side fails.)
"""
import contextlib
import ctypes
import ctypes.util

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
_number = _f("mpfr_number_p", _P)
_BIN = {k: _f(f"mpfr_{k}", _P, _P, _P, ctypes.c_int) for k in ("add", "sub", "mul", "div", "atan2", "hypot", "pow")}
_UN = {k: _f(f"mpfr_{k}", _P, _P, ctypes.c_int) for k in ("neg", "abs", "sqrt", "sin", "cos", "tan", "asin", "acos", "atan",
                                                          "atanh", "exp", "expm1", "log", "log1p", "log10")}
_floor = _f("mpfr_floor", _P, _P)
_get_str = _f("mpfr_get_str", ctypes.c_char_p, ctypes.POINTER(ctypes.c_long), ctypes.c_int, ctypes.c_size_t, _P, ctypes.c_int,
              res=ctypes.c_void_p)
_free_str = _f("mpfr_free_str", ctypes.c_void_p, res=None)
_const_pi = _f("mpfr_const_pi", _P, ctypes.c_int)


def _is(name):
    """A comparison, False when either side is a NaN."""
    holds = _f(f"mpfr_{name}_p", _P, _P)

    def compare(self, o):
        if type(o) is not Real:
            o = Real(o)                      # named, so that its limbs outlive the call
        return bool(holds(self.v, o.v))
    return compare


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

    __lt__, __le__, __gt__, __ge__, __eq__ = (_is(k) for k in ("less", "lessequal", "greater", "greaterequal", "equal"))
    __hash__ = None

    def __float__(self):
        return _get_d(self.v, 0)

    def is_finite(self):
        """Neither a NaN nor an infinity."""
        return bool(_number(self.v))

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


sqrt, sin, cos, tan, asin, acos, atan, atanh, exp, expm1, log, log1p, log10 = (
    (lambda a, name=name: _un(name, a)) for name in ("sqrt", "sin", "cos", "tan", "asin", "acos", "atan", "atanh", "exp", "expm1", "log",
                                                     "log1p", "log10"))


def atan2(y, x):
    return _bin("atan2", y, x)


def hypot(a, b):
    return _bin("hypot", a, b)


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


def bisect(f, lo, hi, bits=64):
    """The root of f in [lo, hi], where f changes sign, to 2^-bits of itself: by halves, however near 0 it is."""
    first, last = f(lo), f(hi)
    up, small = last > 0, 1 / Real(2) ** bits
    if (first > 0) == up or first != first or last != last:
        raise ArithmeticError("bisect: no sign change")
    for _ in range(5000):
        mid = (lo + hi) / 2
        if hi - lo <= abs(mid) * small:
            return mid
        if (f(mid) > 0) == up:
            hi = mid
        else:
            lo = mid
    raise ArithmeticError("bisect: the root is 0")


@contextlib.contextmanager
def at(bits):
    """The same arithmetic at another precision."""
    global PREC
    old, PREC = PREC, bits
    try:
        yield
    finally:
        PREC = old
