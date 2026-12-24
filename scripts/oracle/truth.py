#!/usr/bin/env python3
"""The accuracy gate (ADR 002): every function of numbers that pavan has, against its exact value. The others are in exact.py's
NO_SPEC, each with the reason, and nothing runs while a public function is in neither place.

For each row the figure is |got − exact| / (one ulp of the exact value + the spread), the spread being how far the exact value moves
when each input moves by half an ulp, summed over the inputs: what no function of rounded numbers can know. Every figure must be at
most K. K is one number for every function and is never raised: a function that passes it is made more accurate.

  truth.py [--table] [--only NAME] PROGRAM...    run each program (tests/truth.cyr, built) on the same rows; the outputs must be the
                                                 same bits for each, and the first one's within K. A .exe runs under wine, and an
                                                 aarch64 program under qemu.
"""
import argparse
import math
import multiprocessing
import os
import re
import struct
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import real as R                                            # noqa: E402

K = 16
SLOTS_IN, SLOTS_OUT = 12, 4
R.PREC = 400
import exact as E                                           # noqa: E402
from real import Real                                       # noqa: E402

PAST = Real(2) ** 1024                                      # the least power of 2 past the f64s


def run(program, data):
    how = [program]
    if program.endswith(".exe"):
        how = ["wine", program]
    elif open(program, "rb").read(20)[18] == 0xB7:           # ELF's e_machine: aarch64
        how = ["qemu-aarch64", program]
    env = dict(os.environ, WINEDEBUG="-all")
    out = subprocess.run(how, input=data, stdout=subprocess.PIPE, env=env, check=True).stdout
    if how[0] == "wine" and not out:                         # wine lost it, as gates.sh's under_wine says: once more
        print(f"truth: nothing came from {program} under wine; it was run again", flush=True)
        out = subprocess.run(how, input=data, stdout=subprocess.PIPE, env=env, check=True).stdout
    if len(out) != len(data) // SLOTS_IN * SLOTS_OUT:
        sys.exit(f"truth: {program} answered {len(out)} bytes for {len(data)}")
    return out


# ── one row ──────────────────────────────────────────────────────────────────────────────────────────────────────────

def as_list(x):
    return x if isinstance(x, list) else [x]


def shown(w):
    """An exact value for the table: its first digits and its exponent."""
    if isinstance(w, float) or not w.is_finite():
        return str(float(w))
    digits, _, power = w.text().partition("e")
    return f"{digits[:24]}e{power}"


def figure(got, want, spread, refuses=False):
    """How far `got` is from `want`, a Real, over what is allowed. 0 or infinity for a float, which exact.py gives where the answer is to
    be just that, a NaN or an infinity among them. An infinity stands for the least number past the f64s: it is right for a Real that is
    past them, and so is a NaN of a function that `refuses` those. Never a NaN: what cannot be told is a failure."""
    if isinstance(want, float):
        return 0.0 if got == want or (got != got and want != want) else math.inf
    if got != got:
        return 0.0 if refuses and abs(want) >= PAST else math.inf
    if math.isinf(got) and abs(want) >= PAST and (got > 0) == (want > 0):
        return 0.0
    here = Real(got) if math.isfinite(got) else PAST if got > 0 else -PAST
    x = float(abs(here - want) / (Real(math.ulp(min(abs(float(want)), sys.float_info.max))) + spread))
    return x if x == x else math.inf


def judge(s, args, got):
    """The figures of one row: [(figure, slot, got, exact)]. None for a row that has no answer: its own exact() raises Skip. Any other
    exception, and an exact value that is a NaN by accident, is a fault of exact.py and ends the run."""
    points = [Real(a) for a in args]
    try:
        want = as_list(s.exact(*points))
    except E.Skip:
        return None
    for w in want:
        if isinstance(w, Real) and not w.is_finite():
            raise ArithmeticError("the exact value is no number; exact.py returns NAN itself where that is the answer")
    # How far half an ulp of each input moves each value: half of what is between the two sides, or, at an edge of the domain, what is
    # between the row and the side that is in it.
    spread = [Real(0) for _ in want]
    for i, a in enumerate(args):
        if i in s.whole or a == 0.0 or not math.isfinite(a):
            continue
        h, sides = Real(math.ulp(a)) / 2, []
        for x in (points[i] - h, points[i] + h):
            try:
                sides.append(as_list(s.exact(*points[:i], x, *points[i + 1:])))
            except E.Skip:
                pass
        for j, w in enumerate(want):
            there = [side[j] for side in sides if isinstance(side[j], Real) and side[j].is_finite()]
            if isinstance(w, Real) and there:
                spread[j] = spread[j] + (abs(there[0] - there[1]) / 2 if len(there) == 2 else abs(there[0] - w))
    after = s.after(points, got) if s.after else {}
    out = [(figure(got[j], w, spread[j], s.name in E.REFUSE_PAST), j, got[j], shown(w)) for j, w in enumerate(want) if w is not None]
    out += [(figure(got[j], w, Real(0)), j, got[j], shown(w)) for j, w in after.items()]
    # A slot that has no answer here is 0, or a number that nothing looks at.
    return out + [(math.inf, j, got[j], "no answer") for j in range(len(want), len(got)) if got[j] != 0 and j not in after]


def judge_job(job):
    index, args, got = job
    try:
        return judge(E.SPECS[index], args, got)
    except Exception as e:
        raise RuntimeError(f"no exact value of {E.SPECS[index].name}: {e!r}, at {args}") from e


# ── the gate itself ──────────────────────────────────────────────────────────────────────────────────────────────────

def refuses(f, *args):
    try:
        f(*args)
    except ArithmeticError:
        return True
    return False


def check_judge():
    """Ends the run unless the judge refuses these wrong answers and takes the right ones."""
    named = {s.name: s for s in E.SPECS}
    half_pi, nan = math.pi / 2, math.nan
    wrong = []
    # Each on an edge of the domain, where half an ulp one way has no value, and one where an equation subtracts nearly equal numbers.
    for name, args, right, near in (("oblique_shock_angle", (1.0, 0.0, 1.4, 0.0), half_pi, 1.57),
                                    ("flap_effectiveness", (1.0,), 1.0, 1.01),
                                    ("mach_from_area_ratio", (1.0, 1.4, 1.0), 1.0, 1.001),
                                    ("oblique_shock_angle", (1.0000000000000488, 2.6558440517186646e-29, 1.0001, 1.0),
                                     1.5707963267948963, 1.57)):
        for got, good in ((right, True), (near, False), (nan, False), (math.inf, False)):
            (x, *_), = judge(named[name], args, [got])
            if (x <= K) != good:
                wrong.append(f"{name}{args} = {got} has the figure {x}")
    declared = E.Spec(0, "declared", lambda x: E.NAN, None)
    for got, good in ((nan, True), (0.0, False), (math.inf, False)):
        if (judge(declared, (1.0,), [got])[0][0] <= K) != good:
            wrong.append(f"{got} where the answer is a NaN")
    if judge(E.Spec(0, "short", lambda x: x, None), (1.0,), [1.0, 0.0, 2.0])[-1][0] <= K:
        wrong.append("a value that no entry answers")
    past_all = E.Spec(0, "past", lambda x: R.exp(x), None)
    for got, good in ((math.inf, True), (nan, False), (0.0, False), (-math.inf, False)):
        if (judge(past_all, (1e4,), [got])[0][0] <= K) != good:
            wrong.append(f"{got} where the answer is past the f64s")
    if not refuses(judge, E.Spec(0, "accident", lambda x: R.sqrt(x), None), (-1.0,), [0.0]):
        wrong.append("an exact value that is a NaN by accident")
    third = Real("0.3")
    if not (refuses(E.solve, lambda x: x + 1, 0, 1) and refuses(E.solve, lambda x: (x - third) ** 3, 0, 1)):
        wrong.append("a root where there is none, or one not reached")
    if float(E.solve(lambda x: 1 + x * x - 1 - Real("1e-600"), 0, 1)) != 1e-300:
        wrong.append("a root that takes more than PREC bits")
    if any((Real(1) == Real(nan), Real(1) <= Real(nan), Real(1) >= Real(nan), Real(nan) == Real(nan))) or not Real(1) != Real(nan):
        wrong.append("a NaN that compares")
    if wrong:
        sys.exit("truth: the judge is wrong about\n  " + "\n  ".join(wrong))


def answered(text):
    """{number: the public functions called for it} in tests/truth_code.cyr, those its own truth_* helpers call included."""
    text = re.sub(r"#.*", "", text)
    bodies = dict(re.findall(r"^fn (\w+)(\(.*?)^}", text, re.M | re.S))
    out = {}

    def called(part):
        names = set(re.findall(r"\b(pavan_\w+)\(", part))
        for helper in set(re.findall(r"\b(truth_\w+)\(", part)):
            if "id ==" not in bodies[helper]:
                names |= called(bodies[helper])
        return names
    for body in bodies.values():
        parts = re.split(r"\bid == (\d+)", body)
        for number, part in zip(parts[1::2], parts[2::2]):
            out.setdefault(int(number), set()).update(called(part))
    return out


def check_names(sent):
    """Ends the run unless each public function has a spec or a reason in NO_SPEC, and tests/truth_code.cyr calls it for the numbers that
    spec sends: `sent` has them, by the spec's place."""
    public = set()
    for name in sorted(os.listdir(os.path.join(ROOT, "src"))):
        with open(os.path.join(ROOT, "src", name), encoding="utf-8") as f:
            public |= set(re.findall(r"^fn (pavan_\w+)\(", f.read(), re.M))
    with open(os.path.join(ROOT, "tests", "truth_code.cyr"), encoding="utf-8") as f:
        code = answered(f.read())
    wrong, specified = [], set()
    numbers = [s.ident for s in E.SPECS]
    wrong += [f"{n} is the number of two specs" for n in sorted(set(numbers)) if numbers.count(n) > 1]
    for s, these in zip(E.SPECS, sent):
        calls = set().union(*(code.get(n, set()) for n in these))
        for name in s.answers:
            specified.add(name)
            if name not in public:
                wrong.append(f"the spec {s.name} answers {name}, which src/ does not have (ANSWERS names a spec's functions)")
            elif name not in calls:
                wrong.append(f"{name} is not called in tests/truth_code.cyr for the spec {s.name}")
    known = set().union(*sent)
    wrong += [f"tests/truth_code.cyr has no {n}, which a spec sends" for n in sorted(known - set(code))]
    wrong += [f"tests/truth_code.cyr answers {n}, which no spec sends" for n in sorted(set(code) - known)]
    wrong += [f"{name} has neither a spec nor a reason in NO_SPEC" for name in sorted(public - specified - set(E.NO_SPEC))]
    wrong += [f"{name} is in NO_SPEC and src/ does not have it" for name in sorted(set(E.NO_SPEC) - public)]
    wrong += [f"{name} is in NO_SPEC and has a spec" for name in sorted(set(E.NO_SPEC) & specified)]
    if wrong:
        sys.exit("truth: not every function is accounted for\n  " + "\n  ".join(wrong))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", action="store_true")
    ap.add_argument("--only")
    ap.add_argument("programs", nargs="+")
    a = ap.parse_args()
    check_judge()
    rows, sent = [], []                                      # (spec, arguments, the program's rows for them, the slice that is judged)
    for i, s in enumerate(E.SPECS):
        made = [(i, args, *s.send(args)) for args in s.rows(s.name)]
        sent.append({number for _, _, these, _ in made for number, _ in these})
        rows += made if not a.only or a.only in s.name else []
    check_names(sent)
    if not rows:
        sys.exit(f"truth: no spec has {a.only} in its name")
    keep = sorted({row[0] for row in rows})
    data, places, whose = [], [], []                         # what the program reads, and where each row here has its outputs
    for i, args, these, part in rows:
        places.append(range(SLOTS_OUT * len(data), SLOTS_OUT * (len(data) + len(these)))[part])
        data += [struct.pack(f"<q{SLOTS_IN - 1}d", number, *x, *([0.0] * (SLOTS_IN - 1 - len(x)))) for number, x in these]
        whose += [(i, x) for _, x in these]
    outs = [run(p, b"".join(data)) for p in a.programs]
    for p, o in zip(a.programs[1:], outs[1:]):
        if o != outs[0]:
            at = next(j for j in range(0, len(o), 8) if o[j:j + 8] != outs[0][j:j + 8])
            i, x = whose[at // 8 // SLOTS_OUT]
            sys.exit(f"truth: {p} differs from {a.programs[0]} in {E.SPECS[i].name}{x} [{at // 8 % SLOTS_OUT}]: "
                     f"{o[at:at + 8][::-1].hex()} and {outs[0][at:at + 8][::-1].hex()}")
    values = struct.unpack(f"<{len(outs[0]) // 8}d", outs[0])
    jobs = [(i, args, [values[k] for k in where]) for (i, args, _, _), where in zip(rows, places)]
    def solves(job):
        return E.SPECS[job[0]].name.endswith("_solve")
    # The solvers' rows take longest: they start first, the largest at the head, and one at a time, for some take more
    # than a minute.
    jobs.sort(key=lambda job: (not solves(job), -len(job[1])))
    alone = sum(map(solves, jobs))
    S = E.S
    S.layers(), S.blasius()                                  # once, before the processes part: a fork has what is here
    with multiprocessing.get_context("fork").Pool() as pool:
        first = pool.map_async(judge_job, jobs[:alone], 1)
        rest = pool.map(judge_job, jobs[alone:], 1 if len(jobs) < 2000 else 16)
        verdicts = first.get() + rest
    worst, count, skipped = {}, {}, []
    for (i, args, _), v in zip(jobs, verdicts):
        if v is None:
            skipped.append(E.SPECS[i].name)
            continue
        for x, slot, got, want in v:
            count[i] = count.get(i, 0) + 1
            if i not in worst or x > worst[i][0]:
                worst[i] = (x, slot, got, want, args)
    bad = 0
    for i in keep:
        if i not in worst:
            sys.exit(f"truth: no row of {E.SPECS[i].name} was judged")
        x, slot, got, want, args = worst[i]
        over = x > K
        bad += over
        if over or a.table:
            print(f"{'OVER ' if over else ''}{E.SPECS[i].name:36} {x:9.3g}  of {count[i]:5}  [{slot}] got {got!r} exact {want} at {args}")
    top = max(worst.values(), key=lambda w: w[0])[0]
    functions = {name for i in keep for name in E.SPECS[i].answers}
    print(f"truth: {len(functions)} functions, {sum(count.values())} values on {len(outs)} target(s), {len(skipped)} rows without an "
          f"answer{' in ' * bool(skipped)}{', '.join(sorted(set(skipped)))}; the worst is {top:.3g} of K = {K}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
