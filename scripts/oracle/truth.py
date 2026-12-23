#!/usr/bin/env python3
"""The accuracy gate (ADR 002): every function of pavan against its exact value.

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
import struct
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import real as R                                            # noqa: E402

K = 16
SLOTS_IN, SLOTS_OUT = 12, 4
R.PREC = 400
import exact as E                                           # noqa: E402
from real import Real                                       # noqa: E402

HUGE, TINY = 2.0 ** 1000, 2.0 ** -960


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


def as_list(x):
    return x if isinstance(x, list) else [x]


def judge(job):
    """The figures of one row: [(figure, got, exact)]."""
    index, args, got = job
    s = E.SPECS[index]
    points = [Real(a) for a in args]
    try:
        want = as_list(s.exact(*points))
        moves = []
        for i, a in enumerate(args):
            if i in s.whole or a == 0.0:
                continue
            h = Real(math.ulp(a)) / 2
            side = [as_list(s.exact(*points[:i], points[i] + sign * h, *points[i + 1:])) for sign in (-1, 1)]
            moves.append([None if b is None else abs(b - c) / 2 for b, c in zip(*side)])
    except (E.Skip, ArithmeticError):
        return None
    out = []
    for i, w in enumerate(want):
        if w is None:
            continue
        f = float(w)
        if w.is_nan() or abs(f) > HUGE or 0.0 < abs(f) < TINY:
            continue
        room = Real(math.ulp(f)) + sum((m[i] for m in moves), Real(0))
        figure = float(abs(Real(got[i]) - w) / room) if math.isfinite(got[i]) else math.inf
        out.append((figure, i, got[i], w.text()[:24]))
    if s.after:
        for i, w in s.after(points, got).items():
            f = float(w)
            out.append((float(abs(Real(got[i]) - w) / Real(math.ulp(f))) if math.isfinite(got[i]) else math.inf, i, got[i],
                        w.text()[:24]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", action="store_true")
    ap.add_argument("--only")
    ap.add_argument("programs", nargs="+")
    a = ap.parse_args()
    keep = [i for i, s in enumerate(E.SPECS) if not a.only or a.only in s.name]
    rows = [(i, args) for i in keep for args in E.SPECS[i].rows(E.SPECS[i].name)]
    sent, places = [], []                                    # the program's rows, and where each row here has its outputs
    for i, args in rows:
        these, part = E.SPECS[i].send(args)
        places.append(range(SLOTS_OUT * len(sent), SLOTS_OUT * (len(sent) + len(these)))[part])
        sent += [(i, ident, x) for ident, x in these]
    data = b"".join(struct.pack(f"<q{SLOTS_IN - 1}d", ident, *x, *([0.0] * (SLOTS_IN - 1 - len(x)))) for _, ident, x in sent)
    outs = [run(p, data) for p in a.programs]
    for p, o in zip(a.programs[1:], outs[1:]):
        if o != outs[0]:
            at = next(j for j in range(0, len(o), 8) if o[j:j + 8] != outs[0][j:j + 8]) // 8 // SLOTS_OUT
            sys.exit(f"truth: {p} differs from {a.programs[0]} in {E.SPECS[sent[at][0]].name}{sent[at][2]}")
    values = struct.unpack(f"<{len(outs[0]) // 8}d", outs[0])
    jobs = [(i, args, [values[k] for k in where]) for (i, args), where in zip(rows, places)]
    jobs.sort(key=lambda job: -len(job[1]))                  # the solvers' rows take longest: they start first
    S = E.S
    S.layers(), S.blasius()                                  # once, before the processes part
    with multiprocessing.Pool() as pool:
        verdicts = pool.map(judge, jobs, 1 if len(jobs) < 2000 else 16)
    worst, count, skipped = {}, {}, 0
    for (i, args, _), v in zip(jobs, verdicts):
        if v is None:
            skipped += 1
            continue
        for figure, part, got, want in v:
            count[i] = count.get(i, 0) + 1
            if i not in worst or figure > worst[i][0]:
                worst[i] = (figure, part, got, want, args)
    bad = 0
    for i in keep:
        if i not in worst:
            sys.exit(f"truth: no row of {E.SPECS[i].name} was judged")
        figure, part, got, want, args = worst[i]
        over = figure > K
        bad += over
        if over or a.table:
            print(f"{'OVER ' if over else ''}{E.SPECS[i].name:36} {figure:9.3g}  of {count[i]:5}  [{part}] got {got!r} exact {want} "
                  f"at {args}")
    top = max(worst.values(), key=lambda w: w[0])[0]
    print(f"truth: {len(keep)} functions, {sum(count.values())} values on {len(outs)} target(s), {skipped} rows without an answer; "
          f"the worst is {top:.3g} of K = {K}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
