#!/usr/bin/env bash
# pavan's whole gate: the lock, format and lint, the bundles, the accuracy gate and the suites on three targets, fuzzing, coverage and
# benches. Everything it writes is in build/gates/, a log for each step.
#
#   bash scripts/gates.sh              everything
#   bash scripts/gates.sh STEP...      only the steps whose names start with one of these, as `build truth` or `build-flow test-flow`
#
# cyrius builds share lib/ and build/, so they run one after another; what they built runs all at once.
set -u
cd "$(dirname "$0")/.." || exit 2
OUT=build/gates
mkdir -p "$OUT"
export WINEDEBUG=-all
ulimit -c 0                                                 # no core files from a crash under qemu
rm -f "$OUT"/*.log "$OUT/failed" "$OUT/lost" "$OUT/deps.before"
PARTS=("$@")
fail() { # fail <step> [its log] : steps that run beside others are subshells, so the list is a file
    echo "$1" >> "$OUT/failed"
    { echo "FAILED  $1"; [ -n "${2:-}" ] && tail -15 "$2" | sed 's/^/    | /'; } >&2
}
stop_if_failed() {
    [ -s "$OUT/failed" ] || return 0
    echo "=== failed:"
    cat "$OUT/failed"
    exit 1
}
wanted() {
    [ ${#PARTS[@]} -eq 0 ] && return 0
    local p
    for p in "${PARTS[@]}"; do [[ $1 == "$p"* ]] && return 0; done
    return 1
}
step() { # step <name> <pattern its output must have> <command...>
    local name=$1 pattern=$2 log=$OUT/$1.log t=$SECONDS
    shift 2
    wanted "$name" || return 0
    if ! "$@" > "$log" 2>&1; then
        fail "$name" "$log"
    elif ! grep -qE "$pattern" "$log"; then
        fail "$name: nothing matches /$pattern/" "$log"
    elif grep -E '^(warning|error)[:(]' "$log" | grep -v 'large static data' > "$log.w"; then
        fail "$name: warnings" "$log.w"
    else
        echo "ok      $name ($((SECONDS - t)) s)"
    fi
    rm -f "$log.w"
}
flag() { case $1 in arm) echo --aarch64 ;; win) echo --win ;; esac; }
target() { # target <x86|arm|win> <program> : runs it
    case $1 in x86) "$2" ;; arm) qemu-aarch64 "$2" ;; win) under_wine "$2" ;; esac
}
# Now and then wine loses all that a program printed and still exits 0, most often on a busy machine. Every program here prints, so such a
# run says nothing about it: it is run once more, and the gate says so at the end. Any other result stands as it is.
under_wine() {
    local rc
    wine "$1" > "$1.out"; rc=$?
    if [ $rc -eq 0 ] && [ ! -s "$1.out" ]; then
        basename "$1" >> "$OUT/lost"
        wine "$1" > "$1.out"; rc=$?
    fi
    cat "$1.out"
    return $rc
}
for tool in qemu-aarch64 wine python3; do
    command -v "$tool" > /dev/null || { echo "gates.sh needs $tool"; exit 2; }
done
SOURCES='src/*.cyr tests/*.cyr tests/*.?cyr docs/examples/*.cyr'
suites=()
for f in tests/*.tcyr; do suites+=("$(basename "$f" .tcyr)"); done
examples=()
for f in docs/examples/*.cyr; do examples+=("$(basename "$f" .cyr)"); done

# A build that resolves dependencies writes lib/ again, so the lock is looked at first and compared at the end.
sha256sum cyrius.lock $(find lib -type f | sort) > "$OUT/deps.before"
step lock '^1 deps resolved$' cyrius deps --locked --features cfd
stop_if_failed
step constants 'is current$' python3 -B scripts/oracle/gen.py --check
step format '^clean$' bash -c "cyrius fmt --check $SOURCES && echo clean"
step lint '^clean$' bash -c "cyrius lint $SOURCES > $OUT/lint.txt; grep 'warn line' $OUT/lint.txt || echo clean"
# --check also builds each bundle by itself but for the names of the library it stands on; the examples build both with them.
step bundles '^  current: dist/pavan-cfd.cyr$' cyrius distlib --check

for t in x86 arm win; do
    e=; [ $t = win ] && e=.exe
    step "build-truth-$t" '^OK' cyrius build $(flag $t) tests/truth.cyr "$OUT/truth-$t$e"
    for s in "${suites[@]}"; do
        step "build-$s-$t" '^OK' cyrius build $(flag $t) "tests/$s.tcyr" "$OUT/$s-$t$e"
    done
    for s in "${examples[@]}"; do
        step "build-example-$s-$t" '^OK' cyrius build $(flag $t) "docs/examples/$s.cyr" "$OUT/example-$s-$t$e"
    done
done
stop_if_failed

# Once built, everything runs at the same time. truth.py runs the three programs, then judges on every core.
for t in x86 arm win; do
    e=; [ $t = win ] && e=.exe
    for s in "${suites[@]}"; do
        step "test-$s-$t" '^[1-9][0-9]* passed, 0 failed' target $t "$OUT/$s-$t$e" &
    done
    for s in "${examples[@]}"; do
        step "test-example-$s-$t" '.' target $t "$OUT/example-$s-$t$e" &
    done
done
step truth ' on 3 target\(s\), .* of K = 16$' python3 -B scripts/oracle/truth.py --table "$OUT/truth-x86" "$OUT/truth-arm" "$OUT/truth-win.exe" &
wait
[ ! -s "$OUT/lost" ] || echo "note    wine lost the output of $(sort "$OUT/lost" | tr '\n' ' ')and ran each again"
# The same words from each target.
for f in "$OUT"/test-*-x86.log; do
    for t in arm win; do
        [ ${#PARTS[@]} -eq 0 ] || [ -e "${f%-x86.log}-$t.log" ] || continue       # not one of the steps asked for
        cmp -s "$f" <(tr -d '\r' < "${f%-x86.log}-$t.log") || fail "$(basename "${f%-x86.log}"): $t says something else"
    done
done

step fuzz '^=== [1-9][0-9]* passed, 0 failed ===$' cyrius fuzz --poison=ab --bounds
step coverage 'Functions executed' cyrius coverage --exec --min 80
step bench '^=== [1-9][0-9]* passed, 0 failed ===$' cyrius bench
sha256sum --quiet -c "$OUT/deps.before" > "$OUT/deps.log" 2>&1 || fail "lib/ or cyrius.lock changed during the run" "$OUT/deps.log"
stop_if_failed
if [ ${#PARTS[@]} -eq 0 ]; then echo "=== every gate passed ($SECONDS s)"; else echo "=== passed: ${PARTS[*]} ($SECONDS s)"; fi
