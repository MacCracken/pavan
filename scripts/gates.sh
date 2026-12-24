#!/usr/bin/env bash
# pavan's whole gate: the lock, the lists that have to agree, format and lint, the bundles, the accuracy gate and the
# suites on three targets, fuzzing, coverage and benches. Everything it writes is in build/gates/, a log for each step.
#
#   bash scripts/gates.sh              everything
#   bash scripts/gates.sh STEP...      only the steps whose names start with one of these, as `truth` or `test-flow
#                                      bundles`. A step that runs a program builds it first.
#
# It exits 0 when every step asked for ran to its end and passed, 1 when one did not, and 2 when a name is no step's or
# it cannot run at all. cyrius builds share lib/ and build/, so they run one after another; what they built runs all at
# once, beside coverage, which builds in a copy of the tree. A program that has not ended after GATES_LIMIT seconds,
# 1200 unless that is set, is stopped and has failed.
set -u
cd "$(dirname "$0")/.." || exit 2
OUT=build/gates
SOURCES='src/*.cyr tests/*.cyr tests/*.?cyr docs/examples/*.cyr'
PARTS=("$@")
# What was asked for, what failed, and what runs beside the rest as `pid name`. They are kept here and not in files,
# which a full disk loses.
ASKED=() FAILED=() RUNNING=()
LIMIT=${GATES_LIMIT:-1200}
export WINEDEBUG=-all CYRIUS_TEST_TIMEOUT=$LIMIT            # the programs that cyrius runs itself have 300 s else
ulimit -c 0                                                 # no core files from a crash under qemu

can_write() { echo ok > "$OUT/writable" && [ "$(cat "$OUT/writable")" = ok ]; }
complain() { # complain <what> [its log] : with the lines that say FAIL or OVER and the last one, or else the log's end
    local log lines
    echo "FAILED  $1"
    [ -n "${2:-}" ] || return 0
    log=$(cat "$2")
    lines=$(grep -a -m 8 -A 1 -E 'FAIL|^OVER' <<< "$log" && tail -1 <<< "$log") || lines=$(tail -15 <<< "$log")
    sed 's/^/    | /' <<< "$lines"
} >&2
stop_if_failed() {
    [ ${#FAILED[@]} -gt 0 ] || return 0
    echo "=== failed:"
    printf '%s\n' "${FAILED[@]}"
    exit 1
}
wanted() {
    [ ${#PARTS[@]} -eq 0 ] && return 0
    local p with
    for p in "${PARTS[@]}"; do
        [[ $1 == "$p"* ]] && return 0
        case $1 in
            build-truth-*) [[ truth == "$p"* ]] && return 0 ;;
            build-fuzz-*) [[ ${1#build-} == "$p"* ]] && return 0 ;;
            build-logging-*)
                for with in '' loud- off-; do [[ test-logging-$with${1##*-} == "$p"* ]] && return 0; done ;;
            build-*) [[ test-${1#build-} == "$p"* ]] && return 0 ;;
        esac
    done
    return 1
}
run() { # run <name> <pattern its output must have> <command...> : 1 unless it passes
    local name=$1 pattern=$2 log=$OUT/$1.log t=$SECONDS warned rc
    shift 2
    "$@" > "$log" 2>&1; rc=$?
    if [ $rc -ne 0 ]; then
        case $rc in
            124 | 137) complain "$name: stopped, or no end after $LIMIT s" "$log" ;;
            *) complain "$name: exit code $rc" "$log" ;;
        esac
        return 1
    fi
    if ! grep -qE "$pattern" "$log"; then
        complain "$name: nothing matches /$pattern/" "$log"
        return 1
    fi
    # The first warning of a build stands behind `compile SOURCE -> PROGRAM [x86_64] ` on its line.
    warned=$(grep -E '(^|[])] )(warning|error)[:(]' "$log" | grep -v 'large static data')
    if [ -n "$warned" ]; then
        complain "$name: warnings" <(echo "$warned")
        return 1
    fi
    echo "ok      $name ($((SECONDS - t)) s)"
}
step() { # one step, to its end
    wanted "$1" || return 0
    ASKED+=("$1")
    run "$@" || FAILED+=("$1")
}
later() { # one that runs beside the others, until wait_for_all
    wanted "$1" || return 0
    ASKED+=("$1")
    run "$@" &
    RUNNING+=("$! $1")
}
wait_for_all() { # one that is killed has failed too
    local job rc
    for job in "${RUNNING[@]}"; do
        wait "${job%% *}"; rc=$?
        [ $rc -ne 0 ] || continue
        [ $rc -eq 1 ] || complain "${job#* }: the step was killed, exit code $rc"
        FAILED+=("${job#* }")
    done
    RUNNING=()
}
flag() { case $1 in arm) echo --aarch64 ;; win) echo --win ;; esac; }
limited() { timeout -k 10 "$LIMIT" "$@"; } # limited <command...> : 124 or 137 when it had to be stopped
target() { # target <x86|arm|win> <program> : runs it
    case $1 in x86) limited "$2" ;; arm) limited qemu-aarch64 "$2" ;; win) under_wine "$2" ;; esac
}
logs() { PAVAN_LOG=$1 target "${@:2}"; } # logs <what PAVAN_LOG says> <target> <program> : the same
# Now and then, most often on a busy machine, wine loses all that a program printed and still exits 0, or loses its own
# server, which it calls a client error, before the program prints. Every program here prints, so such a run says
# nothing about it: it is run once more, and the gate says so at the end. Any other result stands as it is.
under_wine() {
    local rc
    limited wine "$1" > "$1.out" 2> "$1.err"; rc=$?
    if [ ! -s "$1.out" ] && { [ $rc -eq 0 ] || grep -q '^wine client error:' "$1.err"; }; then
        basename "$1" >> "$OUT/lost"
        limited wine "$1" > "$1.out" 2> "$1.err"; rc=$?
    fi
    cat "$1.err" >&2
    cat "$1.out"
    return $rc
}

# ── the lists that have to agree ──────────────────────────────────────────────────────────────────────────────────────

modules() { # every file of src/ but main.cyr is in one of the bundles that cyrius.cyml lists
    diff <(ls src/*.cyr | grep -vx src/main.cyr | LC_ALL=C sort) \
        <(sed -n '/^\[lib/,/^\]/p' cyrius.cyml | sed 's/#.*//' | grep -o 'src/[^"]*' | LC_ALL=C sort) && echo clean
}
version() { # the documents tell a program to depend on this version, and on the partners' that cyrius.cyml names
    local v partner tag f rc=0
    v=$(tr -d '[:space:]' < VERSION)
    for f in README.md docs/guides/getting-started.md docs/guides/bridges.md; do
        [ "$(tags "$f" pavan)" = "$v" ] || { echo "$f asks for pavan $(tags "$f" pavan) and VERSION is $v"; rc=1; }
    done
    while read -r partner f; do
        tag=$(sed -n '/^\[deps\.'"$partner"'\]/,/^tag = /s/^tag = "\(.*\)".*/\1/p' cyrius.cyml)
        [ "$(tags "$f" "$partner")" = "$tag" ] && continue
        echo "$f asks for $partner $(tags "$f" "$partner") and cyrius.cyml for $tag"
        rc=1
    done <<< 'pravash docs/guides/getting-started.md
impetus docs/guides/bridges.md'
    [ $rc -ne 0 ] || echo clean
    return $rc
}
tags() { # tags <document> <library> : the tags the document's manifests give it
    grep -A1 "^git = \".*/$2.git\"" "$1" | sed -n 's/^tag = "\(.*\)"$/\1/p' | sort -u | paste -sd ' '
}
results() { # a public function without #must_use returns 0, or what another without it does: nothing to look at
    awk 'FNR == 1 { name = ""; marked = 0 }
        /^#must_use$/ { marked = 1 }
        /^fn / { name = $2; sub(/\(.*/, "", name); if (marked) name = ""; else plain[name]; marked = 0 }
        /^}/ { name = "" }
        name != "" {                                              # every return, those of the helpers too
            line = $0; sub(/#.*/, "", line)
            while (match(line, /return [^;(]*/)) {
                what = substr(line, RSTART + 7, RLENGTH - 7); line = substr(line, RSTART + RLENGTH)
                if (what !~ /^(0|PAVAN_ERR_NONE)$/) says[name, what]
            }
        }
        END {
            do {                                                  # what returns a code by way of a helper has one too
                more = 0
                for (pair in says) {
                    split(pair, of, SUBSEP)
                    if (of[1] in plain && !(of[2] in plain)) { delete plain[of[1]]; why[of[1]] = of[2]; more = 1 }
                }
            } while (more)
            delete why["pavan_error_set"]; delete why["pavan_log_init"]      # the code it was given, the level it chose
            for (name in why) if (name ~ /^pavan_/) { print name " returns " why[name]; bad = 1 }
            if (bad) print "and lacks #must_use"; else print "clean"
            exit bad
        }' src/*.cyr
}
format() { cyrius fmt --check $SOURCES && echo clean; }
lint() { # what cyrlint says, but for the lines it has for a file without a warning
    local said
    said=$(cyrius lint --strict $SOURCES 2>&1) && { echo clean; return 0; }
    awk '/^=== /{file = $0; next}
        / total$/{file = ""}
        !/^0 (untracked deferrals|warnings)$/{if (file) print file; file = ""; print}' <<< "$said"
    return 1
}
# --check also builds each bundle by itself but for the names of the library it stands on; the examples build them all
# with those.
bundles() { # each bundle of cyrius.cyml is current, or what distlib says is wrong with one
    local said b rc=0
    said=$(cyrius distlib --check 2>&1) || { grep -E 'STALE|error:' <<< "$said" || echo "$said"; return 1; }
    for b in pavan $(sed -n 's/^\[lib\.\(.*\)\]$/pavan-\1/p' cyrius.cyml); do
        grep -qx "  current: dist/$b.cyr" <<< "$said" || { echo "nothing is said of dist/$b.cyr"; rc=1; }
    done
    echo "$said"
    return $rc
}
reached() { # the fuzz harness enters every public function, but for the one that only a build with -D PAVAN_LOGGING has
    limited "$OUT/fuzz-reach" || return 1
    comm -23 <(sed -n 's/^fn \(pavan_[a-z0-9_]*\).*/\1/p' src/*.cyr | grep -vx pavan_log_init | LC_ALL=C sort) \
        <(awk '$1 > 0 {print $3}' "$OUT/reached.txt" | LC_ALL=C sort -u) > "$OUT/missed.txt" || return 1
    [ ! -s "$OUT/missed.txt" ] || { echo "tests/pavan.fcyr never calls:"; cat "$OUT/missed.txt"; return 1; }
    echo "every public function is called"
}
in_a_copy() { # in_a_copy <command...> : runs it in a tree of its own, whose lib/ and build/ no other build uses
    local tree=$OUT/copy rc
    rm -rf "$tree" && mkdir -p "$tree/docs" && cp -a cyrius.cyml cyrius.lock VERSION lib src tests dist "$tree" \
        && cp -a docs/examples "$tree/docs" || return 1
    (cd "$tree" && "$@"); rc=$?
    rm -rf "$tree"
    return $rc
}

mkdir -p "$OUT" && can_write || { echo "=== cannot write to $OUT"; exit 2; }
rm -f "$OUT"/*.log "$OUT/lost" "$OUT/deps.before"
if [ ${#PARTS[@]} -eq 0 ]; then
    for tool in cyrius qemu-aarch64 wine python3; do
        command -v "$tool" > /dev/null || { echo "=== gates.sh needs $tool"; exit 2; }
    done
fi
suites=()
for f in tests/*.tcyr; do suites+=("$(basename "$f" .tcyr)"); done
examples=()
for f in docs/examples/*.cyr; do examples+=("$(basename "$f" .cyr)"); done

# A build that resolves dependencies writes lib/ again, so the lock is looked at first and compared at the end.
sha256sum cyrius.lock $(find lib -type f | sort) > "$OUT/deps.before"
step lock '^2 deps resolved$' cyrius deps --locked --features cfd,physics
stop_if_failed
step modules '^clean$' modules
step version '^clean$' version
step results '^clean$' results
step constants 'is current$' python3 -B scripts/oracle/gen.py --check
step format '^clean$' format
step lint '^clean$' lint
step bundles '^  current: dist/pavan-physics.cyr$' bundles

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
# `cyrius fuzz --poison=ab --bounds` in two halves, which run beside each other: the harness with its blocks filled with
# one byte, and with another. The third is one that counts which functions it enters.
step build-fuzz-a '^OK' env CYRIUS_POISON=1 cyrius build --bounds tests/pavan.fcyr "$OUT/fuzz-a"
step build-fuzz-b '^OK' env CYRIUS_POISON=1 cyrius build --bounds -D CYRIUS_POISON_B tests/pavan.fcyr "$OUT/fuzz-b"
rm -f "$OUT/reached.txt"
step build-fuzz-reach '^OK' env CYRIUS_COVERAGE=1 CYRIUS_COVERAGE_FILE="$OUT/reached.txt" \
    cyrius build tests/pavan.fcyr "$OUT/fuzz-reach"
stop_if_failed

# Once built, everything runs at the same time. truth.py runs the three programs, then judges on every core.
for t in x86 arm win; do
    e=; [ $t = win ] && e=.exe
    for s in "${suites[@]}"; do
        later "test-$s-$t" '^[1-9][0-9]* passed, 0 failed' target $t "$OUT/$s-$t$e"
    done
    for s in "${examples[@]}"; do
        later "test-example-$s-$t" '.' target $t "$OUT/example-$s-$t$e"
    done
done
later fuzz-a '; 0 promises broken; ' target x86 "$OUT/fuzz-a"
later fuzz-b '; 0 promises broken; ' target x86 "$OUT/fuzz-b"
later fuzz-reach '^every public function is called$' reached
later coverage 'Functions executed' in_a_copy cyrius coverage --exec --min 100
later truth ' on 3 target\(s\), .* of K = 16$' \
    limited python3 -B scripts/oracle/truth.py --table "$OUT/truth-x86" "$OUT/truth-arm" "$OUT/truth-win.exe"
wait_for_all
# The logging suite again, with a PAVAN_LOG that pavan does not understand, which it warns of, and with one that it
# does. Not beside each other: under wine every run of a program writes the same file.
for t in x86 arm win; do
    e=; [ $t = win ] && e=.exe
    step "test-logging-loud-$t" '^=== a PAVAN_LOG that is not understood ===' logs loud $t "$OUT/logging-$t$e"
    step "test-logging-off-$t" '^[1-9][0-9]* passed, 0 failed' logs off $t "$OUT/logging-$t$e"
done
[ ! -s "$OUT/lost" ] \
    || echo "note    wine lost its server or the output of $(sort "$OUT/lost" | tr '\n' ' ')and ran each again"
# The same words from each target. A run that failed is named already.
for s in "${ASKED[@]}"; do
    [[ $s == test-*-x86 ]] || continue
    for t in arm win; do
        [[ " ${ASKED[*]} " == *" ${s%-x86}-$t "* ]] || continue
        [[ " ${FAILED[*]} " != *" $s "* && " ${FAILED[*]} " != *" ${s%-x86}-$t "* ]] || continue
        differs=$(diff -a "$OUT/$s.log" <(tr -d '\r' < "$OUT/${s%-x86}-$t.log")) && continue
        complain "${s%-x86}: $t says something else" <(head -6 <<< "$differs")
        FAILED+=("${s%-x86}: $t says something else")
    done
done
# And from both fills: else memory that nobody wrote is in a result.
if [[ " ${ASKED[*]} " == *' fuzz-a fuzz-b '* && " ${FAILED[*]} " != *' fuzz-'[ab]' '* ]] \
    && ! differs=$(diff -a "$OUT/fuzz-a.log" "$OUT/fuzz-b.log"); then
    complain "fuzz: another fill of fresh blocks gives another result" <(head -6 <<< "$differs")
    FAILED+=("fuzz: another fill of fresh blocks gives another result")
fi

for s in tests/*.bcyr; do
    step "bench-$(basename "$s" .bcyr)" '^=== [1-9][0-9]* passed, 0 failed ===$' cyrius bench "$s"
done
if ! sha256sum --quiet -c "$OUT/deps.before" > "$OUT/deps.log" 2>&1; then
    complain "lib/ or cyrius.lock changed during the run" "$OUT/deps.log"
    FAILED+=("lib/ or cyrius.lock changed during the run")
fi
can_write || FAILED+=("$OUT cannot be written to any more: the logs may be cut short")
stop_if_failed
for p in "${PARTS[@]}"; do
    [[ " ${ASKED[*]}" == *" $p"* ]] || { echo "=== no step's name starts with '$p'"; exit 2; }
done
if [ ${#PARTS[@]} -eq 0 ]; then
    echo "=== every gate passed ($SECONDS s)"
else
    echo "=== passed: ${PARTS[*]} ($SECONDS s)"
fi
