#!/usr/bin/env bash
# Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
# SPDX-License-Identifier: BSD-2-Clause

# Every libzdock test, from the unit suites to the full-corpus checks, in
# one run with one results folder. See tools/parity/README.md ("Running
# everything").
#
#   tools/parity/run_all.sh [--data DIR] [--results DIR] [--jobs N]
#       [--quick] [--only STAGE[,STAGE...]] [--skip STAGE[,STAGE...]]
#       [--output-root DIR]
#
# Stages, in order:
#   suite      tools/test-all.sh: C++ suite, Python tests and checks, the
#              Rust crate (fmt, clippy, tests incl. the differential fuzz)
#   build      the parity binaries (compare_parsers, zstdio, the Rust
#              dump), copied into <results>/bin so later builds in the
#              checkout cannot change a running stage
#   verify     snapshot.py verify: the frozen legacy snapshot is intact
#   legacy     snapshot.py compare: the C++ parser against the legacy
#              (bb0032c) output, with its expected difference classes
#   rust       rust_parity.py: the Rust record layer against the C++ one,
#              byte for byte, both dump modes, every snapshot file
#   fuzz       rust_fuzz.py: mutated files through both, 4 seeds
#   gemmi      gemmi_check.py: our atom parsing against gemmi, an
#              independent reader (needs uv; gemmi is fetched pinned)
#   tools      tools_corpus.py: the seven Rust tools against the C++ ones
#              on every production job output (--output-root, default
#              $ZDOCK_OUTPUT, else /zdockdata/output; skipped without it)
#
# --data holds legacy-snapshot/ (default: $ZDOCK_TESTS, else
# /zdockdata/tests/libzdock). --results defaults to
# <data>/results/<UTC date>-<commit>. --quick limits the corpus stages to
# 2000 files, the fuzz to 1000 files a seed and tools to 500 jobs. Exit
# status: 0 when every stage that ran passed.
set -uo pipefail

repo=$(cd "$(dirname "$0")/../.." && pwd)
data=${ZDOCK_TESTS:-/zdockdata/tests/libzdock}
results=""
jobs=$(( $(nproc) > 4 ? $(nproc) - 2 : 2 ))
quick=0
only=""
skip=""
gemmi_version=0.7.5
output_root=${ZDOCK_OUTPUT:-/zdockdata/output}
stages=(suite build verify legacy rust fuzz gemmi tools)

usage() { sed -n '5,35p' "$0" | sed 's/^# \{0,1\}//'; exit 2; }
while [ $# -gt 0 ]; do
    case "$1" in
    --data) data=$2; shift 2 ;;
    --results) results=$2; shift 2 ;;
    --jobs) jobs=$2; shift 2 ;;
    --quick) quick=1; shift ;;
    --only) only=$2; shift 2 ;;
    --skip) skip=$2; shift 2 ;;
    --output-root) output_root=$2; shift 2 ;;
    -h | --help) usage ;;
    *) echo "unknown option: $1" >&2; usage ;;
    esac
done

commit=$(git -C "$repo" rev-parse --short=12 HEAD)
dirty=$(git -C "$repo" status --porcelain --untracked-files=no | head -c1)
snap=$data/legacy-snapshot
results=${results:-$data/results/$(date -u +%Y%m%d-%H%M%S)-$commit${dirty:+-dirty}}
mkdir -p "$results/bin" || exit 2
summary=$results/summary.txt
limit=()
fuzz_files=10000
tool_jobs=()
if [ "$quick" = 1 ]; then
    limit=(--max-files 2000)
    fuzz_files=1000
    tool_jobs=(--max-jobs 500)
fi

{
    echo "libzdock tests: commit $commit${dirty:+ (uncommitted changes)}"
    echo "branch $(git -C "$repo" rev-parse --abbrev-ref HEAD), host $(hostname), $(date -u '+%F %T UTC')"
    echo "data $data, jobs $jobs${limit:+, quick}"
} | tee "$summary"
git -C "$repo" diff HEAD > "$results/uncommitted.diff"
[ -s "$results/uncommitted.diff" ] || rm -f "$results/uncommitted.diff"

wanted() {
    if [ -n "$only" ]; then
        [[ ",$only," == *",$1,"* ]] || return 1
    fi
    [[ ",$skip," != *",$1,"* ]]
}

failed=0
run() {  # run <stage> <command...>: log, time and record one stage
    local stage=$1; shift
    wanted "$stage" || return 0
    local start=$SECONDS
    printf '%-7s ' "$stage" | tee -a "$summary"
    "$@" > "$results/$stage.log" 2>&1
    case $? in
    0) echo "PASS  $(( SECONDS - start ))s" | tee -a "$summary" ;;
    3) echo "SKIP  ($(tail -n 1 "$results/$stage.log"))" | tee -a "$summary" ;;
    *) echo "FAIL  $(( SECONDS - start ))s  (see $stage.log)" | tee -a "$summary"
       failed=1 ;;
    esac
}

bin=$results/bin
build() {  # an explicit chain: set -e is off inside run's if
    make -C "$repo" -s compare-parsers zstdio &&
        (cd "$repo/rust" && cargo build --locked --release --example dump_json) &&
        cp "$repo/bin/compare_parsers" "$repo/bin/zstdio" \
            "$repo/rust/target/release/examples/dump_json" "$bin/" &&
        "$bin/compare_parsers" --dump-json "$repo/test/data/record_fixtures.pdb" >/dev/null &&
        build_tools
}
tool_names=(centroids constraints createlig createmultimer pruning zdsplit zdunsplit)
build_tools() {  # both builds of the seven tools, into <results>/bin/{cxx,rust}
    make -C "$repo" -s -j"$jobs" all BIN_DIR="$bin/cxx" OBJ_DIR="$results/build" \
        LIB_DIR="$results/build/lib" &&
        (cd "$repo/rust" && cargo build --locked --release --bins) &&
        mkdir -p "$bin/rust" &&
        for t in "${tool_names[@]}"; do
            cp "$repo/rust/target/release/$t" "$bin/rust/" || return 1
        done
}
need_bin() {  # corpus stages need the frozen binaries
    [ -x "$bin/compare_parsers" ] && [ -x "$bin/dump_json" ] && [ -x "$bin/zstdio" ] \
        || { echo "no binaries in $bin: run the build stage"; return 1; }
}
need_snapshot() {
    [ -f "$snap/manifest.json" ] || { echo "no snapshot at $snap"; return 1; }
}
verify() {
    need_bin && need_snapshot &&
        python3 "$repo/tools/parity/snapshot.py" verify --snapshot "$snap" --zstdio "$bin/zstdio"
}
legacy() {
    if [ "$quick" = 1 ]; then
        echo "not run with --quick (snapshot.py compare has no file limit)"
        return 3
    fi
    need_bin && need_snapshot || return 1
    python3 "$repo/tools/parity/snapshot.py" compare --snapshot "$snap" \
        --binary "$bin/compare_parsers" --zstdio "$bin/zstdio" --jobs "$jobs"
}
rust() {
    need_bin && need_snapshot &&
        python3 "$repo/tools/parity/rust_parity.py" --snapshot "$snap" \
            --output "$results/rust" --cpp "$bin/compare_parsers" \
            --rust "$bin/dump_json" --zstdio "$bin/zstdio" --jobs "$jobs" "${limit[@]}"
}
fuzz() {
    need_bin || return 1
    local seed status=0 per=$(( jobs / 4 > 0 ? jobs / 4 : 1 ))
    for seed in 1 2 3 4; do
        python3 "$repo/tools/parity/rust_fuzz.py" --output "$results/fuzz-$seed" \
            --files "$fuzz_files" --seed "$seed" --jobs "$per" \
            --cpp "$bin/compare_parsers" --rust "$bin/dump_json" &
    done
    for seed in 1 2 3 4; do wait -n || status=1; done
    return $status
}
gemmi() {
    need_bin && need_snapshot || return 1
    uv run --no-project --with "gemmi==$gemmi_version" python -I \
        "$repo/tools/parity/gemmi_check.py" --snapshot "$snap" \
        --output "$results/gemmi" --binary "$bin/compare_parsers" \
        --zstdio "$bin/zstdio" --jobs "$jobs" "${limit[@]}"
}

tools() {
    if [ ! -d "$output_root" ]; then
        echo "no job outputs at $output_root"
        return 3
    fi
    [ -x "$bin/cxx/createlig" ] && [ -x "$bin/rust/createlig" ] \
        || { echo "no tools in $bin: run the build stage"; return 1; }
    python3 "$repo/tools/parity/tools_corpus.py" --root "$output_root" \
        --cxx "$bin/cxx" --rust "$bin/rust" --output "$results/tools" \
        --jobs "$jobs" "${tool_jobs[@]}"
}

for stage in "${stages[@]}"; do
    case "$stage" in
    suite) run suite "$repo/tools/test-all.sh" ;;
    build) run build build ;;
    *) run "$stage" "$stage" ;;
    esac
done

if [ "$failed" = 0 ]; then
    echo "ALL PASSED  results: $results" | tee -a "$summary"
else
    echo "FAILURES  results: $results" | tee -a "$summary"
fi
exit $failed
