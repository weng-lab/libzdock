<!--
Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
SPDX-License-Identifier: BSD-2-Clause
-->

# Parity and corpus tests

## Running everything

```console
tools/parity/run_all.sh                 # every stage, full corpus
tools/parity/run_all.sh --quick         # corpus stages on 2000 files
tools/parity/run_all.sh --only rust,gemmi --jobs 24
```

| Stage | What it checks | Passes when |
|-------|----------------|-------------|
| `suite` | `tools/test-all.sh`: C++ suite, Python tests and checks, Rust fmt/clippy/tests (incl. the line-level differential fuzz) | all green |
| `build` | builds `compare_parsers`, `zstdio`, the Rust `dump_json` and copies them into `<results>/bin` (later builds in the checkout cannot change a running stage) | built |
| `verify` | `snapshot.py verify`: the frozen legacy snapshot is intact | every chunk and file matches the manifest |
| `legacy` | `snapshot.py compare`: the C++ parser against the legacy (bb0032c) output | only the expected classes (ZDATOM clamp, v5 tokens, salvage gains) |
| `rust` | `rust_parity.py`: the Rust record layer against the C++ one on every snapshot file, `--dump-json` and `--dump-atoms` | byte-identical |
| `fuzz` | `rust_fuzz.py`: mutated files (seeds weighted by record kind, PDBRUN switches) through both, 4 seeds | byte-identical |
| `gemmi` | `gemmi_check.py`: our atom fields against [gemmi](https://gemmi.readthedocs.io/), an independent reader (pinned, fetched by `uv`) | no unexpected differences |
| `tools` | `tools_corpus.py`: the seven Rust tools against the C++ ones on every job of `/zdockdata/output` (`--output-root`), run from the job folder as the server runs them: the server's calls, complexes, all records, pruning, splitting, and a constraints filter drawn from the job's own atoms | same status, errors, files and bytes (coordinates may differ in the last digit) |

Agreement between the legacy parser, the C++ rewrite and the Rust port shows
the ports are faithful, not that they are right: a bug all three share passes
`legacy`, `rust` and `fuzz`. `gemmi` is the outside check. A difference there
is a question for the PDB format spec, settled per class; known format
extensions are counted as `expected:*`:

- `expected:resname-col21`: a 4-character residue name in columns 18-21; we
  keep it, gemmi reads column 21 as part of a 2-character chain.
- `expected:nonstandard-charge`, `expected:unknown-element`: the element and
  charge columns hold something else (PDBQT files put AutoDock atom types
  there); we keep the text, gemmi drops the charge and reads the element as X.
- `expected:gemmi-refuses-charge` (per file): text that is no charge in
  columns 79-80 makes gemmi refuse the whole file; we keep the text.
- `expected:mmcif-file` (per file): an mmCIF file uploaded as PDB; gemmi
  refuses it, our parser reads its ATOM rows as garbage atoms. The website
  refuses mmCIF uploads since 2026-12-05.
- `expected:star-coordinates` (per file): coordinates printed as `*****`
  (too wide for the column); we refuse those atoms, gemmi reads the stars as
  0.
- `expected:read-past-end` (per file): gemmi stops at the first `END`; we
  read on, as legacy did, so structures pasted after an `END` are read too.
  The atoms before the `END` are still compared.

Blank occupancy / B-factor columns are not compared (we store 0, as legacy
did; gemmi its defaults 1.0 / 20.0).

The dumps behind these checks: `bin/compare_parsers --dump-json <file>` (every
record, its type, text and every parsed field) and `--dump-atoms <file>` (one
JSON array per ATOM/HETATM/SIGATM record with every atom field, ZDATOM
records' standard fields included); `rust/examples/dump_json.rs` emits the
same from the Rust crate.

### Data and results

The data lives outside git, on CephFS: `/zdockdata/tests/libzdock` (override
with `--data` or `$ZDOCK_TESTS`).

```
/zdockdata/tests/libzdock/
  README.md
  legacy-snapshot/      frozen bb0032c output of the 78,188-file corpus (snapshot.py)
  baseline/             the bb0032c baseline dump binary and its build notes
  results/<UTC date>-<commit>[-dirty]/
      summary.txt       one line per stage: PASS/FAIL, seconds
      <stage>.log       each stage's full output
      bin/              the exact binaries the run used
      uncommitted.diff  when the checkout had changes
      rust/ fuzz-N/ gemmi/ tools/   per-stage details (summary.json,
                        differing files; tools/differences.jsonl)
  archive/              earlier one-off runs (2026-11-05 parity runs, the
                        2026-12-05 tool-by-tool merge check, plant probe)
```

The `tools` stage needs the job outputs (`/zdockdata/output`, mounted on
jumpy and zdock-shell) and takes about two hours on 48 cores for all 41,531
jobs, most of it pruning; with `--quick` it samples 500. First full run
(2026-12-05, `results/20261205-230113-tools-f13216fa4cde`): 293,773
commands, every one identical between the builds.

Needs: a C++17 compiler, GNU make, libzstd headers (`zstdio`), the pinned Rust
toolchain, Python 3 and `uv` (for `gemmi` and the Python suites).

# Remote parity-harness runs

How to run the legacy-vs-modern parser comparison (`tools/compare_parsers.cpp`,
the `compare-parsers` make target) over corpora far too large for one local
invocation — hundreds of thousands of PDB files — on another server, and how
to bring the results back for analysis.

## One-time setup

1. Build the bundle from this repository:

   ```console
   tools/parity/make_bundle.sh
   ```

   This writes `libzdock-parity-bundle-<commit>-<date>.tar.gz` (~25 MB): the
   full source tree including the pinned `contrib/` submodule checkouts and
   the `tools/parity/` scripts, with build output and caches excluded.

2. Copy it to the server that holds the corpus and unpack:

   ```console
   scp libzdock-parity-bundle-*.tar.gz server:~/
   ssh server
   tar xzf libzdock-parity-bundle-*.tar.gz && cd libzdock
   ```

## Remote run

The server needs only a C++ toolchain, GNU make, and Python 3 (stdlib only).

```console
make compare-parsers
python3 tools/parity/run_parity.py --input /path/to/input \
    --output /path/to/parity-results --compress
```

What the runner does: enumerates the input tree (`*.pdb` by default) in
sorted order, writes shard file lists (`--shard-size`, default 2000 files),
runs one harness process per shard across `--jobs` workers, and stores each
shard's summary, mismatch report, and exit status under the output
directory, plus a `manifest.json` (host, tool commit, binary SHA-256) and an
aggregated `summary.json`. An interrupted run resumes with `--resume` on the
same output directory (it reuses the original shard lists verbatim, so a
different `--shard-size` on resume cannot split already-recorded shards).
`--baseline <exe>` runs the optional bb0032c
comparison; `--quiet` drops per-line reports (counters only).

Mismatch reports are plain text with relative paths and can be large
(~3 MB per million lines on the local corpus); `--compress` archives the
output directory to `<output>.tar.gz` for the trip back.

## Copy back and analyze

```console
scp server:~/parity-results-*.tar.gz .
tar xzf parity-results-*.tar.gz
python3 tools/parity/merge_parity.py parity-results-<stamp>
```

The merge deduplicates every per-line report into normalized signatures
(record kind plus first-divergence column, digits masked), so millions of
reports collapse into the handful of underlying bugs; it writes
`merged.json` and prints the top signatures with one example location each.

After fixing parser bugs and re-running the corpus remotely, compare runs:

```console
python3 tools/parity/merge_parity.py --compare old/merged.json new/merged.json
```

This prints counter deltas and per-signature improvements/new introductions;
a nonzero exit means new or worsened signatures appeared.

## Output layout

| File | Contents |
| ---- | -------- |
| `manifest.json` | host, tool commit, binary SHA-256, options, file count |
| `summary.json` | aggregated counters, shard statuses, error list |
| `shards/shard-NNNNN.list` | input paths (relative) given to that shard |
| `shards/shard-NNNNN.summary.txt` | the harness summary line |
| `shards/shard-NNNNN.mismatches.log` | per-line mismatch reports (stderr) |
| `shards/shard-NNNNN.status.json` | exit code, seconds, parsed counters |
| `merged.json` | written locally by `merge_parity.py` |

Exit codes of the runner: 0 = all shards ran, 1 = shard errors, 2 = usage or
setup error, 130 = interrupted (resumable). Results stay out of the
repository, matching the rewrite plan's rule that mismatch reports are not
committed.

## Legacy output snapshot (`snapshot.py`)

The legacy libpdb++ parser is being retired; its frozen output keeps the
parity checks runnable after removal. The snapshot lives outside the
repository — `/zdockdata/tests/libzdock/legacy-snapshot` on CephFS
(`parity-private/legacy-snapshot/` at first) — and never enters git.

One-time build: the snapshot's dump side is the bb0032c parser (tag
`legacy-final`), built out-of-tree against a bb0032c worktree with a
small generated meta header (commit, flags, harness version):

```console
git worktree add /path/bb0032c legacy-final
git -C /path/bb0032c submodule update --init --recursive
make -C /path/bb0032c all
printf '#define HARNESS_COMMIT "legacy-final (bb0032c)"\n#define HARNESS_FLAGS "-O2 -std=c++14"\n#define HARNESS_VERSION "<harness commit>"\n' > /path/harness_meta.h
g++ -O2 -std=c++14 -Wall -Wextra -pedantic -include /path/harness_meta.h \
    -I/path/bb0032c/contrib/eigen -I/path/bb0032c/include \
    tools/compare_parsers_dump.cpp /path/bb0032c/lib/libzdock.a \
    -o /path/baseline_dump
make zstdio   # the zstd stream filter (uses the system libzstd)
```

Generate — run the bb0032c dump over the corpus and freeze its records
(zstd-compressed JSON Lines; ~1 GiB chunks that never split an input
file; each chunk written to a temporary name and renamed when complete,
so an interrupted run never leaves a partial chunk that looks finished;
a manifest lists every chunk's SHA-256/size/record count and every
input file's path/hash/chunk, all paths relative to the snapshot
directory, plus the dump's commit, compiler, flags, and harness
version):

```console
python3 tools/parity/snapshot.py generate --input /corpus/input \
    --dump /path/baseline_dump --output /path/legacy-snapshot --jobs 4
```

Verify — re-hash every chunk and reconcile it against the manifest
(sizes, record and file counts, per-file paths and hashes), reporting
any chunk the manifest does not know about:

```console
python3 tools/parity/snapshot.py verify --snapshot /path/legacy-snapshot
```

Compare — check the modern parser against the snapshot **without
building any legacy code**: the frozen raw input lines are re-parsed by
the modern harness (`bin/compare_parsers --dump-json`), and every
difference is classified into the same expected-difference groups as
the live bb0032c comparison (the pinned pre-`fb720ad` ZDATOM 80-column
clamp, the pre-`ea22558` unbounded v5 USER token reads, and the
deliberate segid/element salvage gains). Parsed-field differences and
anything else are unexpected and fail the run. The compare is
self-sufficient — the live corpus is never touched, so the snapshot
stays valid when files move or vanish:

```console
python3 tools/parity/snapshot.py compare \
    --snapshot /path/legacy-snapshot --jobs 4
```

Exit codes for all three modes: 0 = success, 1 = mismatches or
verification failure, 2 = usage or setup error, 130 = interrupted
(generate leaves only `.tmp` partials and no manifest; remove the
output directory to restart).
