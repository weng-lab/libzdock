<!--
Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
SPDX-License-Identifier: BSD-2-Clause
-->

# libpdb++ Rewrite Plan

Target: replace the C-style string manipulation inside `libpdb++` with a modern,
class-based implementation, without changing observable behavior until each
change is explicitly pinned and validated.

Reference specification: [wwPDB File Format v3.3+](https://www.wwpdb.org/documentation/file-format)
(record-by-record column layouts). Upstream libpdb++ implements the Feb 1992
Brookhaven format plus PDBRUN 5/6 USER records and the zlab `ZDATOM` extension.

## Status

Work proceeds on branch `pdbcpprewrite`; this document is the living plan and
work log for that effort.

| Phase | State |
| ----- | ----- |
| 0 — Document and pin current behavior | Characterization suite complete: `test/pdb_records.cpp` (24 test cases; CRLF, zero-less charge, and continued-String behavior pinned) plus extended `test/formatting.cpp`; full suite green. Sanitizer baseline complete: the only remaining finding is the pinned AUTHOR misaligned `%2d` store; see the findings log |
| 1 — Restructure legacy code into classes | Complete: `FieldReader` (cbcd7aa), `FieldWriter` (a6968fc), `RecordClassifier` (fd078d3), and the `PdbFormat` read (97303e4) and write (b274b94) sides are extracted and committed; `PDB` is a thin shell over them and the varargs `PDB::sscanf`/`PDB::sprintf` remain as compatibility wrappers. Table mutations were verified to fail the suite, and parse/write throughput on a 172k-record replay stays within 20% of the pre-refactor baseline. The ZDATOM overrun and truncation were fixed on this branch (df7ab1d, fb720ad); see the release status below |
| 2 — New modern record class (C++17) | Complete: the `zdock::pdb::Record` class with typed payloads, column tables, and the shared fixed-format parser covers every record family; the corpus defects (563 text mismatches in 8 signatures) are fixed (c1103e9) and the wwPDB atom-tail salvage is decided corpus policy (32aa62b; see §4.2) |
| 3 — Adapter shim and consumer migration | Complete: every caller moved to the modern class (818ab23) -- `zdock::PDB` stores `zdock::pdb::Record` payloads, reads via `zdock::pdb::readRecordLine` + `Record::parse` with a caller-owned context, and the tools are byte-identical (verified against captured outputs); the planned `fromLegacy`/`toLegacy` shims were skipped as dead code -- the move was atomic and no consumer needed a bridge; the comparison harness runs against the out-of-tree bb0032c dump only (4bee3ba) |
| 4 — Cleanup, documentation, deprecation | Complete: the tests re-pinned to frozen canonical texts without the legacy parser (c045df4), and the legacy parser, union, fixed-width engines, classifier, stream reader, upstream header, and man page are retired with the global PDBRUN state (0639b5b); the pinned AUTHOR sanitizer finding left the tree with its code -- the sanitizer build is clean; the legacy output lives in the `legacy-final` tag and the frozen snapshot |

## Release and merge status

- **Unreleased fixes**: `master`, `v1.1.2`, and `v1.1.3` still carry both the
  ZDATOM record-buffer overrun (fixed here in df7ab1d) and the 80-column
  ZDATOM charge truncation (restored here in fb720ad). No backport to
  `master` for now: the old ZDOCK server is down.
- **Merge gates for this branch** (checked 2026-12-05, the z012 harness
  being retired):
  - The legacy snapshot compare (`tools/parity/snapshot.py compare`) over
    78,188 files and 219,219,231 records: 0 unexpected differences.
  - Every tool (`createlig` with `-c`, `-a` and several `-n`, `centroids`,
    `createmultimer` with `-a` and `-m`, `pruning`, `constraints`,
    `zdsplit` / `zdunsplit`) on 420 production jobs (150 ZDOCK, 120 ZDOCK
    with filtering, 150 M-ZDOCK), built from 224aab8 (before the 2026
    work), d3e3c78 (`master`, what production runs) and this branch. Every
    output differs from `master` only where a fix intends it: the restored
    81-82 column ZDATOM charge (the branch writes what 224aab8 wrote; 3.4
    million lines), M-ZDOCK copies that keep the monomer's atom serials
    instead of numbering on past 99999 into `*****` (one job with 115,400 atoms), and C2 M-ZDOCK and M-ZDOCK
    without `-r` in `pruning` and `constraints`, which fail before.
    `zdsplit` matches `master`; 224aab8 dropped the last partial chunk.
  - The C++ suite (also under ASan and UBSan), the Python tests and the
    Python checks pass; CI runs on pushes to this branch.
  - Still open before production uses this branch: a replay on the ZDOCK
    dev queue, since the restored charge columns change the complex files.
- **Pinned limit**: a charge too wide for the ZDATOM `%5.2f` field (input
  `-12.3`) renders as `*****` and the rendered line re-parses as UNKNOWN —
  the formatter's asterisk convention, pinned by the charge test.

Tooling notes:

- `compile_commands.json` is generated with `make clean && bear -- make -j4 all`
  so clangd can provide per-edit diagnostics during the rewrite; the file is
  generated output and is git-ignored.
- The characterization suite is developed batch by batch (one small group of
  record fixtures per edit, each batch built and run before the next) so
  hand-derived golden lines are verified against actual behavior immediately.

Characterization findings log (updated as batches complete):

- ANISOU/SIGUIJ: verified the writer emits five blanks between the residue
  sequence number and the first `u[0]` field (columns 27–31); an initial
  four-space hand derivation failed and was corrected. Round-trip confirmed.
- `%D` conversions right-justify continuation numbers with zero rendered as
  blanks, and no separator follows before text fields; canonical heads
  therefore carry more leading blanks than wwPDB examples (AUTHOR, KEYWDS,
  MDLTYP, TITLE, EXPDTA, OBSLTE, SPRSDE, SPLIT, TURN, TVECT).
- `%Ns` string fields strip trailing blanks on read, but several writers
  right-justify (`%Ns`): HELIX/SHEET/TURN ids, CMPONT residue names, and the
  68-character AGRDES/SYMDES/MTXDES/CMPDES texts. Round-trips are only stable
  in the right-justified canonical form. Fields written with `%-Ns` (ATOM /
  HETATM / ANISOU names, SEQRES) round-trip stably after right-trimming.
- The v5 `%-38s`-style conversions are precision (maximum length), not width;
  v5 CNAME/COLOR/GFX COLOR/GFX FONT/GFX LABEL emit unpadded text.
- v5 `GFX LABEL` quoting degenerates: the reader captures the quotes into the
  text and the writer re-wraps them, so each parse/format cycle adds one pair
  of quotes. Pinned as a one-cycle assertion.
- v5 `USER  DISTANCE` uses `%8.3f` (not the v6 `%9.3f`); v5 `ANGLE` carries
  the extra `which` field.
- Defect (fixed): the ZDATOM write layout is 82 columns but `chars()`
  formatted into an 81-byte static buffer — a two-byte overflow — before the
  result was clamped and truncated to 80 characters. The record buffer now
  accommodates the widest legacy layout, so no write passes its end while the
  output stays clamped to the 80-character record length (dropping the last
  two charge columns); the Phase 2 modern class must keep records bounded by
  construction. Regression test: the full-width ZDATOM case in
  `test/pdb_records.cpp`.
- Defect (sanitizer-confirmed): AUTHOR parsing stores the `%2d` continuation
  through `&author.continuation`, a `char` at union offset 70 — a misaligned
  4-byte store (UB) that only stays inside the union because larger members
  follow. The modern class must use correctly typed fields. A per-process
  UBSan sweep over every record type and PDBRUN version (full, name-only, and
  half-truncated lines; 298 isolated cases) confirms AUTHOR is the only
  record that triggers it, at both store sites: the strtol store
  (`FieldReader.cpp:53`) and the end-of-line default store
  (`FieldReader.cpp:40`, first exposed when the commit-4 parity fixture
  parsed a truncated AUTHOR through the legacy parser; the sweep's
  FieldReader-level walk stores into aligned locals and cannot see it).
- Defect (fixed): the v5 libc `sscanf` paths passed unbounded `%s`
  conversions — `USER  CNAME`/`USER  COLOR`/`USER  GFX COLOR` into 39-byte
  name/spec members and `USER  GFX FONT` into a 54-byte name — so a long
  whitespace-delimited token could overrun the member and the record object
  (AddressSanitizer stack-buffer-overflow, reachable through `operator>>`
  with a 201-byte write after a file set v5 mode with `USER  PDBRUN  5`).
  All four reads are now bounded to their destination size (`%38s`/`%53s`);
  long tokens truncate to the bound, the trailing numeric conversions no
  longer match and their members keep their defaults, and short-token
  behavior is unchanged (regression test in the characterization suite).
- Audit correction: the planned "CAVEAT `%4s` NUL one-past" quirk does not
  exist — `PName` is `char[5]` (verified by sizeof, a byte-level parse
  probe, and the original import), so `%4s` plus its NUL is an exact fit.
  The mechanical sizeof/alignof audit over every read-format conversion
  found no `%Ns` destination smaller than width + 1 and no int/double
  destination other than the pinned AUTHOR member.
- Column-table discipline (commit 6): every separator literal in a read
  format must be matched by its binder — the legacy formats carry
  literals *inside* residue groups (`%4s%c %4d%c` in HELIX, SSBOND,
  CMPONT), *between* groups (TER, OBSLTE, SPRSDE, SPLIT, REVDAT, AGGRGT,
  SEQRES), and *around* values, and an unmatched literal shifts every
  later field. The dangerous case is a shifted walk that still renders
  byte-identically (CMPONT's doubled separator spaces): text parity alone
  does not prove field parity, so the commit-6 tests compare payload
  fields against the legacy struct members, not just the rendered text.
- Write-style splits inside one family (commit 6): the description family
  reads identically but writes in two styles — FTNOTE and REMARK render
  `%3D` and a left-justified text while AGRDES, SYMDES, MTXDES, and
  CMPDES render a plain `%3d` and a right-justified 68-column text — and
  MODEL, REVDAT, OBSLTE, SPRSDE, and SPLIT need dual read/write tables
  because their read and write geometries differ. SHEET mixes `%4d` and
  `%4D` within one record, and the AGRDES-style text columns are
  right-justified on write while the other families' name columns are
  `%-4s` left-justified.
- Quirk (pinned): a failed standard ATOM parse partially writes occupancy
  from its first `%6f` field before the ZDATOM fallback runs, so ZDATOM
  records surface a leaked occupancy value.
- Quirk (pinned): the UNKNOWN junk fallback calls `sprintf(junk, "%72s", buf)`
  from inside a member function, so unqualified lookup resolves it to the
  custom `PDB::sprintf`, not libc — `%72s` right-aligns short lines and
  renders overlong lines as 72 overflow `*` characters (see the overlong-line
  test). The table-driven parser must keep calling `PDB::sprintf` here.
  Recorded for the closed TODOS.md stack-overflow item: the exact call path
  is `zdock::PDB::read_` → `libpdb::operator>>(std::istream&, PDB&)` →
  `PDB(const char*)` → `PdbFormat::parse` → `PdbFormat::setUnknown` →
  `PDB::sprintf` (the static member, `FieldWriter::writeString` at width 72
  → `overflow()` stars); `sprintf` resolves to `libpdb::PDB::sprintf` and
  never to libc `::sprintf`. A 300-character UNKNOWN line renders
  `UNKNOWN:  ??******??` and stays in bounds (verified by probe); the
  committed regression pin is sequence commit 0b in §4.2.
- `isalpha()` returns true for parsed CA atoms: parsed names are
  right-trimmed to `" CA"`, which matches the 5-byte comparison. Only
  hand-built blank-padded names fail it. (An earlier draft of this document
  claimed the opposite; the characterization suite corrected it.)
- `MODEL` reads its number from columns 7–14 (`%8d`) but writes `%5d` at
  columns 11–15; both parse to the same value, only the writer's form
  round-trips.

Agreed strategy (decisions locked at planning time):

| Decision        | Choice                                                            |
| --------------- | ----------------------------------------------------------------- |
| Migration style | Phased, with an adapter shim; `libpdb::PDB` stays compiling until consumers are migrated, then is deprecated |
| C++ standard    | C++17 for new code (default flag bump; remains CLI-overridable)   |
| Record scope    | Parity first (1992 format + PDBRUN 5/6 + ZDATOM); new wwPDB v3.3+ records are a follow-up phase |

## 0. Ground rules (from `$libzdock-project-principles`)

- GNU Make stays the only build system; Catch2 and Eigen stay pinned submodules.
- Native code builds warning-free with `-Wall -Wextra -pedantic` on GCC, Clang,
  and Apple Clang.
- Upstream-derived files (`src/libpdb++/*`, `include/pdb++.h`, `doc/man/pdb++.3`)
  MUST keep their UCFS notices verbatim; they are also excluded from pre-commit
  rewriting. New project-owned files carry the `copyright.txt` header.
- Fixed-size record formatting MUST be bounded; tests force truncation and
  maximum-width paths.
- Every commit keeps `make clean && make -j4 all && make cpp-test &&
  make python-test` green. Safety-sensitive steps also run ASan/UBSan.
- `$git-commit-hygiene` governs staging/committing; commit messages must pass
  `tools/check_commit_message.py`.

## 1. Current-state inventory

### 1.1 Files and responsibilities

| File                               | Responsibility |
| ---------------------------------- | -------------- |
| `include/pdb++.h`                  | `libpdb::PDB`: `RecordType` enum, union of ~70 C structs, static PDBRUN version state, `memcmp` equality |
| `src/libpdb++/pdb_read.cpp`        | `PDB(const char*)`: giant `switch` over `RecordType`, drives `PDB::sscanf` with `read_format.i` / `pdbrun{5,6}_read.i` format strings; `UNKNOWN` fallback; ATOM retried as ZDATOM |
| `src/libpdb++/pdb_chars.cpp`       | `chars()`: giant `switch` driving `PDB::sprintf` with `write_format.i` / `pdbrun{5,6}_write.i`; writes into a **function-local static buffer**; trims trailing spaces |
| `src/libpdb++/pdb_sscanf.cpp`      | Custom fixed-width `sscanf` (varargs): `%d`/`%f`/`%s`/`%c`/`%<w> ` fields, defaults on short lines, `-1` on mismatch |
| `src/libpdb++/pdb_sprntf.cpp`      | Custom fixed-width `sprintf` (varargs): overflow char `*`, zero/space fill, unbounded writes into caller buffer |
| `src/libpdb++/pdb_type.cpp`        | `getType` (first-4-chars dispatch), `getGfxType`, `gfxChars`, `pdbrun{5,6}Type`; defines the static `pdbrunInputVersion`/`pdbrunOutputVersion` globals |
| `src/libpdb++/pdb++.cpp`           | `type()` (`memset(this)` + occupancy default 1.0 for ATOM), `isalpha()`, `byteCmp` |
| `src/libpdb++/pdbinput.cpp`        | `operator>>`: `getline` into 4×`BufLen` buffer, then parse |

### 1.2 Consumers inside this repository

- `zdock::PDB` (`include/PDB.hpp`, `src/pdb/PDB.cpp`): holds
  `std::shared_ptr<libpdb::PDB>` records; builds the Eigen coordinate matrix,
  models, filters, and lookups; touches `record->atom.*` and `record->model.num`.
- CLI tools (`createlig`, `createmultimer`, `pruning`, `constraints`,
  `centroids`, `zdsplit`, `zdunsplit`) consume `zdock::PDB` and stream records
  via `operator<<` → `chars()`. Their text output is regression-checked, so
  record text must stay byte-identical.
- Tests: `test/pdb.cpp` (wrapper behavior), `test/formatting.cpp` (bounded
  v5 USER record output).

### 1.3 Semantic quirks to characterize (each becomes a test)

1. `chars()` returns a pointer to a function-local static: last call wins;
   not reentrant; two records' text cannot be held simultaneously.
2. `PDB::sscanf` fixed-width semantics: end-of-line yields defaults
   (0 / 0.0 / empty string / spaces) instead of failure; `nmatch` counts every
   started field, including ignored fields; mismatch returns `-1`.
   Truncated records therefore parse with defaults rather than falling back.
3. The `0 > sscanf(...)` guard only detects hard mismatches (`-1`), never
   missing trailing fields.
4. Unknown records are stored as `sprintf(junk, "%72s", buf)` — right-aligned
   in a 72-char field.
5. `USER_PDBRUN` parsing mutates the **global** `pdbrunInputVersion`; output
   version is mutated as a side effect of `chars()` on USER_PDBRUN. Version
   leaks across files, instances, and threads.
6. `type()` byte-clears the whole object, then defaults ATOM occupancy to 1.0.
7. Equality is `memcmp`-based, including `rType` and padding.
8. Atom parsing falls back ATOM → ZDATOM format → UNKNOWN, setting `iszdatom`.
9. `operator>>` uses a 4×81-char buffer; overlong lines fail the stream and
   silently stop the consumer's read loop.
10. `%4s` fields keep leading spaces (e.g. atom name `" N  "`); consumers trim.
11. v5/v6 USER record layouts differ; several records format as empty (`count =
    0`) under the "wrong" output version.

### 1.4 Known coverage gaps

No per-record-type round-trip tests, no direct tests of the fixed-width
`sscanf` semantics, no tests for the PDBRUN version-state machine, no
malformed/overlong-line tests, and no UNKNOWN-fallback tests.

## 2. Phase 0 — Document and pin current behavior

**Goal: an executable specification of libpdb++ as it stands.**

1. Add `test/pdb_records.cpp`: table-driven characterization suite.
   - One canonical fixture line per `RecordType` (drawn from `test/data/`
     where possible, synthetic otherwise), plus v5 and v6 USER variants.
   - Round-trip assertions: `PDB(line).chars()` equals the canonical line
     (exact match, including trailing-space trimming).
   - Field assertions: parse each fixture and spot-check struct members against
     independently hand-derived column values (never restating production
     expressions).
   - Fallback assertions: truncated, mismatched, and overlong lines produce the
     documented quirk behavior from §1.3.
   - State assertions: pin the global PDBRUN version behavior (including its
     cross-instance leak) so the later removal is a deliberate, reviewed change.
2. Document semantics in this file (§1.3 is the seed) and cross-reference each
   record against its wwPDB v3.3 section; note the 4-char residue name and
   ZDATOM deviations from the spec.
3. Run the suite under ASan/UBSan to enumerate existing UB before touching
   anything: rebuild `CXXFLAGS="-O1 -g -fsanitize=address,undefined"` and run
   `test/test`.
4. Extend `test/formatting.cpp` truncation coverage from v5 USER records to
   all record types and both PDBRUN versions.

**Exit criteria:** characterization suite green in normal and sanitizer
builds; quirks documented; no production code changed.

## 3. Phase 1 — Restructure legacy code into cohesive classes (no behavior change)

Progress log (branch `pdbcpprewrite`):

- FieldReader extracted from `pdb_sscanf.cpp`; `PDB::sscanf` is now a thin
  format-string walker over the field primitives (commit cbcd7aa).
- FieldWriter extracted from `pdb_sprntf.cpp`, including the transient digit
  scratch; `PDB::sprintf` is now a thin format-string walker (commit a6968fc).
- RecordClassifier extracted from `pdb_type.cpp`; the PDBRUN input version is
  passed per call and the pinned globals stay on `PDB` (commit fd078d3).
- PdbFormat read side (complete): the `.i` format strings remain the single
  source of widths and literals, and per-record field lists (kind + offset)
  replace the varargs argument bindings. The seven v5 USER paths that use
  libc `sscanf` conversions (BGCOLOR, CNAME, COLOR, CHAIN, GFX COLOR,
  GFX FONT, GFX LABEL) keep explicit bindings because libc `va_list` calls
  cannot be table-driven. Tables were added one record family at a time with
  a build after each batch; a dev-time structural check verified that every
  field list pairs one-to-one with the value conversions of its format
  string before `pdb_read.cpp` switched over. The characterization suite
  passed unmodified.
- PdbFormat write side (complete): the write tables mirror the read tables,
  sharing field lists except where member types differ (AUTHOR's char
  continuation loads as one byte when formatting). The v5 USER paths that
  use libc `printf` conversions keep explicit `snprintf` bindings, null
  formats keep the count-zero suppressions, and the USER GFX BEGIN
  primitive-name substitution and the USER PDBRUN output-version side
  effect are preserved. `pdb_chars.cpp` now only selects the table-driven
  formatter and applies the pinned static-buffer, clamp, and trailing-blank
  trim.
- Table validation: mutating one read-side entry (v6 USER ANGLE pointed at
  the wrong field list) and one write-side entry (TVECT pointed at the TER
  list) each failed exactly one round-trip test case; both were reverted.
- Throughput: performance was dropped as a Phase 2 gate (707a108) —
  the commit-4 measurements are historical reference only.
- Column-table discipline (commit 6, 8f1584f): every separator literal
  in a read format must be matched by its binder — the legacy formats
  carry literals inside residue groups (`%4s%c %4d%c` in HELIX, SSBOND,
  CMPONT), between groups (TER, OBSLTE, SPRSDE, SPLIT, REVDAT, AGGRGT,
  SEQRES), and around values, and an unmatched literal shifts every
  later field. The dangerous case is a shifted walk that still renders
  byte-identically (CMPONT's doubled separator spaces): text parity
  alone does not prove field parity, so the tests compare payload
  fields against the legacy struct members, not just the rendered text.
  The description family writes in two styles (FTNOTE and REMARK render
  `%3D` with left-justified text; AGRDES, SYMDES, MTXDES, and CMPDES
  render a plain `%3d` with right-justified text), and MODEL, REVDAT,
  OBSLTE, SPRSDE, and SPLIT need dual read/write tables.
- USER records (commit 7, 6a45ad6): the PDBRUN layouts are
  version-dependent; the v5 libc scanf paths use whitespace-delimited
  tokens parsed with dedicated bounded parsers over the shared
  fixed-format grammar (exported as parseFixedInt/parseFixedReal); the
  v5 label scanset never runs when the coordinates fail to parse (the
  matching-failure semantics of sscanf); the v5 write formats' `%-Ns`
  forms are precision (truncate, never pad), not width; and failed USER
  binders fall back to the generic USER columns exactly as the legacy
  chain does.
- Comparison harness (9331451, 1366e0c): `tools/compare_parsers.cpp`
  with a `compare-parsers` make target walks a PDB file or directory
  tree, pushes every line through both parsers, and compares the record
  type, the rendered text, and every parsed payload field
  byte-for-byte. Each side derives the PDBRUN version state
  independently from the file content (the legacy side from its process
  globals, the modern side from its ParseContext); a divergence in the
  derived state is itself reported. The input files are read exactly as
  production reads them, through operator>> semantics (the 4xBufLen
  line buffer, the one trailing CR strip, and the stream failure on
  overlong lines). A `--baseline` mode compares against a separate
  bb0032c build (tools/compare_parsers_dump.cpp), classifying the
  pre-fb720ad ZDATOM truncation and the pre-ea22558 v5 token change as
  expected and everything else as unexpected. The failure detection is
  proven by planting type, field, text, and PDBRUN state errors and
  verifying each is caught and each restore is clean. The harness is
  designed to run over the migrated input corpus (`zdockdata/input`);
  mismatch reports stay outside the repository.
- Sanitizer baseline: with ASan/UBSan, the remaining findings are the pinned
  AUTHOR misaligned `%2d` store at both sites (see the findings log); the
  ZDATOM record-buffer overrun is fixed by sizing the `chars()` record
  buffer for the widest legacy layout while keeping the 80-character output
  and the shared-static-buffer behavior unchanged. The sanitizer build also
  emits exactly four `-Wmaybe-uninitialized` warnings from libstdc++'s
  regex/`<functional>` headers (two each from `src/zdock/Constraints.cpp`
  and the pinned Catch2 amalgamation, which are byte-identical to master
  and produce the same warnings there) — pre-existing compiler false
  positives under `-O1 -g -fsanitize=address,undefined`, not linker notes
  and not from this branch.
- Resolved defect (ZDATOM charge truncation on rewrite). Verified: the
  80-column clamp in `chars()` was introduced by this repository's fcfa96c
  ("Bound PDBRUN v5 record formatting", 2026-07-21; first in tag v1.1.2) —
  the upstream UCSF import (30a2eac) and the ZDATOM-era commit (eb3f5cb)
  end `chars()` with only the trailing-blank trim and emit the full
  82-column render, and `createlig`/`createmultimer` (2023-12-31) predate
  the clamp, so builds through v1.1.1 wrote 82-column ZDATOM records while
  v1.1.2 and later truncated them to 80 columns, dropping the last two
  charge digits (e.g. -0.15 re-parsed as -0.0); the read path was and is
  lossless. Fixed: `chars()` now exempts the ZDATOM layout from the
  80-column clamp, restoring the 82-column output for ZDATOM records only;
  every other path keeps the fcfa96c bounds, including the seven v5 USER
  libc paths, whose would-be lengths still clamp to 80 before the trim
  scan, and the buffer sized in this rewrite still bounds every write.
  Files generated while the clamp was in place (fcfa96c through this fix)
  may hold truncated charges. Also verified: the stored
  `zdock-legacy-www` example complexes were produced by a different legacy
  writer (per-copy serial restarts, MZD* segment ids, zero-less `-.15`
  charges) and both servers post-process libzdock output into standard
  80-column records, so no libpdb-formatted ZDATOM text matches them
  byte-for-byte. Inferred (unverified here): ZDOCK/ZRANK-class scoring
  consumers read these charge columns; whether they read to end-of-line
  or cut at 80 columns could not be checked from this repository.

The parse/format switches currently live inside the `PDB` constructor and
`chars()`. Extract them into internal, project-owned classes while keeping the
public `libpdb::PDB` API byte-for-byte compatible:

1. `src/libpdb++/PdbFormat.hpp/.cpp` (new, BSD-2 header): owns the format
   tables (`read_format.i`, `write_format.i`, `pdbrun*.i`) and per-record
   field descriptors as data instead of switch cases.
2. `src/libpdb++/FieldReader.hpp/.cpp`: encapsulates the fixed-width field
   extraction from `pdb_sscanf.cpp` (stateful cursor over the line; same
   defaults/nmatch semantics).
3. `src/libpdb++/FieldWriter.hpp/.cpp`: encapsulates bounded fixed-width
   formatting from `pdb_sprntf.cpp` (overflow `*`, fill, justification), always
   writing into a caller-owned `char(&)[BufLen]`.
4. `src/libpdb++/RecordClassifier.hpp/.cpp`: `getType`, `getGfxType`,
   `pdbrun{5,6}Type` dispatch as one cohesive class.
5. `libpdb::PDB` becomes a thin shell delegating to these classes. Keep the
   static-buffer `chars()` and the global version state for now — both are
   pinned by Phase 0 tests and removed only in Phase 2/3.
6. The varargs `PDB::sscanf`/`PDB::sprintf` remain as compatibility wrappers
   implemented on top of `FieldReader`/`FieldWriter`.

**Exit criteria:** clean build; characterization suite unchanged and green;
no new behavior; each extraction is a separate reviewable commit.

## 4. Phase 2 — New modern record class (C++17): typed fields, bounded column access

**Goal: a clean-room class with the same observable record text and parsed
values as the legacy `libpdb::PDB` — no union, no raw offsets, no varargs,
no format-string parsing, no fixed buffers.** The legacy class stays in
place, untouched and still serving every consumer, until Phase 3 migrates
them; this phase adds the new class and proves it, changing nothing else.

New public header `include/Record.hpp`, namespace `zdock::pdb` (mirrors the
existing `zdock::PDB` home):

1. `enum class RecordType` — same record names as the legacy enum, plus
   `to_string(RecordType)`.
2. `struct Residue` and per-kind payloads (`AtomRecord`, `HetAtomRecord`,
   `ConnectRecord`, `Cryst1Record`, `ModelRecord`, `UserRecord`, …) with
   **typed fields**: `std::string` names and ids, `int` continuation
   numbers, `double` reals, `char` codes, `std::optional` for
   spec-optional columns. This deletes the union and every raw-offset
   table: the AUTHOR misaligned `%2d` store and the CAVEAT `%4s` NUL
   one-past become unrepresentable.
3. `class Record` holding `RecordType type_` and a
   `std::variant<Monostate, AtomRecord, …>` payload, with `isAtom()`,
   `asAtom()` accessors and `operator<<`.
   - Rationale: variant payloads make illegal field access a compile-time/
     runtime-typed error instead of a silent union misread. (Alternative
     considered: one aggregate with optionals — simpler but reintroduces
     "wrong-record field" bugs.) The AUTHOR misaligned `%2d` store is
   unrepresentable; the planned CAVEAT NUL clobber turned out not to exist
   (see the audit correction in the findings log).
4. **Bounded column access replaces format strings.** One layout table per
   record type (per PDBRUN version for USER records): an array of column
   descriptors `{ std::uint16_t offset; std::uint8_t width; ColumnKind }`
   with `ColumnKind ∈ {Int, Real, Str, Char, Skip}` — including the literal
   columns as `Skip`. Parsing walks the table over a
   `std::string_view line`: slice, then convert with the shared
   fixed-format parser (§4.1 — digit accumulation for both integer and
   real columns, no `std::from_chars` anywhere), applying the
   pinned field semantics (defaults at end-of-line, trailing-blank strip,
   hard-mismatch detection). Writing walks the same table into a
   `std::string` with the pinned emitter semantics (right/left
   justification, blank/zero fill, overflow `*`, trailing-blank trim).
   Every access is bounded by the descriptor widths and the declared
   record length; there is no buffer to overrun and no format string to
   misparse. The v5 USER paths that legacy routes through libc
   (`sscanf`/`snprintf`) get explicit column descriptors with small
   dedicated parsers (whitespace-delimited token, fixed scanset) — no
   `va_list`, no libc format strings.
5. Parsing API:
   - `static std::optional<Record> parse(std::string_view line,
     ParseContext&)` — no exceptions in the hot path; `std::nullopt` only
     for hard mismatches, matching legacy fallback behavior.
   - `ParseContext` carries the PDBRUN input version (replaces the global);
     parsing `USER PDBRUN` updates the context owned by the caller, never
     process-global state.
6. Formatting API:
   - `std::string chars() const` (plus a `chars(const WriteContext&)` that
     takes the PDBRUN output version explicitly) — thread-safe by
     construction; identical field layout, overflow `*`, and
     trailing-blank trim, validated against the Phase 0 golden lines for
     every record type and both PDBRUN versions.
7. **ZDATOM stays a distinct 82-column format.** `AtomRecord` carries the
   ZDATOM extension as a nested `struct Zdatom { int type, surface; double
   rad; std::string segid; double chg; }` behind `std::optional`, never
   overloading the standard ATOM fields. ZDATOM's layout table declares
   length 82 (all other records declare 80), so the writer emits all 82
   columns exactly as the restored legacy behavior (fb720ad) does,
   including the `*****` overflow convention for charges too wide for
   `%5.2f` and the parse-time `ATOM → ZDATOM → UNKNOWN` fallback chain.
8. **What happens to the pinned quirks.** Text-level behavior is
   reproduced byte-for-byte; struct-level quirks die with the union and
   are documented as deliberate, tested deviations of the new class:
   - the AUTHOR misaligned store disappears (typed `int`); rendered text
     is identical, so no golden line changes — only the sanitizer finding
     disappears;
   - the CAVEAT NUL clobber disappears (`std::string` id); the clobbered
     byte was always overwritten by the following text field, so no
     golden line changes;
   - the ZDATOM leaked-occupancy quirk disappears (a clean ZDATOM parse
     leaves `occupancy` unset rather than carrying the failed standard
     parse's partial write); record text never renders occupancy for
     ZDATOM, so no golden line changes — the new class's tests pin the
     clean value instead;
   - `chars()` returns `std::string` instead of aliasing a static buffer,
     and the PDBRUN version state stops being process-global. Both are
     pinned legacy quirks whose removal is the point of Phase 3; legacy
     keeps them until then.

### 4.0 Scope and toolchain

- **Scope**: Phase 2 work is limited to the libpdb++ layer — the new
  `zdock::pdb::Record` class, its column tables, and its tests. Docker
  images, the servers, and other components are out of scope; no changes
  to them are planned here.
- **Toolchain**: the development toolchain is the host g++ **13.3.0**
  (Ubuntu 24.04). Phase 2's field conversion does not use
  `std::from_chars` at all: a shared fixed-format parser (§4.1) converts
  integer and real columns by digit accumulation, so **Apple Clang and
  libc++ are supported as-is** — no fallback parser, no per-platform
  decision, and no `std::variant`/`std::string_view` concerns on any
  CI target.
- **libc++ check (local, macOS approximation)**: before each Phase 2
  stop, a clean build and the full suite run with `clang++
  -std=c++17 -stdlib=libc++ -Wall -Wextra -pedantic` in a separate build
  tree so the objects never mix with the g++ tree, and g++ builds run
  afterward. This is a portability check only — it is **not** macOS
  verification; Apple Clang on the macOS CI runner must still pass in
  real CI before merging (see the merge gates above).
- **Language standard**: the whole tree now builds as C++17 — the switch
  (GNUmakefile `CXXSTANDARD ?= -std=c++17`) is the first commit of this
  phase, with no other changes. It built warning-free (including the
  pinned Eigen and Catch2), left every golden test unchanged (846
  assertions / 59 cases green unmodified), and stayed sanitizer-clean
  except the pinned AUTHOR finding.
- **Deployment note**: the Docker images already run `ubuntu:26.04`
  (GCC 15.2.0) but pin libzdock at a master commit (d3e3c78). Moving that
  pin to the rewritten code is required before deployment and will need
  its own validation on the GCC 15 toolchain; it is not part of this
  work.

### 4.1 Shared fixed-format field parsing (no `from_chars`, one parser, every platform)

Phase 2 converts numeric columns with **one small shared parser** for
fixed-format fields, used by every record on every platform. There is no
floating-point `std::from_chars` dependency and no platform-specific
fallback path.

**Supported form** (everything else is rejected, never guessed):
`[space*] [sign] digits [ '.' digits ]` with at least one digit total.
The value is the exact decimal `±D / 10^m`, where `D` is the digit string
read into a 64-bit integer and `m` is the number of fraction digits in
the data (the layouts are width-only, so the scale comes from the field
itself, exactly as legacy `strtod` saw it).

Defined behavior, matched to legacy `strtod` semantics:

- **Blanks**: leading spaces are skipped, trailing spaces are stripped
  (as `FieldReader` does today), and an all-blank field parses as `0.0`
  with the field counted as started — exactly what legacy `strtod("")`
  produced. Any other whitespace (tab, CR) inside a numeric field is
  rejected; legacy `strtod` happened to accept leading tabs, fixed-format
  PDB never contains them, and the rejection is deliberate and pinned.
- **`-.15`**: the sign is taken, no leading digit is required before the
  point; `-0.15` results. `-0` and `-0.00` produce negative zero, as
  `strtod` does.
- **Overflow**: cannot occur — the layout tables cap real fields at ten
  digits, so `D < 10^10 < 2^63` always fits; a descriptor claiming a
  wider numeric field is a table-definition error (static assertion), not
  a runtime case. This replaces the legacy `(int)` truncation hazards by
  construction.
- **Invalid input**: anything outside the supported form is a hard
  mismatch driving the same fallback chain legacy used (for atoms,
  ATOM → ZDATOM → UNKNOWN): exponents (`1e5`), `inf`/`nan`, hex, inner
  blanks, a lone sign, a lone point. Legacy `strtod` accepted exponent
  forms that fixed-format PDB never emits; rejecting them is deliberate,
  documented here, and pinned by tests rather than silently divergent.
- **Exactness**: `D` and `10^m` are exactly representable doubles for
  every field the tables define (`m ≤ 10`, `D < 2^53`), so one
  correctly-rounded division by a static table of exact powers of ten
  yields the same bits as `strtod` for every input in the supported form
  (verified over 2,000,000 randomized field values during planning:
  zero bit mismatches). No second conversion path exists or is needed.

**Differential test** (in `test/record.cpp`): **three-way**, for every
real and integer field of every line in `test/data/`, the real mark_sur
ZDATOM fixtures, and every characterization fixture — plus randomized
values (random signs, digit runs, point positions, blank runs, all-blank):

1. primary: the shared parser must agree **bit-for-bit on the type the
   field stores** (`double` / `int64_t`) with **the current legacy parse
   path** — the value the legacy `PdbFormat`/`FieldReader` path stores in
   the record — so a parser change can never silently alter stored data;
2. secondary: the same equality against `strtod`/`strtol` on the field
   text;
3. any disagreement between the three is reported as a test failure with
   the field, the line, and all three values.

The rejection cases (exponents, tabs, lone signs, `inf`/`nan`, hex) are
pinned as mismatches.

**Corpus scan** (planning-time, reported): every `*.pdb` under the
zdock-legacy tree — 135 files, 358,287 lines — checked against the
strict form with numeric columns derived from the real read-format
tables (both ATOM layout variants) and the actual legacy parse used to
distinguish true classification changes: **0** tab characters, **0**
lines longer than 82 columns, **0** exponent/`inf`/`nan`/hex forms in
numeric fields, and **0** lines whose classification would change (every
line the legacy parser accepts satisfies the strict form). The rejection
rules therefore change no classification in any available data. (An
initial scan pass misread mark_sur ZDATOM tails with the standard ATOM
columns and mis-encoded `-.15` as invalid; both were probe errors,
corrected above.)

**Fixtures**: real 82-column mark_sur ZDATOM lines from
`zdock-legacy-www` (stored example results: chains with `1UDH`/`1POH`
segment ids, blank segment ids, `-.15` and `-0.15` charge forms) join
`test/data/` as fixtures and are included in both the round-trip tests
(added with the ZDATOM commit) and the differential harness (§4.2
commit 8).

The parser is included in the performance budget (§4.5); digit
accumulation plus one division is expected to be cheaper than `strtod`.

### 4.2 Commit sequence (each commit small, reviewable, suite green)

0. **Language standard switch (landed first, 93a3db6)**: the whole tree
   builds as C++17 with the golden tests unchanged; timings recorded as
   the comparison point (§4.5).
0a. **CRLF input fix (legacy, separate)**: strip exactly one trailing
   `\r` in `libpdb::operator>>` after the line read — this covers both
   file input (`zdock::PDB::read_` reads through `operator>>`) and
   stream input; direct `PDB(const char*)` construction is unchanged and
   stays pinned as-is. **Direct `PDB(const char*)` callers** (enumerated:
   the only production caller is `libpdb::operator>>` itself at
   `pdbinput.cpp:28`; every other caller is a `test/pdb_records.cpp`
   construction, whose fixtures are LF-only except the deliberate CRLF
   pins; tools and `zdock::PDB` reach records only through `operator>>`)
   — so the only caller that can receive a raw `\r` is `operator>>`
   (CRLF files and streams), which is exactly the one the fix covers.
   Expectations changed: none of the existing golden texts change (the
   stream CRLF case renders identically); the struct-level change is
   that a CRLF TER read from a file now yields insert code `' '` instead
   of `'\r'`, a short ATOM read from a stream parses as ATOM instead of
   falling back to UNKNOWN, and new characterization cases pin the
   stripped behavior. Falls before Phase 2 so the parity harness
   enforces the fixed behavior.
0b. **300-character unknown-line pin (test-only)**: commit the bounded
   junk regression backing the closed TODOS.md item — a 300-character
   UNKNOWN line renders `UNKNOWN:  ??******??` and writes nothing past
   the record buffer.
1. `RecordType` (enum class + `to_string`) + `test/record.cpp` skeleton —
   types only, no parsing.
2. Column-table infrastructure: `ColumnSpec` arrays and the bounded
   reader/writer primitives (`string_view` slicing, defaults, mismatch,
   fill/justify/overflow) + unit tests on synthetic lines. This is the
   heart — reviewed on its own before any record uses it.
3. `Residue`, the payload structs, and `Record` (variant + accessors) —
   data types only.
4. Parse + write for the simple families (UNKNOWN, END/ENDMDL,
   continuation + text: AUTHOR, TITLE, COMPND, KEYWDS, …) with golden
   parity tests against the characterization fixtures.
5. ATOM family + ZDATOM's distinct 82-column table, fallback chain, and
   the charge cases (1.50, 0.25, −0.45, −.15 normalization, `*****`
   overflow → unparsable).
6. Residue-heavy families (HELIX, SHEET, SITE, SSBOND, TER, TURN, CMPONT,
   CONECT, CRYST1, MTRIX/ORIGX/SCALE/SYMOP, REVDAT, SEQRES, SPLIT,
   SPRSDE, OBSLTE, MASTER, AGGRGT, TRNSFM, TVECT, HET, FORMUL, HEADER,
   CAVEAT, JRNL, MODEL, NUMMDL, EXPDTA, AGRDES family).
7. USER records: v6 tables, then v5 (including the libc-equivalent token
   and scanset parsers), PDBRUN version handling via `ParseContext`,
   `USER → ` fallbacks, and the count-zero suppressions.
8. `test/record.cpp` parity harness (e9a7209): for every characterization
   fixture × PDBRUN version, `Record::parse(...).chars()` equals
   `libpdb::PDB(line).chars()` byte-for-byte — committed as a standing
   differential test so Phase 3 can re-run it after the consumer switch.
   Standing up the harness over the full fixture corpus surfaced ANISOU
   and SIGUIJ (the one family the per-family lists had missed) and the v5
   GFX LABEL matching-failure semantics (when the coordinates fail to
   parse, the scanset never runs and the label text keeps its default,
   exactly as the legacy sscanf matching failure leaves it); both were
   added in the same commit.

Corpus runs and the remote harness (post-commit-8): the comparison
harness gained a `--files-from <list>` mode so a driver can shard a
corpus without re-walking it, and `tools/parity/` adds the remote
workflow — `run_parity.py` enumerates an input tree, runs one harness
process per shard across a worker pool, and stores per-shard summaries,
mismatch reports, statuses, and a manifest (tool commit, binary SHA-256)
in a self-contained output directory with `--resume` support;
`merge_parity.py` deduplicates the reports into normalized signatures
(record kind plus first-divergence column, digits masked) and its
`--compare` mode diffs two merged runs for fix verification;
`make_bundle.sh` packages the source tree with the contrib submodules
for a server that only needs a toolchain, GNU make, and Python 3
(usage in `tools/parity/README.md`; results stay outside the
repository). Two harness-semantics fixes landed with the setup: a
modern rejection of a line the legacy parser stored as UNKNOWN is now a
junk-text comparison rather than a rejection (aligning the corpus
harness with the standing parity harness), and the stray
`anisou binder ok=` debug print is removed from the ANISOU binder.

First full corpus run (migrated input, 75,453 files, 219,212,866
lines): 0 type mismatches, 0 field mismatches, 0 state mismatches, 0
rejections, 563 text mismatches in 71 files — 8 normalized signatures.
Seven are ANISOU/SIGUIJ zero-vs-blank render divergences (first
difference at columns 49/50/55/62/63; the parsed fields agree, so the
modern writer renders a parsed zero as blanks where legacy renders a
zero-padded column), and one is a single-line outlier rendering
`EPDOCK` vs `EPDO CK` at column 50. These are Phase 2 defects to fix;
the merged run is the fix-verification baseline. Separately, the full
test suite's case order was found to vary between executions (Catch2
registration order is not stable here), which let the formatting suite's
v5 output-version state leak into unrelated cases intermittently; the
formatting case now restores the version and the USER-comparison cases
pin the legacy globals explicitly (ten consecutive full-suite runs
green).

Behavior change (deliberate modern deviation, corpus decision): the
migrated-input census showed 877,932 ATOM/HETATM lines in 397 files
that both parsers stored as UNKNOWN junk -- standard coordinate lines
whose wwPDB tail (segID at 73-76, element at 77-78, charge at 79-80)
breaks the legacy standard layout's pinned ten-blank literal at 67-76,
routed to the mark_sur ZDATOM row whose numeric tail then rejects the
letters. Since the corpus decision is that these are valid inputs, the
modern parser gained a salvage step after the standard and ZDATOM
attempts: when the standard columns through the coordinates parse, the
line classifies as the ATOM/HETATM it announces, with segID, element,
and charge kept (occupancy/tempFactor parsed when their columns hold
reals) and the write layout rendering the segID back at 73-76 so the
form round-trips. A genuine numeric ZDATOM line never reaches the
salvage (the ZDATOM attempt precedes it), the pinned CRLF-junk and
`*****` charge-overflow renders stay on the junk path (a tail with no
segID/element/charge, or containing the `*` overflow marker, is never
salvaged), and a coordinate-looking line that still parses as no record
increments the caller-visible `ParseContext::coordinateRejections`
(the loud, non-silent path; `Record::looksLikeCoordinate` is the
public predicate). The corpus rerun reports 866,460 salvaged lines in
394 files -- reported by the harness as expected modern gains, grouped
by tail shape and never part of an exit decision, with the bb0032c
baseline pass independently classifying the same 866,460 as expected
and 0 unexpected -- and the remaining census is 11,472 lines in 3
files: 7,614 mark_sur lines whose y/z coordinates overflow to `*****`
(unrepresentable values) and 3,858 mmCIF-converted lines whose fields
sit at shifted non-fixed-format columns; both stay loud by design.

Legacy output snapshot (pre-removal freeze): before the legacy parser
is retired, its observable output is frozen so the parity checks stay
runnable with no legacy code in the tree. bb0032c is tagged
`legacy-final`; `tools/parity/snapshot.py` generates a snapshot from an
out-of-tree bb0032c build of `tools/compare_parsers_dump.cpp` (one JSON
Line per input file: raw line, record type, parsed fields in the same
names and formats the harness compares, and rendered text) as
zstd-compressed ~1 GiB chunks that never split an input file, each
written to a temporary name and renamed only when complete; the
manifest lists every chunk's SHA-256/size/record count and every input
file's path/hash/chunk with the dump's commit, compiler, flags, and
harness version, all relative to the snapshot directory so it can move
(to `/zdockdata` on CephFS; no corpus data is committed). `verify`
re-hashes every chunk and reconciles it against the manifest; `compare`
re-parses the frozen raw lines with the modern parser and applies the
same expected-difference groups as the live bb0032c comparison --
self-sufficient, so it stays valid when the live corpus changes (the
corpus was observed churning during generation: directories deleted
and restored by another process; capture-once semantics plus the
missing-at-generation manifest list keep the freeze consistent). The
full-corpus snapshot is 7 chunks, 7,099 MiB compressed, 219,219,231
records, 78,188 files, 0 missing; its compare reproduces the live
bb0032c run exactly (213,942,533 expected ZDATOM clamp differences,
866,460 expected salvage gains, 0 unexpected, 11,472 coordinate
unknowns) and detects the planted type, field, text, and PDBRUN-state
errors identically. The snapshot moves to `/zdockdata/legacy-snapshot`
on CephFS and all future runs take that path. Within the clamp group
the comparison is exact, not exempted: the class only fires when the
first 80 rendered columns match byte-for-byte (the 81-82 tail is the
clamp's dropped charge digits), and every parsed field -- charge
included, the reads having been lossless -- is compared.

Retirement (Phase 3/4): the caller move (818ab23) switched
`zdock::PDB` to `zdock::pdb::Record` payloads, `readRecordLine`, and
the caller-owned contexts, with every tool output byte-identical
(centroids, createlig, complex, createmultimer, zdsplit, zdunsplit
verified against captured baselines); the planned fromLegacy/toLegacy
shims were skipped as dead code since the move was atomic. The harness
rework (4bee3ba) deleted the in-process legacy pass and made the
out-of-tree bb0032c dump the only legacy side, requiring --baseline;
field parity now lives in the snapshot compare, and PDBRUN state
divergences surface as record differences against the dump. The tests
were re-pinned to frozen canonical texts harvested before removal
(c045df4): the characterization and formatting suites retired with the
class they pinned, test/record.cpp's byte-for-byte expectations became
explicit frozen texts, and the randomized differential kept its
modern-vs-strtod legs. The retirement itself (0639b5b) removed the
union, the reader and writer, the fixed-width engines, the classifier,
the stream reader, the upstream header and man page, and the global
PDBRUN state -- 4,339 lines -- with the upstream notices preserved by
the legacy-final tag and the snapshot. The AUTHOR misaligned-store
finding, the sanitizer baseline's last entry, left the tree with its
code: the full suite now runs ASan/UBSan-clean with zero findings, and
the post-removal snapshot compare over the full corpus is unchanged
(0 unexpected).

Each commit touches only `include/Record.hpp`, new files under
`src/pdb/` (or a new `src/record/`), and `test/record.cpp`; the legacy
class, its tables, and its tests are not modified after commit 1 lands.

### 4.3 Quirk dispositions (keep, fix, or drop)

| Pinned quirk | Decision | Where |
| ------------ | -------- | ----- |
| `chars()` returns a shared static buffer | drop (new class returns `std::string`); legacy keeps it until retirement | Phase 2 |
| Global PDBRUN input/output version state (leaks across files and instances) | drop for the new class (`ParseContext` per file, output version per call); legacy keeps the globals until retirement, so multi-file callers become order-independent at Phase 3 | Phase 2/3 |
| AUTHOR misaligned `%2d` store (the only sanitizer finding) | fix in the new class (typed `int` continuation); legacy keeps it pinned — the finding leaves the serving path at Phase 3 and the sanitizer baseline at Phase 4 retirement (§5, §6). Both store sites are logged in the findings log | Phase 2 fix, Phase 4 removal |
| CAVEAT `%4s` NUL clobber | claim withdrawn (audit correction): `PName` is `char[5]`, so `%4s` plus its NUL is an exact fit and no clobber exists; the new class's `std::string` id is simply correct | audit correction |
| v5 libc unbounded `%s` into USER CNAME/COLOR/GFX COLOR/GFX FONT | fixed (bounded `%38s`/`%53s` reads; long tokens truncate, numerics keep defaults); modern class unaffected (bounded token parsers) | fixed |
| ZDATOM leaked occupancy from the failed standard parse | drop (clean ZDATOM parse leaves occupancy unset); record text never renders ZDATOM occupancy | Phase 2 |
| `*****` charge renders and re-parses as UNKNOWN | keep through parity, then **follow-up defect: fail loudly after parity** — a charge too wide for `%5.2f` silently loses its value when the rendered line is re-read; after the parity harness exists, surface the overflow as an error/diagnostic instead of silent degradation (tracked as §6.4 follow-up) | follow-up defect |
| UNKNOWN junk right-aligned in 72 columns with `*` overflow | keep; enforced by the parity harness | kept |
| `%D` zero-as-blanks and right-justified continuations | keep; enforced by the parity harness | kept |
| `-.15` normalizes to `-0.15` on rewrite | keep; pinned by the charge test | kept |
| CRLF `
` quirks (junk fallback on short records, `
` captured by `%c`) | fix the input path (one trailing `
` stripped in `operator>>`, commit 0a); direct-construction behavior stays pinned | commit 0a |
| MODEL reads `%8d` at columns 7-14, writes `%5d` at 11-15 | keep (round-trips); enforced by the parity harness | kept |
| v5/v6 USER format differences and count-zero suppressions | keep; enforced by the parity harness | kept |

### 4.4 Public API and callers

`libpdb::PDB` is untouched: all consumers (`zdock::PDB`, the CLI tools,
the tests) keep compiling and behaving identically throughout Phase 2.
The new class is additive and consumed only by its own tests. The only
compatibility surface to respect is text: `Record::chars()` must equal
`PDB::chars()` byte-for-byte on every input both accept (the commit-8
harness enforces it continuously).

### 4.5 Performance (recorded, not a gate)

Performance is **not a gate** for the remaining Phase 2 commits: the
benchmark and the 20 percent budget (and its 54 ms / 152 ms stop triggers)
were dropped by decision before the ATOM/ZDATOM commit landed, and no
remaining commit is required to measure or meet them. The numbers recorded
through commit 4 stay in the table below as historical reference only.

Target (historical): parse and write within 20% of the bb0032c baseline,
measured on the Phase 2 toolchain (host g++ 13.3.0). Recorded best-of-runs
on the 172,200-record replay (`-O3`, matched standard per row):

| Build | parse (ms) | write (ms) |
| ----- | ---------- | ---------- |
| bb0032c, C++14 (as-was) | 128.5 | 44.9 |
| **bb0032c, C++17 — budget baseline** | **126.9** | **45.0** |
| current branch, C++14 (pre-switch) | 142.1 | 50.9 |
| current branch, C++17 (after the switch) | 143.2 | 51.3 |
| commit 4, new class, simple-family replay | 13.0 | 40.8 (`chars()`) / 34.3 (`write_into`) |
| commit 4, legacy path, same replay | 14.0 | 39.5 |

The commit-4 rows use a like-for-like 172,200-record replay of the simple
families the new class fully supports at that commit (AUTHOR, TITLE,
COMPND, KEYWDS, SOURCE, MDLTYP, END, ENDMDL, UNKNOWN junk; best of three
interleaved runs, `-O3`, g++ 13.3.0), not the ATOM-heavy recorded corpus,
so the rows compare the two paths against each other rather than against
the budget rows above. The new parse is faster (no format-string walk);
`chars()` matches the legacy writer within the cost of its one return
allocation, and the plan's `write_into(char(&)[83])` counterpart — added
at this commit exactly as §4.5 anticipated — beats the legacy static
buffer. The budget trigger stays tied to the recorded ATOM corpus and is
re-measured when the parity harness lands.

The Phase 1 table-driven implementation sits at **+12.9% parse / +14.0%
write** over the budget baseline — within the 20% budget. Phase 2 is
expected to do better: the format-string walk (the dominant Phase 1
overhead) disappears because column tables are read directly, and the
shared fixed-format parser (§4.1) replaces `strtod` with digit
accumulation plus one division. The commit-4 measurements (per family,
best of three interleaved runs) are recorded in the commit history and
in the review record; the benchmark requirements ended there.

**Reporting and trigger (withdrawn)**: no remaining Phase 2 commit is
required to benchmark, and the 54 ms / 152 ms stop triggers no longer
apply — performance is not a gate for this phase. `chars()` keeps its
allocation-free `write_into(char(&)[83])` counterpart (added at commit
4) for streaming loops; any future optimization is a separate decision.

### 4.6 Sanitizer and exit criteria

The new class and its tests must be ASan/UBSan clean with zero findings
(no pinned UB survives in the new code). Exit criteria: parity harness
green for every record type and both PDBRUN versions; warning-free build
on GCC/Clang/Apple Clang; legacy suite untouched and green; benchmark
within budget.

## 5. Phase 3 — Adapter shim and consumer migration

Sequenced commits (each small and reviewable; the suite stays green):

1. **Shims**: `zdock::pdb::Record::fromLegacy(const libpdb::PDB&)` and
   `toLegacy()` (temporary, tested both directions).
2. **Caller move**: switch `zdock::PDB` internals to `zdock::pdb::Record`
   while keeping its public API (records/attempts/matrix accessors)
   source-compatible for the tools; `Record` becomes the shared-pointer
   payload type. Migrate `test/pdb.cpp` expectations to the new payload
   accessors; keep a bridge test asserting legacy↔modern round-trips.
   Tools should require no changes (they only use `zdock::PDB` and
   `operator<<`); verify by running the full tool-level tests. **At this
   commit the legacy parser stops serving any caller** — the pinned
   AUTHOR finding no longer affects any real code path (it survives only
   inside the legacy characterization tests, which continue to pin the
   legacy class).
3. **Parity-harness retirement**: once every consumer is on the new
   class and the bridge test covers legacy↔modern conversion, retire the
   §4.2 commit-8 differential harness (its byte-equality guarantee is
   carried by the bridge test and the new class's own golden suite) and
   delete it in its own commit, with the plan updated.

**Exit criteria:** all tools and tests build and pass with the new class
in the serving path; `libpdb::PDB` still compiles untouched for external
users.

## 6. Phase 4 — Cleanup, documentation, deprecation

1. Mark `libpdb::PDB` deprecated in `include/PDB.hpp`-adjacent docs (upstream
   header itself stays untouched); README gains a "modern PDB record API"
   section pointing at `include/Record.hpp` and the wwPDB format reference.
2. **Retire the legacy parser and union** in its own commit: once no
   consumer references `libpdb::PDB`'s reading/writing, remove the union,
   the `PdbFormat`/`FieldReader`/`FieldWriter` legacy tables, and the
   legacy characterization tests that pin only legacy internals; the
   pinned AUTHOR misaligned store leaves the sanitizer baseline at this
   commit. Upstream-derived files keep their UCFS notices verbatim for as
   long as they exist; deleting them is a deliberate, reviewed decision
   here (recorded in the findings log), revisiting the earlier
   "keep upstream files intact" stance — external users of the legacy API
   are none in this repository, and the decision is gated on confirming
   that before the commit.
3. Full validation: `make clean && make -j4 all && make cpp-test &&
   make python-test && make python-check`, sanitizer build of the complete
   test suite, `git diff --check`, and `pre-commit run --all-files`.
4. Follow-up (out of scope here): extend `RecordType` and layouts to full
   wwPDB v3.3+ records (HETNAM, LINK, CISPEP, DBREF, …) using the same
   column-table mechanism; and make `*****` charge overflow fail loudly
   (error or diagnostic) after parity, instead of the rendered line
   re-parsing as UNKNOWN (§4.3 follow-up defect).

## 7. Milestones and gates

| Phase | Deliverable | Gate |
| ----- | ----------- | ---- |
| 0 | Characterization suite + documented semantics + sanitizer baseline | Suite green; quirks documented; zero prod changes |
| 1 | `PdbFormat`/`FieldReader`/`FieldWriter`/`RecordClassifier` classes | Suite unchanged and green after every commit |
| 2 | `zdock::pdb::Record` (C++17) + golden parity tests | Byte-identical record text; sanitizers clean with zero findings; performance is not a gate (§4.5) |
| 3 | `zdock::PDB` on new class + shims | Tools/tests pass unchanged |
| 4 | Deprecation notes, README, full validation | All repo checks green |

## 8. Risks and mitigations

| Risk | Mitigation |
| ---- | ---------- |
| Tool output must stay byte-identical (regression-checked downstream) | Phase 0 golden lines; parity tests in Phase 2; only reviewed deviations |
| Floating-point conversion differs from `strtod` | No `from_chars`; one shared fixed-format parser (§4.1) proven bit-identical to `strtod` by a differential test over all test-data fields plus randomized values |
| Removing global PDBRUN state changes multi-file behavior (currently leaks) | Pin current behavior in Phase 0; make the fix an explicit, tested change in Phase 2 (`ParseContext` per file) |
| Static-buffer `chars()` removal can expose latent double-use bugs | Shim keeps legacy signature; consumers already stream immediately |
| C++17 default bump vs macOS/FreeBSD toolchains | Flag stays overridable; C++17 is supported by all CI compilers; document minimum versions |
| Upstream license/notice rules on vendored code | New code lives in new project-owned files; upstream files untouched |
