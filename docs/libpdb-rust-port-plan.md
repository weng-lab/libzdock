<!--
Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
SPDX-License-Identifier: BSD-2-Clause
-->

# libpdb Rust Port Plan

Target: port the modernized PDB record layer — the C++17 `zdock::pdb::Record`
class in `include/Record.hpp` and `src/record/` — to Rust, in a new
repository-root folder `rust/`, without changing the C++ tree or its
observable behavior.

Status: **record layer complete (R0–R7), PDB wrapper and ZDOCK reader
ported (P1), transforms (P2), constraints (P3) and the seven tools (P4)
ported**; this document is the living plan and
work log for that effort.

## Progress log

- **R0 — scaffold (complete)**: the `libpdb` crate exists at `rust/` —
  edition 2024, toolchain pinned to 1.91.1 in `rust/rust-toolchain.toml`,
  `unsafe_code = "forbid"`, no dependencies, `publish = false`. `cargo fmt
  --check`, `cargo clippy -- -D warnings`, and `cargo test` are green on the
  empty library. `rust/LICENSE` mirrors the repository license; the root
  `.gitignore` gains `/rust/target`; the pre-commit license-header hook is
  extended to `*.rs`; `AGENTS.md` records the new repository shape. Work
  proceeds on branch `libpdb-rust-port`.
- **R1 — record and payload types (complete)**: `record_type.rs` ports
  `RecordType` (82 kinds, with `ALL` for exhaustive iteration) and `GfxType`,
  with `Display` reproducing the C++ `to_string` spellings and the hyphenated
  `gfxName` wire forms; `payload.rs` ports every payload struct
  (`Residue`/`Zdatom` included, snake_case fields, the C++ `type` fields
  renamed `kind`), the `RecordPayload` enum replacing the `std::variant`, and
  `payload_for` mirroring `payloadFor` case for case. Tests pin all 82
  display spellings, the full type→payload mapping, and the C++ member
  initializers (blank char codes, unset optionals). Four tests green;
  fmt and clippy clean.
- **R2 — column walk and field primitives (complete)**: `fields.rs` ports
  the shared fixed-format grammar (`scan_fixed`, `parse_fixed_int` /
  `parse_fixed_real` with prefix-value-on-rejection semantics, wrapping
  uint64 accumulation, C-`isspace` trailing trims) and the four emitters
  (`render_int` / `render_real` / `render_string` / `render_char`) with the
  pinned `(value + 0.5)` truncation rounding, sign placement, `%D`
  zero-as-blank, `*` overflow, and the left-justified Char quirk that
  leaves the last cell to the record buffer's pre-fill. `columns.rs` ports
  `ColumnKind` / `ColumnSpec` / `ColumnReader` / `ColumnWriter` with the
  pinned defaults-at-end-of-line, nmatch counting, literal tolerance, and
  table-overrun panics. 17 new tests cover the grammars' accept/reject
  tables, digit caps, exactness (bit-for-bit vs literals), emitter
  adversarial cases, reader defaults/mismatches, and a write→read
  round-trip over one layout; 21 tests green, fmt and clippy clean.
- **R3 — simple families (complete)**: `record.rs` ports the `Record`
  class surface (`kind`/`payload`/`is_atom`/`as_atom`, `parse`,
  `unknown_from`, `looks_like_coordinate`, `chars`, `write_into`), the
  caller-owned `ParseContext`/`WriteContext` (version 6 defaults), and the
  50-key first-four-chars classifier; `record_text.rs` ports the
  simple-family layout tables, the continuation-text and EXPDTA binders,
  and the writer with the pinned UNKNOWN junk window, trailing-blank trim
  (keeping at least one character), and empty render for families without
  tables; `reader.rs` ports `read_record_line` (323-character getline
  capacity, one trailing CR strip, failure on overlong and true-EOF
  reads). `tests/golden.rs` ports the first characterization fixtures:
  the 20 canonical simple-family lines, the typed field pins, the
  junk/mismatch fallbacks, fresh-payload rendering, and the bounded
  write_into sentinel checks. 33 tests green, fmt and clippy clean.
- **R4 — ATOM family, ZDATOM, and salvage (complete)**: `record_text.rs`
  ports the four atom layout tables (standard read, write with the segID
  columns, salvage read, and the distinct 82-column ZDATOM), the shared
  head binder, the three payload binders, and the two writers; `Record::
  parse` runs the pinned fallback chain (standard → ZDATOM → salvage →
  junk with `coordinate_rejections`). Golden tests port the standard atom
  fixture, the ZDATOM fallback and junk cases, the four wwPDB-tail
  salvage fixtures with round-trips, the coordinate-rejection census
  (including the `*****` charge-overflow degradation), the five pinned
  charge forms with `-.15` normalization, the fresh-atom render, the
  82-column write-buffer pin, and the real `test/data/ZDATOM/
  mark_sur.pdb` fixtures round-tripping through the shared test data. 41
  tests green, fmt and clippy clean.
- **R5 — residue-heavy and structural families (complete)**:
  `record_text.rs` ports the remaining 33 layout tables (HELIX, SHEET,
  SITE, SSBOND, TER, TURN, CMPONT, CONECT, CRYST1, MTRIX, ORIGX/SCALE,
  SYMOP, REVDAT's dual tables, SEQRES, SPLIT's dual tables, OBSLTE/
  SPRSDE's dual tables, MASTER, AGGRGT, TRNSFM, TVECT, HET, FORMUL,
  HEADER's dual tables, CAVEAT, JRNL, MODEL's asymmetric read/write
  tables, NUMMDL, the ANISOU/SIGUIJ pair, and the AGRDES family with its
  two write styles), the residue-group helpers (plain and
  separator-interrupted forms), a per-family binder and writer, the
  `parse_family` dispatch, and the `write_into` arms. Golden tests port
  the 62-line structural fixture table (zero-valued and %D forms
  included) with re-parse stability, the HEADER spill case, the
  ANISOU/SIGUIJ zero-emitter split, and the typed-field pins. Porting
  found the port-side trap the C++ tables hide: AGGRGT, SPLIT-read, and
  OBSLTE-read arrays step their *indexes* by two (literal, value pairs)
  while the *column offsets* step by four or five per pair — the first
  const-block transcription used the index stride for offsets and the
  fixtures caught it. 45 tests green, fmt and clippy clean.
- **R6 — USER records (complete)**: `record.rs` gains the case-insensitive
  USER subtype dispatch (`classify_user_subtype`, version-dependent v5/v6
  matchers with the ENDOBJ/OBJECT boundary rules) and the
  `is_user_family` check (the C++ `type_ >= USER_PDBRUN` enum-order
  test); `record_text.rs` ports the 24 USER layout tables, the
  whitespace-delimited token/number scanners for the v5 libc paths
  (bounded %38s/%53s tokens, fixed-format numbers per token), the fixed
  and v5 binders, the minimal/fixed render helpers, `gfx_type_of`, and
  the sequential `user_chars` renderer with the count-zero suppressions
  (v5 MARKNAME/MARK and v6 MOVE/DRAW/MARKER/POINT render empty) and the
  v5 label quoting degeneration. `Record::parse` now updates the
  caller-owned PDBRUN version from USER PDBRUN and routes USER kinds
  with the generic-USER fallback. Golden tests port the retired
  characterization suite's v6 and v5 fixture tables (26 + 30 lines,
  round-tripping under explicit output contexts), the v5 MARKNAME
  suppression, the GFX LABEL quote-degeneration cycle, the bounded v5
  string reads, and the caller-owned version-state contract. Porting
  note: the retired fixtures pin the legacy writer's spacing — one
  transcription (EYEPOS's prefix) was corrected against the modern C++
  renderer, which the fixtures then confirmed byte-for-byte. 51 tests
  green, fmt and clippy clean.
- **R7 — shared three-way fixture corpus (complete)**: the golden
  fixtures now also live as a line-based corpus at `test/data/
  record_fixtures.pdb` (122 record lines), generated programmatically
  from the suite tables so no fixture was hand-transcribed. The file is
  a PDB file in the production sense: it carries its own PDBRUN switches
  as `USER  PDBRUN  5`/`6` lines, so all three implementations consume
  it identically — the Rust suite (`shared_fixture_corpus_round_trips`)
  and the modern C++ suite (`Shared fixture corpus round-trips` in
  `test/record.cpp`) walk it parse → render → re-parse under the
  file-implied PDBRUN version, and the legacy-vs-modern parity harness
  (`make compare-parsers --baseline`, over the bb0032c dump) accepts it
  as an ordinary input tree, extending the frozen-legacy comparison to
  every corpus line (ZDATOM lines surface as the expected clamp class,
  salvage lines as the expected modern-gain class). Round-trip-only by
  design: the non-round-trip (input, canonical) pairs, typed-field
  pins, truncation/overlong/CRLF adversarial cases, and the quote-
  degeneration cycle stay in each language's code-side suite, which the
  corpus complements rather than replaces. 52 Rust tests green; the
  full C++ suite (2011 assertions, 58 cases) and the Python integration
  tests green.

- **Corpus parity (2026-12-05)**: `rust/examples/dump_json.rs` emits the
  crate's records in the C++ dump formats (`--dump-json`: every record's
  type, text and parsed fields; `--dump-atoms`: every atom field, ZDATOM
  records' standard fields included), and `tools/parity/run_all.sh` runs
  every check in one go: the Rust output byte for byte against the C++
  output on every file of the frozen snapshot (`rust_parity.py`) and on
  mutated files covering 75 of the 82 record types (`rust_fuzz.py`), and
  our atom fields against gemmi, an independent reader
  (`gemmi_check.py`). Data and per-run results:
  `/zdockdata/tests/libzdock`.

- **P1 — PDB wrapper and ZDOCK reader (2026-12-05)**: the first step past
  the record layer, toward the tools running on this crate. `zdock.rs`
  ports `zdock::ZDOCK` (old-style, new-style, switched and M-ZDOCK output,
  the same errors and messages, the same written text), `pdb.rs` ports
  `zdock::PDB` (records, atoms, models, the coordinate matrix, lookups,
  the centroid), and `error.rs` the exception classes. The C++ reader
  classifies a line by how many fields `sscanf` converts, so `cscan.rs`
  reproduces glibc `%lf`/`%d`, libstdc++ `>> double` and `printf %.Nf`
  exactly (`0e5`, `1ex`, `nan(1)`, hex floats, overflow). `linalg.rs`
  sums in Eigen 3.4's order (`packetwise_redux_impl`: rows 0-1 in one
  SSE2/NEON packet, four columns added pairwise; row 2 in order), so the
  centroid matches the default C++ build bit for bit; a `-march=native`
  AVX build sums differently, C++ and Rust alike. Records are owned once
  and the atom lists index them, which keeps the `shared_ptr` behavior
  (a matrix update shows in `records()`); a clone shares nothing. The
  filter applies while reading only, the one place the tools use it.
  Tests: `tests/zdock.rs` and `tests/pdb.rs` port the C++ suites;
  `tests/differential_zdock.rs` and `tests/differential_pdb.rs` compile
  the C++ classes (`rust/tests/cxx/`) and compare every value bit for
  bit on the fixtures and on mutated files (every ZDOCK error path and
  format; MODEL/ENDMDL mixes, bad model numbers, CRLF, overlong lines).
  CI's Rust job now checks out the submodules (Eigen). Next: the
  transforms (`TransformLigand`, `TransformMultimer`, Eigen operation
  order), constraints, then the seven tools.

- **P2 — transforms (2026-12-05)**: `transform.rs` ports `TransformUtil`,
  `TransformLigand` and `TransformMultimer` (`euler_rotation`,
  `LigandTransform`, `MultimerTransform`, `CHAINS`) on nalgebra
  (`Isometry3`, re-exported as `libpdb::nalgebra`). Decision: the
  transforms match the C++ classes to a tolerance, not bit for bit;
  reproducing Eigen's operation order (its SSE2 quaternion product,
  cofactor inverse and per-row dot-product orders, all probed) was
  possible but not worth hand-written linear algebra. The order and
  direction in which rotations and translations compose are the C++
  classes' exactly. `tests/transform.rs` ports the rotation, 2OOB pose
  and multimer suites; `tests/differential_transform.rs` compares the
  C++ classes on every fixture prediction (94,294 poses, every M-ZDOCK
  subunit) and on synthetic files of every format with grid cells
  outside the box: largest difference 4e-13, tolerance 1e-9. The
  centroid keeps its exact Eigen-order sum (`linalg.rs`). Next: the
  constraints, then the seven tools.

- **P3 — constraints (2026-12-05)**: `constraints.rs` ports `Constraint`
  and `Constraints` without a regex crate: a small backtracking matcher
  tries the C++ grammar's alternatives in `std::regex` order (so a blank
  chain between runs of blanks matches as in C++), numbers convert as
  `stoi`/`stod` (range errors fail), and the text writes the distance as
  `ostream` does (`%g`, `cscan::general`). `tests/constraints.rs` ports
  the C++ suite; `tests/differential_constraints.rs` compares the C++
  `operator>>`/`operator<<` on mutated lines (250,000 on two seeds, no
  difference). Next: the seven tools.

- **P4 — the seven tools (2026-12-05)**: `rust/src/bin/` holds `zdsplit`,
  `zdunsplit`, `centroids`, `createlig`, `createmultimer`, `constraints`
  and `pruning`, named and behaving as the C++ tools: the same options
  (GNU `getopt`, permuting, glibc's messages), the same usage and error
  output and exit codes, the same files and standard output. What they
  share is `libpdb::cli` (`parseInt`/`parseDouble`, `copath` with its
  trailing-slash quirk, record and ZDOCK output). Kept quirks: a negative
  `-n` means all predictions in `centroids` and is out of range in
  `createlig`/`createmultimer`, as the C++ `size_t` conversion has it.
  `tests/tools.rs` builds the C++ tools with GNU make into a scratch
  directory and runs both on 75 cases (every tool, every format, the
  error paths), comparing status, stderr, written files and stdout;
  coordinates may differ in the last printed digit, and none did.
  `pruning` on 10,000 predictions runs as fast as the C++ one (2.9 s)
  with identical output. On production data (2026-12-05, jumpy,
  `tools/parity/tools_corpus.py`): all 41,531 job folders of
  `/zdockdata/output` (37,052 with an output; 686 M-ZDOCK runs), the
  server's calls plus complexes, pruning, splitting and a constraints filter
  drawn from each job's atoms; 293,773 commands, every one identical in
  status, errors and bytes (984 of them errors in both), not one coordinate
  off in the last digit. Total time C++ / Rust: pruning 38.5 h / 40.5 h,
  every other tool equal or faster. Results:
  `/zdockdata/tests/libzdock/results/20261205-230113-tools-f13216fa4cde/`.
  Next: switch the server to the Rust tools.

## Role of the C++ rewrite

The C++ modernization (see `libpdbpp-rewrite-plan.md`) is complete and is the
**specification** for this port:

- `include/Record.hpp` defines the API surface: `RecordType`, `GfxType`,
  the payload structs, `ParseContext`/`WriteContext`, and the `Record` class.
- `src/record/Columns.*` own the per-family column layout tables; `Record.cpp`
  owns parsing and classification; `RecordText.cpp` owns formatting.
- `test/record.cpp` is the executable specification: frozen canonical record
  texts, parse field assertions, truncation/overflow pins, ZDATOM cases, and
  the wwPDB atom-tail salvage policy.

The Rust port reproduces the **modern** semantics (including the salvage
step, caller-owned PDBRUN state, and the deliberate deviations from legacy
quirks recorded in §4.3 of the rewrite plan) — not the retired legacy
behavior.

## Scope

- 1992 Brookhaven format + PDBRUN 5/6 USER records + zlab ZDATOM (same scope
  as the C++ class). New wwPDB v3.3+ records are a follow-up.
- A standalone Cargo crate. No FFI, no build-system coupling: `GNUmakefile`
  MUST remain the only native build system and MUST NOT gain Rust targets
  (mirrors how `python/` is an independent uv-managed project).
- Follow-up ports, now that the record layer is proven: the `zdock::PDB`
  wrapper and the ZDOCK reader (P1, done), then the transforms, the
  constraints and the CLI tools (see the progress log).

## Crate shape

| Item         | Choice                                                        |
| ------------ | ------------------------------------------------------------- |
| Folder       | `rust/` (repository root, sibling of `python/`)               |
| Crate        | `libpdb`, library-only, `version = "0.1.0"`                   |
| Edition      | 2024, toolchain pinned in `rust/rust-toolchain.toml`          |
| License      | BSD-2-Clause; every file carries the `copyright.txt` header as a `//` comment |
| Dependencies | nalgebra for the transforms (P2, a decision of 2026-12-05); otherwise none; dev-dependencies only for tests |

Module layout (mirrors the C++ files one-to-one so reviews can diff concepts):

| Module                | Ports                                                   |
| --------------------- | ------------------------------------------------------- |
| `record_type.rs`      | `RecordType`, `GfxType`, `to_string`                     |
| `payload.rs`          | `Residue`, `Zdatom`, and every payload struct            |
| `columns.rs`          | `ColumnSpec` tables and the bounded column walk          |
| `fields.rs`           | shared fixed-format field parser and emitter             |
| `record.rs`           | `Record`, `parse`, `chars`, `unknown_from`, `looks_like_coordinate`, `ParseContext`/`WriteContext` |
| `reader.rs`           | the pinned line-read semantics over `std::io::BufRead`   |

## Pinned semantics the port must reproduce

These are the load-bearing behaviors, each already pinned by a C++ test that
the Rust suite ports:

1. **Field parsing** (rewrite plan §4.1): strict form
   `[space*] [sign] digits [ '.' digits ]`; blanks parse as 0; `-.15` →
   `-0.15`; negative zero preserved; no exponents, `inf`/`nan`, hex, tabs, or
   inner blanks; digit accumulation against exact powers of ten — no
   general-purpose float parsing anywhere.
2. **Read defaults and mismatch**: end-of-line yields defaults (0 / 0.0 /
   empty / blank chars), a hard conversion mismatch fails the family attempt;
   truncated records parse with defaults and never fall back.
3. **Classification chain**: standard layout → ZDATOM (numeric-tail) →
   wwPDB-tail salvage → `unknownFrom` junk; `ParseContext::coordinate_rejections`
   counts coordinate-looking lines that parse as nothing.
4. **UNKNOWN junk**: the line right-aligned in 72 columns with `*` overflow.
5. **Formatting**: per-column justification/fill, `*` overflow, trailing
   blank trim, 80-column records, ZDATOM 82 columns; `MODEL` reads at 7–14
   and writes `%5d` at 11–15; `%D` renders zero as blanks; the pinned
   write-geometry splits (FTNOTE/REMARK vs AGRDES family, dual read/write
   tables for MODEL/REVDAT/OBSLTE/SPRSDE/SPLIT).
6. **USER records**: v5/v6 layout differences, v5 token/scanset parsers and
   precision-not-width `%-Ns` writes, count-zero suppressions, `USER → `
   fallbacks, PDBRUN version carried in the caller-owned context only.
7. **Line reading**: read up to 323 characters (the 4×81 getline buffer);
   a longer line fails the read and stops the loop; exactly one trailing CR
   is stripped.

## Phases

Each phase is a small, reviewable commit with `cargo fmt --check`,
`cargo clippy -- -D warnings`, and `cargo test` green.

| Phase | Deliverable | Gate |
| ----- | ----------- | ---- |
| R0 | Scaffold: crate, toolchain pin, license headers, README, CI/pre-commit decisions | `cargo test` on an empty lib green; no GNUmakefile changes |
| R1 | `RecordType` + `GfxType` + payload structs, `payload_for` | round-trip construction tests |
| R2 | `columns.rs` + `fields.rs`: column walk, fixed-format parse/emit primitives | unit tests on synthetic lines, truncation/overflow adversarial cases |
| R3 | `Record::parse`/`chars` for the simple families (UNKNOWN, END/ENDMDL, continuation + text) | golden texts ported from `test/record.cpp` |
| R4 | ATOM family: standard layout, ZDATOM 82-column table, fallback chain, salvage | ZDATOM charge cases incl. `-.15` and `*****` overflow |
| R5 | Residue-heavy families | golden parity per family |
| R6 | USER records v6 then v5, PDBRUN context handling | version-state and suppression tests |
| R7 | Full golden suite port; frozen canonical texts byte-identical | every `test/record.cpp` case has a Rust counterpart |

Exit criteria: the full ported golden suite is green; `cargo clippy` clean;
no C++ file modified.

## Risks

| Risk | Mitigation |
| ---- | ---------- |
| Float rendering differs from the C++ writer's `printf`/`%f`-family output | Both glibc and Rust core formatting are correctly rounded; still, R2 pins every emitter width/precision with adversarial values against the frozen C++ texts, and the charge/ZDATOM cases double as float-format canaries |
| Drift between the C++ class and the Rust port | The C++ suite stays the reference; R7 ports it wholesale, and any future C++ behavior change MUST update the Rust golden texts in the same review |
| Pre-commit hooks and CI do not know `rust/` | R0 records the decision: hooks treat `rust/` as project-owned files; CI gains an opt-in Rust job or documents why not |
| Scope creep into wrappers/tools | The scope table above; follow-ups get their own plan sections |

## Decisions (taken at R0)

- **Crate name**: `libpdb`, as planned.
- **Release flow**: development-only until the first consumer exists —
  `publish = false`, and the crate is not wired into the GNU make build, CI,
  or any release flow. A CI Rust job MAY be added together with that first
  consumer.
- **Differential check against the frozen legacy snapshot**: deferred at
  R0 (the ported golden suite alone gated R7); done 2026-12-05, see the
  corpus parity entry in the progress log.
