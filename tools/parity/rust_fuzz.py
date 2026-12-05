#!/usr/bin/env python3
# Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
# SPDX-License-Identifier: BSD-2-Clause
"""File-level differential fuzzing of the Rust and C++ record layers.

Builds files of mutated record lines (seeds: the shared fixture corpus,
which covers every record family, plus the test data and optionally a
lines file), with USER PDBRUN switches scattered through them, and runs
the C++ dump (`bin/compare_parsers --dump-json`) and the Rust dump
(`rust/target/release/examples/dump_json`) on each in both modes
(`--dump-json`, `--dump-atoms`): the outputs must be byte-identical, every
parsed field of every record family included. Differing files are kept in <output>/fail-NNNNNN.pdb with the
two dumps' differing records in <output>/failures.jsonl.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import random
import subprocess
import sys
import tempfile
from pathlib import Path

NUMBERS = [b"0.12345678901", b"-9223372036854775808", b"99999999999",
           b"1e5", b"nan", b"-.5", b"-0.0", b"123456.789", b"999999999",
           b"+3", b"0.0005", b"7", b"inf", b"-2147483649", b"0x1A", b"1.",
           b".", b"-", b"1e-320", b"4294967296"]
NAMES = [b"ATOM  ", b"HETATM", b"SIGATM", b"ANISOU", b"SIGUIJ", b"TER   ",
         b"HELIX ", b"SHEET ", b"TURN  ", b"SITE  ", b"SSBOND", b"CONECT",
         b"SEQRES", b"REMARK", b"USER  ", b"MODEL ", b"CRYST1", b"MTRIX1",
         b"ORIGX2", b"SCALE3", b"HET   ", b"FORMUL", b"REVDAT", b"MASTER",
         b"OBSLTE", b"SPRSDE", b"SPLIT ", b"TVECT ", b"SYMOP1", b"TRNSFM",
         b"JRNL  ", b"HEADER", b"TITLE ", b"COMPND", b"SOURCE", b"KEYWDS"]


def mutate(rng: random.Random, line: bytes) -> bytes:
    """The differential.rs mutations plus record-name swaps and odd bytes."""
    s = bytearray(line)
    for _ in range(rng.choice([0, 1, 1, 2, 4, 8])):
        if not s:
            s.extend(rng.choice(NAMES))
        i = rng.randrange(len(s))
        op = rng.randrange(14)
        if op <= 2:
            s[i] = rng.choice(b" 0123456789.-+*AZaz")
        elif op == 3:
            del s[i:]
        elif op == 4:
            s.insert(i, rng.choice(b" 09A-"))
        elif op == 5:
            del s[i]
        elif op == 6:
            number = rng.choice(NUMBERS)[:8].rjust(8)
            s[i:i + 8] = number
        elif op == 7:
            s = bytearray(bytes(s).lower())
        elif op == 8:
            s[i] = 0x80 + rng.randrange(0x80)
        elif op == 9:
            s[i:i] = b" " + rng.choice(NUMBERS) + b" "
        elif op == 10:
            s[0:6] = rng.choice(NAMES)  # another family's layout
        elif op == 11:
            s[i] = rng.choice([0x0D, 0x09, 0x0B, 0x0C, 0x00, 0x1B])
        elif op == 12:
            s.extend(b" " * rng.randrange(1, 260))  # long, maybe overlong
        else:
            j = rng.randrange(len(s))
            s[i], s[j] = s[j], s[i]
    return bytes(s).replace(b"\n", b" ")


def kind_key(line: bytes) -> bytes:
    """Seed grouping: the record name, the subtype for USER lines."""
    if line[:4].upper() == b"USER":
        return line[:16].upper().split(b"  ", 2)[-1].split(b" ")[0][:8] \
            if len(line) > 6 else b"USER"
    return line[:6].upper()


def group_seeds(lines: list[bytes]) -> list[list[bytes]]:
    """Seeds grouped by kind, so every family is picked equally often."""
    groups: dict[bytes, list[bytes]] = {}
    for line in lines:
        groups.setdefault(kind_key(line), []).append(line)
    return list(groups.values())


def seed_lines(root: Path, extra: list[Path]) -> list[bytes]:
    files = [root / "test/data/record_fixtures.pdb"]
    files += sorted((root / "test/data").glob("*/*.pdb"))
    files += extra
    lines: list[bytes] = []
    for path in files:
        data = [l for l in path.read_bytes().splitlines() if l]
        lines.extend(data if path.name == "record_fixtures.pdb"
                     else data[:400])
    return lines


def dump(binary: Path, path: Path, mode: str = "--dump-json") -> bytes:
    result = subprocess.run([str(binary), mode, str(path)],
                            capture_output=True, timeout=120, check=False)
    return (b"exit %d\n" % result.returncode) + result.stdout + result.stderr


def records_diff(cpp: bytes, rust: bytes) -> list[object]:
    try:
        left = json.loads(cpp.split(b"\n", 1)[1])
        right = json.loads(rust.split(b"\n", 1)[1])
    except (json.JSONDecodeError, IndexError):
        return [cpp[:300].decode("latin-1"), rust[:300].decode("latin-1")]
    out: list[object] = [[a, b] for a, b in zip(left["records"],
                                                right["records"]) if a != b]
    if len(left["records"]) != len(right["records"]):
        out.append(["record count", len(left["records"]),
                    len(right["records"])])
    if left["rejectedCoordinates"] != right["rejectedCoordinates"]:
        out.append(["rejectedCoordinates", left["rejectedCoordinates"],
                    right["rejectedCoordinates"]])
    return out[:5]


def one(index: int, seed: int, seeds: list[list[bytes]], lines: int,
        cpp: Path, rust: Path, output: Path) -> dict[str, object] | None:
    rng = random.Random(seed * 1_000_003 + index)
    body = []
    for _ in range(lines):
        if rng.random() < 0.03:
            body.append(b"USER  PDBRUN %d" % rng.choice([5, 6, 7]))
        body.append(mutate(rng, rng.choice(rng.choice(seeds))))
    data = b"\n".join(body) + (b"\n" if rng.random() < 0.9 else b"")
    with tempfile.NamedTemporaryFile(suffix=".pdb") as handle:
        handle.write(data)
        handle.flush()
        a = dump(cpp, Path(handle.name))
        b = dump(rust, Path(handle.name))
        atoms_a = dump(cpp, Path(handle.name), "--dump-atoms")
        atoms_b = dump(rust, Path(handle.name), "--dump-atoms")
    if a == b and atoms_a == atoms_b:
        return None
    keep = output / f"fail-{index:06d}.pdb"
    keep.write_bytes(data)
    atoms = [[x.decode("latin-1"), y.decode("latin-1")]
             for x, y in zip(atoms_a.splitlines(), atoms_b.splitlines())
             if x != y][:3]
    return {"file": keep.name,
            "differences": records_diff(a, b) if a != b else [],
            "atoms": atoms}


def main() -> int:
    root = Path(__file__).resolve().parents[2]
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--files", type=int, default=10_000)
    parser.add_argument("--lines", type=int, default=200)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--seed-file", type=Path, action="append",
                        default=[])
    parser.add_argument("--cpp", type=Path,
                        default=root / "bin" / "compare_parsers")
    parser.add_argument("--rust", type=Path, default=root / "rust" / "target"
                        / "release" / "examples" / "dump_json")
    options = parser.parse_args()
    options.output.mkdir(parents=True, exist_ok=True)
    lines = seed_lines(root, options.seed_file)
    seeds = group_seeds(lines)
    failures = 0
    with (options.output / "failures.jsonl").open("w") as log, \
            concurrent.futures.ThreadPoolExecutor(options.jobs) as pool:
        futures = [pool.submit(one, i, options.seed, seeds, options.lines,
                               options.cpp.resolve(), options.rust.resolve(),
                               options.output)
                   for i in range(options.files)]
        for future in futures:
            result = future.result()
            if result is not None:
                failures += 1
                log.write(json.dumps(result) + "\n")
                log.flush()
    total = options.files * options.lines
    print(f"seed {options.seed}: {options.files} files, ~{total} lines, "
          f"{len(lines)} seed lines in {len(seeds)} kinds, {failures} differing files")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
