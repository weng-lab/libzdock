#!/usr/bin/env python3
# Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
# SPDX-License-Identifier: BSD-2-Clause
"""Compare the Rust record layer with the C++ one over the frozen snapshot.

For every file in a legacy snapshot (tools/parity/snapshot.py), write its
frozen raw lines to a scratch file once, run the C++ dump
(`bin/compare_parsers`) and the Rust dump
(`rust/target/release/examples/dump_json`) on it in both modes, and require
byte-identical output: `--dump-json` (record types, rendered texts, every
parsed field, the rejected-coordinate count) and `--dump-atoms` (every
atom field, ZDATOM records' standard fields included). No difference class is
expected. Every differing file is written to <output>/diffs.jsonl with the
first differing records of each side; a summary goes to stdout and
<output>/summary.json.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Iterator

sys.path.insert(0, str(Path(__file__).resolve().parent))
import snapshot  # noqa: E402  pylint: disable=wrong-import-position


MODES = ("--dump-json", "--dump-atoms")


def run_dump(binary: Path, mode: str, scratch: Path) -> bytes:
    """One dump's stdout; raises on a failed run."""
    result = subprocess.run([str(binary), mode, str(scratch)],
                            capture_output=True, timeout=600, check=False)
    if result.returncode != 0:
        raise RuntimeError(f"{binary.name} exit {result.returncode}: "
                           f"{result.stderr.decode(errors='replace')[:300]}")
    return result.stdout


def first_differences(cpp: bytes, rust: bytes, limit: int = 3
                      ) -> list[dict[str, object]]:
    """The first differing records, parsed when the JSON allows."""
    try:
        left = json.loads(cpp)
        right = json.loads(rust)
    except json.JSONDecodeError as error:
        return [{"unparsed": str(error), "cpp": cpp[:400].decode(),
                 "rust": rust[:400].decode()}]
    out: list[dict[str, object]] = []
    for a, b in zip(left["records"], right["records"]):
        if a != b:
            out.append({"cpp": a, "rust": b})
            if len(out) >= limit:
                break
    if len(left["records"]) != len(right["records"]):
        out.append({"record_count": [len(left["records"]),
                                     len(right["records"])]})
    if left.get("rejectedCoordinates") != right.get("rejectedCoordinates"):
        out.append({"rejectedCoordinates": [left.get("rejectedCoordinates"),
                                            right.get("rejectedCoordinates")]})
    return out


def check(entry: dict[str, object], cpp_bin: Path, rust_bin: Path
          ) -> tuple[str, int, list[dict[str, object]] | None]:
    """(path, record count, None when identical else the differences)."""
    raw = [snapshot.as_str(r["raw"])
           for r in snapshot.as_list(entry["records"])]
    directory = Path(tempfile.mkdtemp(prefix="rust-parity-"))
    try:
        scratch = directory / "frozen.pdb"
        body = "\n".join(raw)
        if body:
            body += "\n"
        scratch.write_bytes(body.encode("latin-1"))
        outputs = [(mode, run_dump(cpp_bin, mode, scratch),
                    run_dump(rust_bin, mode, scratch)) for mode in MODES]
    finally:
        shutil.rmtree(directory, ignore_errors=True)
    path = snapshot.as_str(entry["path"])
    differences: list[dict[str, object]] = []
    for mode, cpp, rust in outputs:
        if cpp == rust:
            continue
        if mode == "--dump-json":
            differences += first_differences(cpp, rust)
        else:
            pairs = [{"cpp": a.decode("latin-1"), "rust": b.decode("latin-1")}
                     for a, b in zip(cpp.splitlines(), rust.splitlines())
                     if a != b][:3]
            differences.append({"atoms": pairs or "line count differs"})
    return path, len(raw), differences or None


def main() -> int:
    root = Path(__file__).resolve().parents[2]
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--snapshot", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--cpp", type=Path,
                        default=root / "bin" / "compare_parsers")
    parser.add_argument("--rust", type=Path, default=root / "rust" / "target"
                        / "release" / "examples" / "dump_json")
    parser.add_argument("--zstdio", type=Path,
                        default=root / "bin" / "zstdio")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--max-files", type=int, default=0)
    options = parser.parse_args()

    snap = options.snapshot.resolve()
    manifest = json.loads((snap / "manifest.json").read_text("utf-8"))
    options.output.mkdir(parents=True, exist_ok=True)
    names = [snapshot.as_str(c["name"])
             for c in snapshot.as_list(manifest["chunks"])]

    def entries() -> Iterator[dict[str, object]]:
        count = 0
        for name in names:
            for entry in snapshot.stream_chunk(snap, options.zstdio.resolve(),
                                               name):
                yield entry
                count += 1
                if options.max_files and count >= options.max_files:
                    return

    files = records = differing = 0
    errors: list[str] = []
    window = options.jobs * 4
    with (options.output / "diffs.jsonl").open("w", encoding="utf-8") as diffs, \
            concurrent.futures.ThreadPoolExecutor(options.jobs) as pool:
        pending: list[concurrent.futures.Future] = []
        source = entries()
        exhausted = False
        while pending or not exhausted:
            while not exhausted and len(pending) < window:
                entry = next(source, None)
                if entry is None:
                    exhausted = True
                    break
                pending.append(pool.submit(check, entry, options.cpp.resolve(),
                                           options.rust.resolve()))
            if not pending:
                break
            future = pending.pop(0)
            try:
                path, count, difference = future.result()
            except Exception as error:  # pylint: disable=broad-except
                errors.append(str(error))
                continue
            files += 1
            records += count
            if difference is not None:
                differing += 1
                diffs.write(json.dumps({"path": path,
                                        "differences": difference}) + "\n")
                diffs.flush()
            if files % 5000 == 0:
                print(f"{files} files, {records} records, {differing} "
                      f"differing, {len(errors)} errors", flush=True)

    complete = options.max_files or files == snapshot.as_int(manifest["files"])
    summary = {"snapshot": str(snap), "manifest_files": manifest["files"],
               "manifest_records": manifest["records"], "files": files,
               "records": records, "differing_files": differing,
               "errors": errors[:50], "error_count": len(errors)}
    (options.output / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", "utf-8")
    print(json.dumps(summary, indent=2))
    ok = differing == 0 and not errors and complete
    print("rust parity PASSED" if ok else "rust parity FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
