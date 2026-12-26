#!/usr/bin/env python3
# Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
# SPDX-License-Identifier: BSD-2-Clause
"""Check our atom parsing against gemmi, an independent PDB reader.

The C++ and Rust record layers are compared with each other and with the
legacy parser elsewhere (rust_parity.py, snapshot.py); a bug all of them
share passes those checks. This one reads every file of a snapshot (or a
directory of PDB files) with gemmi and with our parser
(`bin/compare_parsers --dump-atoms`) and compares, atom by atom in file
order, the fields both define: atom name, altLoc, residue name, chain,
residue number, insertion code, record kind (ATOM/HETATM) and the
coordinates; occupancy, B-factor, element and charge on standard records
(ZDATOM lines carry mark_sur values in those columns, which gemmi reads as
occupancy and B-factor).

Every difference is counted by class with examples; a difference is a
question for the PDB format spec, not an automatic verdict either way.
Needs gemmi: run with `uv run --with gemmi==0.7.5 python -I
tools/parity/gemmi_check.py ...` (tools/parity/run_all.sh does).
"""

from __future__ import annotations

import argparse
import collections
import concurrent.futures
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Iterator

import gemmi  # pylint: disable=import-error

sys.path.insert(0, str(Path(__file__).resolve().parent))
import snapshot  # noqa: E402  pylint: disable=wrong-import-position

ATOM, HETATM = 2, 14
XYZ_TOLERANCE = 1e-9  # both read the same %8.3f text: only ulps may differ
# gemmi keeps occupancy and B-factor as 32-bit floats: %6.2f values agree
# to ~1e-5 relative
F32_TOLERANCE = 1e-4
CHARGE = re.compile(r"[0-9][+-]")  # columns 79-80 in the 1992 format
EXAMPLES = 8


def our_atoms(binary: Path, path: Path) -> list[list[object]]:
    result = subprocess.run([str(binary), "--dump-atoms", str(path)],
                            capture_output=True, timeout=600, check=False)
    if result.returncode != 0:
        raise RuntimeError(result.stderr.decode(errors="replace")[:300])
    return [json.loads(line) for line in result.stdout.splitlines()]


def gemmi_atoms(path: Path) -> list[tuple[object, ...]]:
    structure = gemmi.read_pdb(str(path))
    out = []
    for model in structure:
        for chain in model:
            for residue in chain:
                for atom in residue:
                    out.append((atom.name, atom.altloc, residue.name,
                                chain.name, residue.seqid.num,
                                residue.seqid.icode, atom.pos.x, atom.pos.y,
                                atom.pos.z, atom.occ, atom.b_iso,
                                atom.element.name, atom.charge,
                                residue.het_flag, atom.serial))
    return out


def blank(c: str) -> str:
    return "" if c in ("\0", " ") else c


def columns(raw: str, start: int, end: int) -> str:
    """1-based inclusive PDB columns of a raw line, blank when absent."""
    return raw[start - 1:end].strip()


def compare(ours: list[object], theirs: tuple[object, ...],
            raw: str) -> list[str]:
    """The differing field classes of one atom pair.

    Classes named expected:* are known format extensions where the two
    readers legitimately differ; every other class is unexpected.
    """
    (_, kind, _serial, name, alt, resname, chain, seq, icode, x, y, z,
     occ, temp, element, charge, _segid, zdatom) = ours
    (g_name, g_alt, g_resname, g_chain, g_seq, g_icode, gx, gy, gz, g_occ,
     g_b, g_element, g_charge, g_het, _) = theirs
    diffs = []
    if columns(raw, 21, 21):
        # a 4-character residue name in columns 18-21 (the 1992 format
        # leaves 21 blank): we keep the name, gemmi reads a 2-character
        # chain from 21-22
        if str(resname).strip() != g_resname or \
                blank(str(chain)) != g_chain.strip():
            diffs.append("expected:resname-col21")
        resname, chain = g_resname, g_chain
    if str(name).strip() != g_name:
        diffs.append("name")
    if blank(str(alt)) != blank(g_alt):
        diffs.append("altLoc")
    if str(resname).strip() != g_resname:
        diffs.append("resName")
    if blank(str(chain)) != g_chain.strip():
        diffs.append("chain")
    if seq != g_seq:
        diffs.append("seqNum")
    if blank(str(icode)) != blank(g_icode):
        diffs.append("iCode")
    if (kind == HETATM) != (g_het == "H"):
        diffs.append("hetFlag")
    for label, a, b in (("x", x, gx), ("y", y, gy), ("z", z, gz)):
        if abs(float(a) - b) > XYZ_TOLERANCE:  # type: ignore[arg-type]
            diffs.append(label)
    if zdatom is None:
        # blank or absent columns carry no value: we store 0 (as legacy
        # did), gemmi its own defaults
        if columns(raw, 55, 60) and occ is not None and \
                abs(float(occ) - g_occ) > F32_TOLERANCE:  # type: ignore[arg-type]
            diffs.append("occupancy")
        if columns(raw, 61, 66) and temp is not None and \
                abs(float(temp) - g_b) > F32_TOLERANCE:  # type: ignore[arg-type]
            diffs.append("tempFactor")
        if str(element).strip() and \
                str(element).strip().upper() != g_element.upper():
            # gemmi turns a symbol that is no element (a PDBQT atom type
            # such as "A") into X; we keep the text
            diffs.append("expected:unknown-element" if g_element == "X"
                         else "element")
        text = str(charge).strip()
        if text:
            if not CHARGE.fullmatch(text):
                # not the spec's digit + sign (PDBQT puts atom types in
                # these columns): gemmi drops it, we keep the text
                diffs.append("expected:nonstandard-charge")
            elif int(text[0]) * (-1 if text[1] == "-" else 1) != g_charge:
                diffs.append("charge")
    return diffs


def check_file(label: str, path: Path, binary: Path) -> dict[str, object]:
    raw_lines = path.read_bytes().decode("latin-1").split("\n")
    ours = [a for a in our_atoms(binary, path) if a[1] in (ATOM, HETATM)]
    try:
        theirs = gemmi_atoms(path)
    except (RuntimeError, ValueError) as error:
        # an mmCIF file uploaded as PDB: gemmi refuses it, our parser reads
        # its ATOM rows as garbage atoms (www refuses mmCIF since 2026-12-05)
        if any(line[:11].lower().startswith(("data_", "loop_", "_atom_site."))
               for line in raw_lines):
            return {"path": label, "atoms": len(ours),
                    "expected:mmcif-file": str(error)}
        if str(error).startswith("Wrong format for charge"):
            # columns 79-80 hold text that is no charge: gemmi refuses the
            # whole file, we keep the text
            return {"path": label, "atoms": len(ours),
                    "expected:gemmi-refuses-charge": str(error)}
        return {"path": label, "atoms": len(ours), "gemmi_error": str(error)}
    result: dict[str, object] = {"path": label, "atoms": len(ours)}
    if len(ours) != len(theirs):
        ends = [n for n, line in enumerate(raw_lines, 1)
                if line.rstrip() in ("END", "end")]
        stars = sum(1 for line in raw_lines
                    if line[:6].upper() in ("ATOM  ", "HETATM")
                    and "*" in line[30:54])
        if ends and len(theirs) == sum(1 for a in ours if int(a[0]) < ends[0]):  # type: ignore[call-overload]
            # gemmi stops at the first END record; we read on (as legacy
            # did), so a file of several structures pasted together is one
            # structure to us: compare what both read
            result["expected:read-past-end"] = [len(ours), len(theirs)]
            ours = [a for a in ours if int(a[0]) < ends[0]]  # type: ignore[call-overload]
        elif stars and len(ours) + stars == len(theirs):
            # coordinates printed as ***** (too wide for the column): we
            # refuse those atoms, gemmi reads the stars as 0
            result["expected:star-coordinates"] = [len(ours), len(theirs)]
            return result
        else:
            result["count"] = [len(ours), len(theirs)]
            return result
    # gemmi regroups residues and chains (a complex whose two molecules
    # share chain A and restart their serials comes back reordered), so
    # atoms pair first on their whole identity, then leftovers by serial
    def identity(serial: object, name: object, resname: object, seq: object,
                 icode: object, chain: object) -> tuple[object, ...]:
        return (int(serial), str(name).strip(), str(resname).strip(), seq,  # type: ignore[call-overload]
                blank(str(icode)), blank(str(chain)).strip())

    # (with the coordinates first: a file of several ligand poses repeats
    # the same serials, names and residue in every pose)
    def place(x: object, y: object, z: object) -> tuple[float, ...]:
        return tuple(round(float(v), 3) for v in (x, y, z))  # type: ignore[arg-type]

    by_place: dict[tuple[object, ...], collections.deque[int]] = {}
    by_identity: dict[tuple[object, ...], collections.deque[int]] = {}
    by_serial: dict[int, collections.deque[int]] = {}
    for index, atom in enumerate(theirs):
        key = identity(atom[-1], atom[0], atom[2], atom[4], atom[5], atom[3])
        by_place.setdefault(key + place(*atom[6:9]),
                            collections.deque()).append(index)
        by_identity.setdefault(key, collections.deque()).append(index)
        by_serial.setdefault(int(atom[-1]), collections.deque()).append(index)  # type: ignore[call-overload]
    used = [False] * len(theirs)
    pairs: list[tuple[list[object], int | None]] = []

    def take(queue: collections.deque[int] | None) -> int | None:
        while queue and used[queue[0]]:
            queue.popleft()
        if not queue:
            return None
        index = queue.popleft()
        used[index] = True
        return index

    unplaced = []
    for a in ours:
        key = identity(a[2], a[3], a[5], a[7], a[8], a[6])
        index = take(by_place.get(key + place(*a[9:12])))
        if index is None:
            unplaced.append(a)
        else:
            pairs.append((a, index))
    leftovers = []
    for a in unplaced:
        index = take(by_identity.get(identity(a[2], a[3], a[5], a[7], a[8], a[6])))
        if index is None:
            leftovers.append(a)
        else:
            pairs.append((a, index))
    for a in leftovers:
        pairs.append((a, take(by_serial.get(int(a[2])))))  # type: ignore[call-overload]
    classes: collections.Counter[str] = collections.Counter()
    examples: dict[str, list[object]] = {}
    for a, index in sorted(pairs, key=lambda pair: int(pair[0][0])):  # type: ignore[call-overload]
        raw = raw_lines[int(a[0]) - 1]  # type: ignore[call-overload]
        found = (compare(a, theirs[index], raw) if index is not None
                 else ["unpaired"])
        for klass in found:
            classes[klass] += 1
            bucket = examples.setdefault(klass, [])
            if len(bucket) < 2:
                bucket.append({"line": a[0], "raw": raw, "ours": a,
                               "gemmi": None if index is None
                               else list(theirs[index])})
    if classes:
        result["classes"] = dict(classes)
        result["examples"] = examples
    return result


def snapshot_files(snap: Path, zstdio: Path, limit: int, skip: int = 0
                   ) -> Iterator[tuple[str, bytes]]:
    manifest = json.loads((snap / "manifest.json").read_text("utf-8"))
    count = skipped = 0
    for chunk in snapshot.as_list(manifest["chunks"]):
        for entry in snapshot.stream_chunk(snap, zstdio,
                                           snapshot.as_str(chunk["name"])):
            if skipped < skip:
                skipped += 1
                continue
            raw = [snapshot.as_str(r["raw"])
                   for r in snapshot.as_list(entry["records"])]
            body = "\n".join(raw) + ("\n" if raw else "")
            yield snapshot.as_str(entry["path"]), body.encode("latin-1")
            count += 1
            if limit and count >= limit:
                return


def directory_files(root: Path, limit: int) -> Iterator[tuple[str, bytes]]:
    for count, path in enumerate(sorted(root.rglob("*.pdb")), 1):
        yield str(path), path.read_bytes()
        if limit and count >= limit:
            return


def work(label: str, data: bytes, binary: Path) -> dict[str, object]:
    directory = Path(tempfile.mkdtemp(prefix="gemmi-check-"))
    try:
        path = directory / "input.pdb"
        path.write_bytes(data)
        return check_file(label, path, binary)
    finally:
        shutil.rmtree(directory, ignore_errors=True)


def main() -> int:
    root = Path(__file__).resolve().parents[2]
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--snapshot", type=Path)
    source.add_argument("--input", type=Path, help="a directory of .pdb")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--binary", type=Path,
                        default=root / "bin" / "compare_parsers")
    parser.add_argument("--zstdio", type=Path,
                        default=root / "bin" / "zstdio")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--max-files", type=int, default=0)
    parser.add_argument("--skip-files", type=int, default=0,
                        help="start after this many snapshot files")
    options = parser.parse_args()
    options.output.mkdir(parents=True, exist_ok=True)
    files = (snapshot_files(options.snapshot.resolve(),
                            options.zstdio.resolve(), options.max_files,
                            options.skip_files)
             if options.snapshot else
             directory_files(options.input, options.max_files))

    totals: collections.Counter[str] = collections.Counter()
    examples: dict[str, list[object]] = {}
    seen = atoms = 0
    with (options.output / "files.jsonl").open("w", encoding="utf-8") as log, \
            concurrent.futures.ThreadPoolExecutor(options.jobs) as pool:
        pending: list[concurrent.futures.Future] = []
        exhausted = False
        while pending or not exhausted:
            while not exhausted and len(pending) < options.jobs * 4:
                item = next(files, None)
                if item is None:
                    exhausted = True
                    break
                pending.append(pool.submit(work, item[0], item[1],
                                           options.binary.resolve()))
            if not pending:
                break
            result = pending.pop(0).result()
            seen += 1
            atoms += int(result["atoms"])  # type: ignore[call-overload]
            keys = [k for k in ("gemmi_error", "count", "expected:mmcif-file",
                                "expected:gemmi-refuses-charge",
                                "expected:read-past-end",
                                "expected:star-coordinates")
                    if k in result]
            for key in keys:
                totals[f"file:{key}"] += 1
                bucket = examples.setdefault(f"file:{key}", [])
                if len(bucket) < EXAMPLES:
                    bucket.append({k: result[k] for k in ("path", key)})
            for klass, n in dict(result.get("classes", {})).items():  # type: ignore[call-overload]
                totals[klass] += n
                bucket = examples.setdefault(klass, [])
                if len(bucket) < EXAMPLES:
                    bucket.append({"path": result["path"],
                                   **result["examples"][klass][0]})  # type: ignore[index]
            if keys or "classes" in result:
                log.write(json.dumps(result) + "\n")
                log.flush()
            if seen % 5000 == 0:
                print(f"{seen} files, {atoms} atoms, {dict(totals)}",
                      flush=True)
    summary = {"files": seen, "atoms": atoms, "gemmi": gemmi.__version__,
               "differences": dict(totals), "examples": examples}
    (options.output / "summary.json").write_text(
        json.dumps(summary, indent=1) + "\n", "utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k != "examples"},
                     indent=1))
    unexpected = {k: v for k, v in totals.items()
                  if not k.removeprefix("file:").startswith("expected:")}
    summary["unexpected"] = sum(unexpected.values())
    (options.output / "summary.json").write_text(
        json.dumps(summary, indent=1) + "\n", "utf-8")
    print("gemmi check: no unexpected differences" if not unexpected else
          f"gemmi check: {summary['unexpected']} unexpected differences "
          "to review (summary.json)")
    return 0 if not unexpected else 1


if __name__ == "__main__":
    sys.exit(main())
