#!/usr/bin/env python3
# Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
# SPDX-License-Identifier: BSD-2-Clause

"""The seven tools, C++ against Rust, on production job outputs.

For each job folder under --root (/zdockdata/output/<ab>/<cd>/<uuid>) with
a ZDOCK or M-ZDOCK output, runs the same commands with the C++ tools and
the Rust tools, from inside the job folder as the server does (the
structures resolve next to the output file), and compares them: the exit
status, the error output (the program path aside, without the duration
line), the standard output and the files written. Coordinates may differ in
the last printed digit (the Rust transforms agree with Eigen to rounding,
not bit for bit); every other byte must match.

The commands are the server's (createlig -n N, centroids -n 500,
createmultimer -n N) and more: complexes and all records, pruning (default
and -C), splitting and joining, and a constraints filter with constraints
made from atoms of the job's own structures. Nothing is written in the
job folders: split files and constraints go to a scratch folder.

  tools_corpus.py --cxx DIR --rust DIR --output DIR [--root DIR]
      [--max-jobs N] [--seed S] [--jobs N] [--max-prune N]

Writes <output>/summary.json and <output>/differences.jsonl (the first
difference of each differing command). Exit status 0 when no command
differs.
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path

OUTPUT_NAMES = ("zdock.out",)
TIMEOUT = 900


def list_jobs(root: Path, threads: int = 32) -> list[Path]:
    """Every <ab>/<cd>/<uuid> folder, listed in parallel (CephFS is slow)."""

    def under(ab: Path) -> list[Path]:
        found = []
        try:
            for cd in os.scandir(ab):
                if cd.is_dir():
                    found += [Path(j.path) for j in os.scandir(cd.path) if j.is_dir()]
        except OSError:
            pass
        return found

    tops = [Path(e.path) for e in os.scandir(root) if e.is_dir()]
    with cf.ThreadPoolExecutor(threads) as pool:
        jobs = [j for part in pool.map(under, tops) for j in part]
    return sorted(jobs)


def output_file(job: Path) -> Path | None:
    for name in OUTPUT_NAMES:
        if (job / name).is_file():
            return job / name
    outs = sorted(p for p in job.glob("*.out") if p.is_file())
    return outs[0] if outs else None


def header(zdock_out: Path) -> tuple[str, list[str], int]:
    """(kind, structure file names (receptor first), prediction count) from the header."""
    lines = zdock_out.read_bytes().decode("latin-1").splitlines()
    first = lines[0].split() if lines else []
    if len(first) == 2:
        kind, names, size = "zdock", [lines[2], lines[3]], 4
    elif len(first) == 3 and len(lines) > 2 and len(lines[2].split()) == 4:
        kind, names, size = "mzdock", [lines[2]], 3
    else:
        kind, names, size = "zdock", lines[3:5], 5
        if first[2] == "1":  # switched: the ligand's line comes first
            names = names[::-1]
    files = [n.split()[0] if n.split() else "" for n in names]
    return kind, files, max(0, len(lines) - size)


NAME = re.compile(r"^[A-Z0-9]+$")


def atoms(pdb: Path) -> list[tuple[str, str, str, str, str]]:
    """(serial, name, resName, chain, resSeq) of ATOM records a constraint can name."""
    found = []
    try:
        text = pdb.read_bytes().decode("latin-1")
    except OSError:
        return found
    for line in text.splitlines():
        if not line.startswith("ATOM  ") or len(line) < 27:
            continue
        serial, name, res = line[6:11].strip(), line[12:16].strip(), line[17:20].strip()
        chain, seq = line[21], line[22:26].strip()
        if (serial.isdigit() and NAME.match(name) and NAME.match(res)
                and chain.strip() and re.match(r"^-?[0-9]+$", seq)):
            found.append((serial, name, res, chain, seq))
    return found


def constraints(job: Path, files: list[str], rng: random.Random) -> str | None:
    """Two constraints between atoms of the job's structures: an upper and a lower bound."""
    paths = [Path(f) if f.startswith("/") else job / f for f in files]
    rec = atoms(paths[0]) if paths else []
    lig = atoms(paths[-1]) if paths else []
    if not rec or not lig:
        return None
    lines = []
    for bound, kind in ((rng.choice((12.0, 20.0, 30.0)), "MAX"), (rng.choice((3.0, 8.0)), "MIN")):
        a, b = rng.choice(rec), rng.choice(lig)
        lines.append(" ".join((*a, *b, f"{bound:.1f}", kind)))
    return "\n".join(lines) + "\n"


def commands(zdock_name: str, kind: str, npreds: int, scratch: Path, cons: Path | None,
             max_prune: int) -> list[tuple[str, list[str], Path | None]]:
    """(tool, arguments, folder it writes to) per command."""
    last = str(max(npreds, 1))
    cmds: list[tuple[str, list[str], Path | None]] = []
    if kind == "zdock":
        cmds += [
            ("centroids", ["-n", "500", zdock_name], None),
            ("createlig", ["-n", "1", zdock_name], None),
            ("createlig", ["-n", last, zdock_name], None),
            ("createlig", ["-c", "-a", "-n", "2", zdock_name], None),
        ]
    else:
        cmds += [
            ("createmultimer", ["-n", "1", zdock_name], None),
            ("createmultimer", ["-a", "-n", last, "-m", "1", zdock_name], None),
            ("centroids", ["-n", "3", zdock_name], None),  # the error path
        ]
    if npreds <= max_prune:
        cmds += [
            ("pruning", [zdock_name], None),
            ("pruning", ["-C", "-c", "6", zdock_name], None),
        ]
    split = scratch / "split"
    cmds.append(("zdsplit", ["-n", "500", "-p", f"{split}/part.", zdock_name], split))
    if cons is not None:
        cmds.append(("constraints", [zdock_name, str(cons)], None))
    return cmds


COORD = re.compile(r"^(ATOM  |HETATM)")


def coordinates_close(a: str, b: str) -> bool:
    if not (COORD.match(a) and COORD.match(b)) or len(a) != len(b) or len(a) < 54:
        return False
    if a[:30] != b[:30] or a[54:] != b[54:]:
        return False
    for k in range(3):
        try:
            x, y = float(a[30 + 8 * k:38 + 8 * k]), float(b[30 + 8 * k:38 + 8 * k])
        except ValueError:
            return False
        if abs(x - y) > 0.0011:
            return False
    return True


def compare_text(what: str, c: bytes, r: bytes) -> tuple[int, str | None]:
    """(coordinate-only differences, first real difference)."""
    if c == r:
        return 0, None
    cl, rl = c.decode("latin-1").split("\n"), r.decode("latin-1").split("\n")
    if len(cl) != len(rl):
        return 0, f"{what}: {len(cl)} lines in C++, {len(rl)} in Rust"
    close = 0
    for i, (a, b) in enumerate(zip(cl, rl)):
        if a != b:
            if coordinates_close(a, b):
                close += 1
            else:
                return close, f"{what} line {i + 1}: C++ {a[:100]!r} Rust {b[:100]!r}"
    return close, None


def run(exe: Path, args: list[str], cwd: Path, writes: Path | None) -> dict:
    if writes is not None:
        shutil.rmtree(writes, ignore_errors=True)
        writes.mkdir(parents=True)
    start = time.monotonic()
    try:
        p = subprocess.run([str(exe), *args], cwd=cwd, capture_output=True, timeout=TIMEOUT)
        status, out, err = p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired:
        status, out, err = "timeout", b"", b""
    seconds = time.monotonic() - start
    text = err.decode("latin-1").replace(str(exe), "PROG")
    err_lines = [l for l in text.splitlines(keepends=True) if not l.startswith("duration: ")]
    files = {}
    if writes is not None:
        files = {f.name: f.read_bytes() for f in sorted(writes.iterdir())}
    return {"status": status, "out": out, "err": "".join(err_lines), "files": files,
            "seconds": seconds}


def check_job(job_str: str, cxx: str, rust: str, seed: int, max_prune: int) -> list[dict]:
    job = Path(job_str)
    zdock_out = output_file(job)
    if zdock_out is None:
        return [{"job": job.name, "tool": "-", "outcome": "no-output"}]
    try:
        kind, files, npreds = header(zdock_out)
    except (OSError, IndexError):
        return [{"job": job.name, "tool": "-", "outcome": "unreadable"}]
    rng = random.Random(f"{seed}:{job.name}")
    results = []
    with tempfile.TemporaryDirectory(prefix="tools-corpus-") as tmp:
        scratch = Path(tmp)
        cons = None
        text = constraints(job, files, rng)
        if text is not None:
            cons = scratch / "job.cons"
            cons.write_text(text)
        for tool, args, writes in commands(zdock_out.name, kind, npreds, scratch, cons, max_prune):
            sides = []
            for side, bindir in (("cxx", cxx), ("rust", rust)):
                w = writes.with_name(f"{writes.name}-{side}") if writes else None
                a = [x.replace(str(writes), str(w)) for x in args] if writes else args
                r = run(Path(bindir) / tool, a, job, w)
                if w is not None:
                    r["err"] = r["err"].replace(str(w), str(writes))
                sides.append(r)
            c, r = sides
            problems, close = [], 0
            if c["status"] != r["status"]:
                problems.append(f"status {c['status']} vs {r['status']}")
            if c["err"] != r["err"]:
                problems.append(f"stderr: C++ {c['err'][-300:]!r} Rust {r['err'][-300:]!r}")
            n, diff = compare_text("stdout", c["out"], r["out"])
            close += n
            if diff:
                problems.append(diff)
            if sorted(c["files"]) != sorted(r["files"]):
                problems.append(f"files {sorted(c['files'])} vs {sorted(r['files'])}")
            else:
                for name in c["files"]:
                    n, diff = compare_text(name, c["files"][name], r["files"][name])
                    close += n
                    if diff:
                        problems.append(diff)
            outcome = "differ" if problems else ("close" if close else "identical")
            results.append({
                "job": job.name, "kind": kind, "npreds": npreds, "tool": tool,
                "args": " ".join(args), "outcome": outcome,
                "failed": c["status"] != 0, "close_lines": close,
                "cxx_s": c["seconds"], "rust_s": r["seconds"],
                "problems": problems[:3],
            })
    return results


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--root", type=Path, default=Path("/zdockdata/output"))
    ap.add_argument("--cxx", type=Path, required=True, help="folder of the C++ tools")
    ap.add_argument("--rust", type=Path, required=True, help="folder of the Rust tools")
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--max-jobs", type=int, default=0, help="a seeded sample (0: all)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--jobs", type=int, default=max(2, (os.cpu_count() or 4) - 2))
    ap.add_argument("--max-prune", type=int, default=6000,
                    help="run pruning only on outputs with at most this many predictions")
    o = ap.parse_args()
    o.cxx, o.rust = o.cxx.resolve(), o.rust.resolve()
    o.output.mkdir(parents=True, exist_ok=True)

    t0 = time.monotonic()
    jobs = list_jobs(o.root)
    print(f"{len(jobs)} job folders listed in {time.monotonic() - t0:.0f}s", flush=True)
    if o.max_jobs and o.max_jobs < len(jobs):
        jobs = sorted(random.Random(o.seed).sample(jobs, o.max_jobs))

    outcomes: Counter[tuple[str, str]] = Counter()
    times: dict[str, list[float]] = {}
    close_lines = 0
    differing = 0
    done = 0
    with open(o.output / "differences.jsonl", "w") as diffs, \
            cf.ProcessPoolExecutor(o.jobs) as pool:
        futures = [pool.submit(check_job, str(j), str(o.cxx), str(o.rust), o.seed, o.max_prune)
                   for j in jobs]
        for fut in cf.as_completed(futures):
            for r in fut.result():
                key = r["tool"]
                outcomes[(key, r["outcome"] + ("-error" if r.get("failed") else ""))] += 1
                if "cxx_s" in r:
                    t = times.setdefault(key, [0.0, 0.0])
                    t[0] += r["cxx_s"]
                    t[1] += r["rust_s"]
                close_lines += r.get("close_lines", 0)
                if r["outcome"] == "differ":
                    differing += 1
                    diffs.write(json.dumps(r) + "\n")
                    diffs.flush()
            done += 1
            if done % 200 == 0 or done == len(jobs):
                print(f"{done}/{len(jobs)} jobs, {differing} differing commands, "
                      f"{time.monotonic() - t0:.0f}s", flush=True)

    table: dict[str, dict[str, int]] = {}
    for (tool, outcome), n in sorted(outcomes.items()):
        table.setdefault(tool, {})[outcome] = n
    summary = {
        "jobs": len(jobs), "differing_commands": differing,
        "coordinate_last_digit_lines": close_lines, "outcomes": table,
        "seconds_cxx_rust": {k: [round(a, 1), round(b, 1)] for k, (a, b) in sorted(times.items())},
        "seed": o.seed, "root": str(o.root),
    }
    (o.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return 1 if differing else 0


if __name__ == "__main__":
    sys.exit(main())
