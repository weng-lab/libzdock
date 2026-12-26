# Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
# SPDX-License-Identifier: BSD-2-Clause

"""Integration tests for the compiled libzdock command-line tools."""

import subprocess
import tempfile
import unittest
from pathlib import Path

from zdock import ZDOCK

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "test" / "data"
BIN = ROOT / "bin"
ATOM = "ATOM      1  CA  GLY A   1       1.000   2.000   3.000  1.00 10.00           C"


class CLITests(unittest.TestCase):
    """Exercise CLI validation and output boundaries through built binaries."""

    def run_tool(self, tool: str, *arguments: str) -> subprocess.CompletedProcess[str]:
        """Run one built tool with a bounded timeout and captured text output.

        Args:
            tool: Executable name beneath the repository's bin directory.
            arguments: Command-line arguments passed to the executable.

        Returns:
            The completed process without raising for a nonzero exit status.
        """
        return subprocess.run(
            [str(BIN / tool), *arguments],
            check=False,
            capture_output=True,
            text=True,
            timeout=30,
        )

    def test_split_preserves_a_partial_final_chunk(self) -> None:
        """Splitting retains predictions from a non-full final chunk."""
        source = DATA / "2OOB" / "zdock.out.pruned"
        with tempfile.TemporaryDirectory() as directory:
            prefix = Path(directory) / "chunk."
            result = self.run_tool("zdsplit", "-n", "100", "-p", str(prefix), str(source))

            self.assertEqual(result.returncode, 0, result.stderr)
            chunks = [Path(f"{prefix}{suffix}") for suffix in ("aaaa", "aaab", "aaac")]
            self.assertEqual(
                [ZDOCK(path).npredictions for path in chunks],
                [100, 100, 92],
            )
            self.assertEqual(
                sum(ZDOCK(path).npredictions for path in chunks),
                ZDOCK(source).npredictions,
            )

    def test_numeric_options_fail_without_terminating(self) -> None:
        """Malformed numeric options produce ordinary nonzero CLI exits."""
        cases = (
            ("createlig", "-n"),
            ("createmultimer", "-n"),
            ("centroids", "-n"),
            ("pruning", "-c"),
            ("zdsplit", "-n"),
        )
        for tool, option in cases:
            with self.subTest(tool=tool):
                result = self.run_tool(tool, option, "not-a-number")
                self.assertEqual(result.returncode, 1)
                self.assertIn("Invalid numeric option", result.stderr)
                trailing = self.run_tool(tool, option, "1x")
                self.assertEqual(trailing.returncode, 1)
                self.assertIn("Invalid numeric option", trailing.stderr)

    def test_split_rejects_zero_chunk_size(self) -> None:
        """Every requested output chunk must contain at least one pose."""
        source = DATA / "2OOB" / "zdock.out.pruned"
        result = self.run_tool("zdsplit", "-n", "0", str(source))

        self.assertEqual(result.returncode, 1)
        self.assertIn("Chunk size must be greater than zero", result.stderr)

    def test_multimer_rejects_unsupported_components(self) -> None:
        """Component selection cannot index outside the chain alphabet."""
        source = DATA / "ZDOCK" / "mzdock.out"
        result = self.run_tool("createmultimer", "-m", "-2", str(source))

        self.assertEqual(result.returncode, 1)
        self.assertIn("Invalid component", result.stderr)

    def test_multimer_builds_a_c2_dimer(self) -> None:
        """Symmetry-two M-ZDOCK output yields exactly two equal-sized chains."""
        source = DATA / "ZDOCK" / "mzdock_c2.out"
        atoms = (
            "ATOM      1  N   GLY A   1       1.000   2.000   3.000  1.00 10.00           N\n"
            "ATOM      2  CA  GLY A   1       4.000   5.000   6.000  1.00 10.00           C\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            receptor = Path(directory) / "monomer.pdb"
            receptor.write_text(atoms, encoding="utf-8")
            result = self.run_tool("createmultimer", "-r", str(receptor), str(source))

        self.assertEqual(result.returncode, 0, result.stderr)
        chains = [line[21] for line in result.stdout.splitlines() if line.startswith("ATOM")]
        self.assertEqual(sorted(set(chains)), ["A", "B"])
        self.assertEqual(chains.count("A"), chains.count("B"))

    def test_multimer_rejects_symmetry_above_chain_capacity(self) -> None:
        """Generating all components requires one chain ID per component."""
        source = DATA / "ZDOCK" / "symmetry_53.out"
        result = self.run_tool("createmultimer", str(source))

        self.assertEqual(result.returncode, 1)
        self.assertIn("Invalid component", result.stderr)

    def structure(self, directory: str, *lines: str) -> str:
        """Write a small structure file and return its name.

        Args:
            directory: Existing directory for the file.
            lines: Records of the file, without line endings.

        Returns:
            The path of the written file.
        """
        path = Path(directory) / "structure.pdb"
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return str(path)

    def coordinates(self, text: str) -> list[tuple[float, ...]]:
        """Return the x, y, z of every atom record in PDB text.

        Args:
            text: PDB records.

        Returns:
            One coordinate triple per ATOM record, in file order.
        """
        return [
            tuple(float(line[i : i + 8]) for i in (30, 38, 46))
            for line in text.splitlines()
            if line.startswith("ATOM")
        ]

    def test_createlig_reproduces_the_reference_poses(self) -> None:
        """The created ligand poses equal the stored reference structures."""
        folder = DATA / "2OOB"
        for n in (1, 2, 10):
            with self.subTest(n=n):
                result = self.run_tool(
                    "createlig",
                    "-n",
                    str(n),
                    "-l",
                    str(folder / "ligand.pdb"),
                    str(folder / "zdock.out.pruned"),
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                reference = (folder / f"ligand.{n}.pdb").read_text(encoding="utf-8")
                created = self.coordinates(result.stdout)
                expected = self.coordinates(reference)
                self.assertEqual(len(created), len(expected))
                for ours, theirs in zip(created, expected):
                    for a, b in zip(ours, theirs):
                        self.assertAlmostEqual(a, b, delta=0.0015)

    def test_createlig_writes_the_atoms_of_a_model(self) -> None:
        """A ligand inside MODEL records gives the same pose as a bare one."""
        source = str(DATA / "2OOB" / "zdock.out.pruned")
        with tempfile.TemporaryDirectory() as directory:
            name = self.structure(directory, ATOM)
            bare = self.run_tool("createlig", "-l", name, source)
            name = self.structure(directory, "MODEL        1", ATOM, "ENDMDL")
            model = self.run_tool("createlig", "-l", name, source)

        self.assertEqual(model.returncode, 0, model.stderr)
        self.assertEqual(len(self.coordinates(model.stdout)), 1)
        self.assertEqual(model.stdout, bare.stdout)

    def test_createlig_rejects_a_hostile_model_number(self) -> None:
        """A MODEL number cannot make the tool allocate without limit."""
        source = str(DATA / "2OOB" / "zdock.out.pruned")
        for number in ("      -1", "99999999"):
            with self.subTest(number=number), tempfile.TemporaryDirectory() as directory:
                name = self.structure(directory, f"MODEL {number}", ATOM, "ENDMDL")
                result = self.run_tool("createlig", "-l", name, source)
                self.assertEqual(result.returncode, 1)
                self.assertIn("Invalid MODEL number", result.stderr)

    def test_c2_output_can_be_pruned_and_filtered(self) -> None:
        """Pruning and constraints accept twofold M-ZDOCK output."""
        source = DATA / "ZDOCK" / "mzdock_c2.out"
        with tempfile.TemporaryDirectory() as directory:
            # the structure is found through the name in the output file
            output = Path(directory) / "c2.out"
            output.write_text(source.read_text(encoding="utf-8"), encoding="utf-8")
            self.structure(directory, ATOM)
            constraints = Path(directory) / "constraints"
            pruned = self.run_tool("pruning", str(output))
            self.assertEqual(pruned.returncode, 0, pruned.stderr)
            self.assertEqual(len(pruned.stdout.splitlines()), 4)
            for distance, kept in (("5000 MAX", 1), ("5000 MIN", 0)):
                constraints.write_text(f"1 CA GLY A 1 1 CA GLY A 1 {distance}\n", encoding="utf-8")
                result = self.run_tool("constraints", str(output), str(constraints))
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(len(result.stdout.splitlines()), 3 + kept)

    def test_pruning_thins_out_neighbouring_poses(self) -> None:
        """A zero cutoff keeps every pose and a huge one keeps the first."""
        folder = DATA / "2OOB"
        for cutoff, kept in (("0", 292), ("100000", 1)):
            with self.subTest(cutoff=cutoff):
                result = self.run_tool(
                    "pruning",
                    "-c",
                    cutoff,
                    "-l",
                    str(folder / "ligand.pdb"),
                    str(folder / "zdock.out.pruned"),
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(len(result.stdout.strip().splitlines()), 5 + kept)

    def test_centroid_is_the_mean_of_the_pose(self) -> None:
        """Each centroid equals the mean position of that created pose."""
        folder = DATA / "2OOB"
        arguments = ("-l", str(folder / "ligand.pdb"), str(folder / "zdock.out.pruned"))
        centroids = self.run_tool("centroids", "-n", "2", *arguments)
        pose = self.coordinates(self.run_tool("createlig", "-n", "2", *arguments).stdout)

        self.assertEqual(centroids.returncode, 0, centroids.stderr)
        lines = centroids.stdout.splitlines()
        self.assertEqual(len(lines), 2)
        for axis, column in enumerate((30, 38, 46)):
            mean = sum(point[axis] for point in pose) / len(pose)
            self.assertAlmostEqual(float(lines[1][column : column + 8]), mean, delta=0.002)

    def test_unsplit_restores_the_split_predictions(self) -> None:
        """Splitting and joining returns every prediction in order."""
        source = DATA / "2OOB" / "zdock.out.pruned"
        with tempfile.TemporaryDirectory() as directory:
            prefix = Path(directory) / "chunk."
            self.run_tool("zdsplit", "-n", "100", "-p", str(prefix), str(source))
            chunks = sorted(str(path) for path in Path(directory).iterdir())
            joined = self.run_tool("zdunsplit", *chunks)

        self.assertEqual(joined.returncode, 0, joined.stderr)
        whole = self.run_tool("zdunsplit", str(source))
        self.assertEqual(joined.stdout, whole.stdout)

    def test_multimer_copies_keep_the_monomer_serials(self) -> None:
        """Every copy keeps the input's serials, so none overflows the column."""
        source = DATA / "ZDOCK" / "mzdock.out"  # 24 copies
        with tempfile.TemporaryDirectory() as directory:
            name = self.structure(directory, *[ATOM] * 4200)
            monomer = [
                int(line[6:11]) for line in Path(name).read_text(encoding="utf-8").splitlines()
            ]
            result = self.run_tool("createmultimer", "-r", name, str(source))

        self.assertEqual(result.returncode, 0, result.stderr)
        serials = [int(line[6:11]) for line in result.stdout.splitlines()]
        self.assertEqual(serials, monomer * 24)


if __name__ == "__main__":
    unittest.main()
