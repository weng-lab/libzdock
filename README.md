<!--
Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
SPDX-License-Identifier: BSD-2-Clause
-->

# PDB structures and ZDOCK predictions in C++ and Python

[libzdock](https://github.com/weng-lab/libzdock) implements a set of utilities and library functions to work with PDB files, and ZDOCK/M-ZDOCK output files. It can be used to perform transformations on PDB structures based on ZDOCK predictions, generate multimers from M-ZDOCK output, constraint based filtering, and pruning.

- [PDB structures and ZDOCK predictions in C++](#pdb-structures-and-zdock-predictions-in-c)
  * [Utilities](#utilities)
    + [centroids](#centroids)
    + [constraints](#constraints)
    + [createlig](#createlig)
    + [createmultimer](#createmultimer)
    + [pruning](#pruning)
    + [zdsplit](#zdsplit)
    + [zdunsplit](#zdunsplit)
- [libzdock API](#libzdock-api)
  * [SYNOPSIS](#synopsis)
  * [DESCRIPTION](#description)
  * [BUILDING](#building)
  * [CONSTRAINT FILES](#constraint-files)
  * [REFERENCES](#references)
- [Modern PDB record API](#modern-pdb-record-api)
  * [RECORD TYPES](#record-types)
  * [PARSING AND FORMATTING](#parsing-and-formatting)
  * [FORMAT REFERENCES](#format-references)
- [libpdb++ enhanced to support updated PDB specifications](#libpdb-enhanced-to-support-updated-pdb-specifications)
- [PDB++](#pdb)
  * [NAME](#name)
  * [SYNOPSIS](#synopsis-1)
  * [DESCRIPTION](#description-1)
  * [MEMBER CONSTANTS](#member-constants)
  * [MEMBER TYPES](#member-types)
  * [MEMBER FUNCTIONS](#member-functions)
  * [I/O FUNCTIONS](#i-o-functions)
  * [SEE ALSO](#see-also)
  * [NOTES](#notes)
  * [BUGS](#bugs)
  * [COPYRIGHT](#copyright)


## Utilities

A number of small utilities are built by default, to facilitate basic operations on ZDOCK, M-ZDOCK and PDB files. Each tool is described briefly below.


### centroids
Generates a PDB file with HETATM records indicating the center of mass for the top-_N_ predictions in a ZDOCK output file.

**Usage**
```
usage: centroids [options] <zdock output>

  -n <integer>    number of centroids to generate (top-n) (defaults to 1; the top prediction)
  -l <filename>   ligand PDB filename; defaults to receptor in ZDOCK output
  -c <char>       chain id to use for output (defaults to 'Z')
```

The output looks like this:

```
HETATM    1 N    HOH Z   1      36.995  43.928  73.278  1.00  0.00           N
HETATM    2 N    HOH Z   2      30.233  44.599  71.103  1.00  0.00           N
HETATM    3 N    HOH Z   3      63.936  22.304  57.441  1.00  0.00           N
HETATM    4 N    HOH Z   4      63.456  20.526  57.747  1.00  0.00           N
HETATM    5 N    HOH Z   5      45.213  21.873  26.833  1.00  0.00           N
```


### constraints
Performs constraint based filtering on ZDOCK and M-ZDOCK output, i.e. based on
a minimum or maximum distance between atoms in the predicted complexes. Distance
constraints are specified in a constraints file, of which the format is described below.

  - The format is line-based and each line represents one constraint.
  - Each line is whitespace separated and contains the following columns:
    + Atom serial number in the _first_ structure
    + Atom name (and altLoc)
    + Residue name
    + chain id (exactly _one_ character)
    + residue sequence number
    + Atom serial number in the _second_ structure
    + Atom name (and altLoc)
    + Residue name
    + chain id (exactly _one_ character)
    + residue sequence number
    + the last column is optional and contains "MIN" or "MAX" indicating the type
      of the constraint; minimum or maximum distance. If not specified the default
      constraint type is "MAX".

For ZDOCK constraint based filtering, the two sets of columns refer to atoms in the first and
the second structure respectively, whereas for M-ZDOCK where only one structure is operated on,
both sets of columns refer to the same single structure.

Example constraints file:
```
13 OE2 GLU A 5    101 OD1 ASP B 12 7.3  MIN
13 OE2 GLU A 5    201 O   GLU B 12 7.5
13 OE2 GLU A 5    234 CA  PRO B 12 20.0 MAX
```

**Usage**
```
usage: constraints [options] <zdock output> <constraints file>

  -r <filename>   receptor PDB filename; defaults to receptor in (M-)ZDOCK output
  -l <filename>   ligand PDB filename; defaults to ligand in ZDOCK output
```

### createlig
Creates a complex or transformed ligand for a ZDOCK prediction. Transformations are documented
[here](https://github.com/weng-lab/libpdb/blob/master/src/zdock/TransformLigand.hpp#L74).

**Usage**
```
usage: createlig [options] <zdock output>

  -n <integer>    index of prediction in ZDOCK file (defaults to 1; the top prediction)
  -c              create complex; by default only ligand is created
  -r <filename>   receptor PDB filename; defaults to receptor in ZDOCK output
  -l <filename>   ligand PDB filename; defaults to ligand in ZDOCK output
  -a              return all records (by default only ATOM and HETATM are returned)
```

### createmultimer
Creates a multimer complex (or a single component) from a M-ZDOCK output file. Relevant
transformations are documented
[here](https://github.com/weng-lab/libpdb/blob/master/src/zdock/TransformMultimer.hpp#L87).

M-ZDOCK models C*n* cyclic multimers for any *n* ≥ 2, including C2 homodimers (the engine's `-N 2`); see Pierce, Tong & Weng (2005), cited under [REFERENCES](#references). Adjacent subunits are related by a rotation of β = 360°/*n* about the symmetry axis, and the axis lies at distance |*d*| = |*L*| / (2 cos α) from a subunit, with α = (180° − β)/2 and *L* the displacement between adjacent subunits. For *n* = 2 this gives β = 180°, α = 0 and |*d*| = |*L*|/2: the axis passes through the midpoint between the two monomers, and the two subunits are related by a twofold rotation. Symmetry values below 2 are rejected.

**Usage**
```
usage: createmultimer [options] <zdock output>

  -n <integer>    index of prediction in M-ZDOCK file (defaults to 1; the top prediction)
  -r <filename>   receptor PDB filename; defaults to receptor in M-ZDOCK output
  -m <mer>        component of multimer to output (all if not specified)
  -a              return all records (by default only ATOM and HETATM are returned)
```

### pruning
Performs pruning on ZDOCK and M-ZDOCK output (using the greedy algorithm published here:

Hwang H, Vreven T, Pierce BG, Hung JH, Weng Z. (2010) **Performance of ZDOCK and ZRANK in CAPRI rounds 13-19** _Proteins 78(15):3104-3110_
([pubmed](https://www.ncbi.nlm.nih.gov/pubmed/20936681))

**Usage**
```
usage: pruning [options] <zdock output>

  -c <double>     cutoff RMSD (defaults to 16.00)
  -C              return all prediction, but with score replaced by
                  cluster number.
  -l <filename>   structure PDB filename; defaults to ligand in ZDOCK
```

### zdsplit
Splits a ZDOCK file into equally sized chunks, each retaining the original header (akin to UNIX' _split_)

**Usage**
```
usage: zdsplit [options] <zdock output>

  -n <integer>    chunk size (defaults to input size)
  -p <string>     output filename prefix (defaults to "zdsplit.")
```

### zdunsplit
Reconstitutes a ZDOCK file from multiple _chunks_ (akin to UNIX' _cat_).

**Usage**
```
usage: zdunsplit <zdock output> [file] [...]
```

# libzdock API

SYNOPSIS
--------

```C++
#include "PDB.hpp"
#include "ZDOCK.hpp"
#include "Utils.hpp"

....

// read pdb file (CA only)
PDB pdb("filename.pdb", [](const auto &r) {
  return Utils::trim_copy(r.asAtom().name) == "CA";
});

// or...

// read pdb file (all records)
PDB pdb("filename.pdb");

// read zdock file
ZDOCK z("zdock.out");

// transformation class for ZDOCK
TransformLigand txl(z);

// similarly, for M-ZDOCK
TransformMultimer txm(z);

// grab a prediction and transform the PDB atom coordinates
const Prediction pred = z.predictions()[0];
pdb.setMatrix(txl.txLigand(pdb.matrix(), pred));

// print updated PDB contents.
for (const auto& x : pdb.records()) {
 std::cout << *x << '\n';
}

// print centroid (center of mass)
std::cout << pdb.matrix().rowwise().mean() << std::endl;

....
```

DESCRIPTION
-----------

This library was originally based on libpdb++, obtained from [RBVI (UCSF)](http://www.cgl.ucsf.edu/Overview/software.html#pdbio). The libpdb++ record layer has since been rewritten from scratch as the modern, typed [zdock::pdb::Record](#modern-pdb-record-api) class; it implements the February 1992 PDB format, the PDBRUN 5/6 USER scene records, and the zlab ZDATOM extension, and produces byte-for-byte the same record text as the class it replaced. The wrapper class __PDB__ is a container for these PDB records and provides collections of __ATOM__ and __HETATM__ records as a _[Eigen](http://eigen.tuxfamily.org/)_ matrix. The __PDB__ class supports PDB files with and without __MODELs__. The second part of this library provides classes to deal with __ZDOCK__ and __M-ZDOCK__ output files as well as distance constraints. Coordinate transformations have been implemented for both __ZDOCK__ and __M-ZDOCK__ predictions, see [here](https://github.com/weng-lab/libpdb/blob/master/src/zdock/TransformLigand.hpp#L90-L112) and [here](https://github.com/weng-lab/libpdb/blob/master/src/zdock/TransformMultimer.hpp#L99-L110) respectively. A number of executable programs are available for common tasks, such as creation of transformed ligand, complexes and multimers, the application of constraints as a post-processing method, calculation of centroids, pruning, etc.

BUILDING
--------

Clone this repository:

```bash
git clone 'https://github.com/weng-lab/libzdock.git'
cd libzdock
git submodule update --init --recursive
make -j
make test
```

The build requires GNU make. On FreeBSD and macOS, install GNU make and use
`gmake -j` and `gmake test`; Linux normally provides it as `make`. The
default compiler is the platform's `c++`. Override tools and flags on the
command line, for example `make CXX=clang++` or `gmake CXX=g++
CXXFLAGS='-O2 -g'`.

The Python package and integration tests use [uv](https://docs.astral.sh/uv/). `make test` creates the environment from `python/uv.lock`; use `make python-check` to run isort, Black, mypy, and pylint. To run every suite (C++, Python, Rust) in a container with nothing else installed: `docker build -t libzdock-test . && docker run --rm libzdock-test`. The Python package can also be developed independently with `uv --directory python sync --dev`.

`tools/test-all.sh` runs those same suites without a container. `tools/parity/run_all.sh` runs them and then every full-corpus check: the C++ parser against the frozen legacy output, the Rust port against the C++ one byte for byte, file-level fuzzing of both, and an independent reader (gemmi). It writes one results folder per run; see [tools/parity/README.md](tools/parity/README.md#running-everything).


CONSTRAINT FILES
----------------

Constraint files are line based. Each line contains a distance constraint
(either minimum distance, or maximum distance) between two atoms in two
structures. For ZDOCK these represent the "receptor" and "ligand" structures
and for M-ZDOCK they refer to two atoms in the same structure.

The format whitespace separated and looks as follows:

```
13  OE2 GLU A   5    101  OD1 ASP b  12 7.3 MIN
13  OE2 GLU A   5    101  OD1 ASP b  12 7.5
```

* Column 1-5 represent:
  - ATOM/HETATM serial (integer)
  - ATOM name
  - Residue name
  - Chain identifier (exactly one character)
  - Residue sequence number
* Column 6-10 represent the second atom
* Column 11 contains the distance (double)
* Column 12 is optionally "MIN" or "MAX". If none is specified, "MAX" is assumed.


REFERENCES
----------

**ZDOCK**

Pierce BG, Wiehe K, Hwang H, Kim BH, Vreven T, Weng Z. (2014) ZDOCK Server: Interactive Docking Prediction of Protein-Protein Complexes and Symmetric Multimers. _Bioinformatics 30(12): 1771-3_.

**Other References:**

ZDOCK 3.0/3.0.2
Pierce BG, Hourai Y, Weng Z. (2011) Accelerating Protein Docking in ZDOCK Using an Advanced 3D Convolution Library. _PLoS One 6(9): e24657_.

**M-ZDOCK**

Pierce B, Tong W, Weng Z. (2005) M-ZDOCK: A Grid-based Approach for Cn Symmetric Multimer Docking. _Bioinformatics 21(8): 1472-1478_. [doi:10.1093/bioinformatics/bti229](https://doi.org/10.1093/bioinformatics/bti229)

**Scoring Function**

__ZDOCK 3.0/3.0.2__

Mintseris J, Pierce B, Wiehe K, Anderson R, Chen R, Weng Z. (2007) Integrating Statistical Pair Potentials into Protein Complex Prediction. _Proteins 69(3): 511-520_.

__ZDOCK 2.3/2.3.2__

Chen R, Li L, Weng Z. (2003) ZDOCK: An Initial-stage Protein Docking Algorithm _Proteins 52(1): 80-87_

**Pruning**

Hwang H, Vreven T, Pierce BG, Hung JH, Weng Z. (2010) Performance of ZDOCK and ZRANK in CAPRI rounds 13-19 _Proteins 78(15):3104-3110_

**Constraints**

__Cross-linking__

Vreven T, Schweppe DK, Chavez JD, Weisbrod CR, Shibata S, Zheng C, Bruce JE, Weng Z (2018) Integrating Cross-Linking Experiments with Ab Initio Protein-Protein Docking _J Mol Biol. 430(12):1814-1828_



<br/>
<br/>
<br/>

# Modern PDB record API

The PDB record layer lives in `include/Record.hpp` under the `zdock::pdb` namespace. It is a clean rewrite of the libpdb++ class it replaced: the February 1992 Brookhaven format, the PDBRUN 5/6 USER scene annotation records, and the zlab `ZDATOM` mark_sur extension, with record text that is byte-for-byte identical to the retired class (verified by a parity harness over the full migrated input corpus). The differences are all in the C++ model:

- A `zdock::pdb::Record` pairs a `RecordType` with one typed payload (`AtomRecord`, `HelixRecord`, `UserGfxLabelRecord`, ...) held in a `std::variant`. Wrong-record field access is a typed error instead of a silent union misread.
- Parsing and formatting are table-driven: one column layout per record family (per PDBRUN version for USER records), bounded by construction — no format strings, no varargs, no fixed buffers to overrun.
- The PDBRUN version state is caller-owned (`ParseContext` / `WriteContext`) instead of process globals, so it no longer leaks across files, instances, or threads.

RECORD TYPES
------------

Every record kind of the 1992 format plus the PDBRUN extensions has a `RecordType` enumerator and, where the record carries fields, a payload struct with typed fields (`std::string` names and ids, `int` continuation numbers, `double` reals, `std::optional` for spec-optional columns). Records with identical column layouts share a payload struct: `AtomRecord` covers ATOM, HETATM, and SIGATM; `AnisouRecord` covers ANISOU and SIGUIJ; `UserGfxPointRecord` covers the seven identical USER GFX coordinate records.

The zlab `ZDATOM` mark_sur extension is a nested `zdock::pdb::Zdatom` payload behind `std::optional<Zdatom>` on `AtomRecord` — the standard ATOM columns are never overloaded with it. ZDATOM keeps its distinct 82-column layout (all other records are 80 columns), including the `*****` overflow convention for charges too wide for the field.

PARSING AND FORMATTING
----------------------

```C++
#include "Record.hpp"

....

zdock::pdb::ParseContext context; // per-file PDBRUN input state (defaults to v6)
std::string line;

while (zdock::pdb::readRecordLine(in, line)) {
  // parse one record line; USER PDBRUN updates the caller-owned context
  const auto record = zdock::pdb::Record::parse(line, context);

  if (!record) {
    // hard field mismatch: the UNKNOWN junk fallback, as before
    std::cout << zdock::pdb::Record::unknownFrom(line) << '\n';
    continue;
  }

  if (record->isAtom()) {
    const auto &atom = record->asAtom();
    // atom.serialNum, atom.name, atom.residue, atom.xyz, atom.zdatom, ...
  }

  std::cout << *record << '\n'; // bounded record text, trailing blanks trimmed
}
```

- `zdock::pdb::readRecordLine` reads one record line through the pinned stream semantics: a 4×81-character line buffer, exactly one trailing CR stripped, and the stream failed for lines that do not fit.
- `Record::parse` returns `std::optional<Record>`; `std::nullopt` only for a hard field mismatch (the caller falls back to `unknownFrom`, as the legacy parse did). Truncated records parse with defaults, never fall back.
- `ParseContext::coordinateRejections` counts lines that announce themselves as coordinate data (`Record::looksLikeCoordinate`) yet parse as no record at all — the loud signal that a file is losing atoms.
- `chars()` returns the record text (thread-safe by construction); `chars(const WriteContext&)` takes the PDBRUN output version explicitly, and `write_into(char (&out)[83], const WriteContext&)` is the allocation-free hot-path counterpart for streaming loops.

FORMAT REFERENCES
-----------------

- [wwPDB File Format v3.3+](https://www.wwpdb.org/documentation/file-format) — record-by-record column layouts (the reference specification for this API).
- _Protein Data Bank Atomic Coordinate and Bibliographic Entry Format Description_, February 1992, Brookhaven National Laboratory — the format libpdb++ implemented, reproduced here.
- `docs/libpdbpp-rewrite-plan.md` — the plan and work log of the modernization, including the pinned quirks and their dispositions.

# libpdb++ enhanced to support updated PDB specifications
libpdb++ from http://www.cgl.ucsf.edu/Overview/software.html#pdbio

Below is a copy of the original libpdb++ manual page, kept as a historical and format reference. The libpdb++ class itself has been retired from this library — the modern [zdock::pdb::Record](#modern-pdb-record-api) class replaced it, and the last serving version is preserved in the `legacy-final` tag.

PDB++
=====

[NAME](#NAME)\
 [SYNOPSIS](#SYNOPSIS)\
 [DESCRIPTION](#DESCRIPTION)\
 [MEMBER CONSTANTS](#MEMBER%20CONSTANTS)\
 [MEMBER TYPES](#MEMBER%20TYPES)\
 [MEMBER FUNCTIONS](#MEMBER%20FUNCTIONS)\
 [I/O FUNCTIONS](#I/O%20FUNCTIONS)\
 [SEE ALSO](#SEE%20ALSO)\
 [NOTES](#NOTES)\
 [BUGS](#BUGS)\
 [COPYRIGHT](#COPYRIGHT)


* * * * *

NAME
----

pdb++ − A C++ class for manipulating Brookhaven Protein DataBank records

SYNOPSIS
--------

```C++
#include <pdb++.h>

....

PDB record;

while (cin >> record) {
  switch (record.type()) {
    case PDB::ATOM:
      cout << record.atom.xyz[0] << ' ' << record.atom.xyz[0]
            << ' ' << record.atom.xyz[0] << endl;
      ....
      break;
  }
}
....
```

DESCRIPTION
-----------

The routines listed above are available in the pdb++ library,
*-L/usr/local/lib/midas -lpdb++*.

The **PDB** class provides methods for parsing Brookhaven Protein
DataBank (PDB) records (lines from a PDB file) into structures and
expanding those structures back into PDB records. Rather than provide
access functions for each possible field, the structure containing the
parsed record is publicly available. The field names are listed in the
header file.

The **PDB** class has two enhancements to the Brookhaven Protein
DataBank specification: four character residue names, and the PDBRUN set
of scene annotation records. Four character residue names work because
everywhere in the specification a three character residue name appears,
there is a blank afterwards.

MEMBER CONSTANTS
----------------

**BufLen**

The maximum length of a generated PDB record string (including the null
byte).

**PDBRUNVersion**

The default version of the PDBRUN scene annotation records.

There are also constants for each known PDB record type (*e.g.*,
**ATOM**, **HETATM**, *etc.*), and the constant **UNKNOWN** for an
unknown PDB record.

The following constants are for each PDBRUN scene annotation record
type: **USER\_PDBRUN**, **USER\_EYEPOS**, **USER\_ATPOS**,
**USER\_WINDOW**, **USER\_FOCUS**, **USER\_VIEWPORT**,
**USER\_BGCOLOR**, **USER\_ANGLE**, **USER\_DISTANCE**, **USER\_FILE**,
**USER\_MARKNAME**, **USER\_MARK**, **USER\_CNAME**, **USER\_COLOR**,
**USER\_RADIUS**, **USER\_OBJECT**, **USER\_ENDOBJ**, **USER\_CHAIN**,
**USER\_GFX\_BEGIN**, **USER\_GFX\_END**, **USER\_GFX\_COLOR**,
**USER\_GFX\_NORMAL**, **USER\_GFX\_VERTEX**, **USER\_GFX\_FONT**,
**USER\_GFX\_TEXTPOS**, and **USER\_GFX\_LABEL**.

The following constants are for the various graphics primitives
supported in scenes: **GFX\_UNKNOWN**, **GFX\_POINTS**,
**GFX\_MARKERS**, **GFX\_LINES**, **GFX\_LINE\_STRIP**,
**GFX\_LINE\_LOOP**, **GFX\_TRIANGLES**, **GFX\_TRIANGLE\_STRIP**,
**GFX\_TRIANGLE\_FAN**, **GFX\_QUADS**, **GFX\_QUAD\_STRIP**, and
**GFX\_POLYGON**.

MEMBER TYPES
------------

typedef char **Date**[10]

A text field containing a date, typically *day*−*month*−*year*, where
*day* is numeric, *month* is a three-letter abbreviation, and *year* is
the last two digits of the year.

typedef char **AName**[5]

A PDB atom name, *e.g.*, NO2\*.

typedef char **RName**[5]

Residue name, *e.g.*, ALA.

typedef char **PName**[5]

PDB name, *e.g.*, 9lyz.

typedef char **Id**[4]

Generic short id field.

typedef double **Real**

Size of floating point numbers read and written.

struct **Residue**

A **Residue** consists of a residue name (**name**), a chain identifier
(**chainId**), a sequence number (**seqNum**), and an insertion code
(**insertCode**).

MEMBER FUNCTIONS
----------------

**pdb**() **\
 pdb**(RecordType t) **\
 pdb**(const char \*buf)

Constructors. The first two above construct a zeroed instance of the
given record type (default **UNKNOWN**). The last constructor above
fills in all of the fields of the instance from the given PDB record
text.

RecordType **type**() const

Return the type of PDB instance.

void **type**(RecordType t)

Change the PDB record type of the instance and reinitialize all the
fields to default values (zero in all cases except for an **ATOM**’s
occupancy which defaults to 1.0).

const char \***chars**() const;

Return a string containing the PDB record in textual form.

static int **PdbrunInputVersion**()

Return the current PDBRUN scene annotation version used to parse text
records.

static int **PdbrunOutputVersion**()

Return the current PDBRUN scene annotation version used to create text
records.

static void **PdbrunInputVersion**(int v)

Set the current PDBRUN scene annotation version used to parse text
records.

static void **PdbrunOutputVersion**(int v)

Set the current PDBRUN scene annotation version used to create text
records.

static recordType **getType**(const char \*buf)

Return the PDB record type for the given line of text.

static GfxType **getGfxType**(const char \*buf)\
 static const char \***gfxChars**(GfxType gt)\
 static int **sscanf**(const char \*, const char \*, ...)

A version of **sscanf**(3) whose format’s behave like FORTRAN formats
where field widths are sacrosanct. If the input line is short, then the
rest of the fields are initialized to default values. Any literal
characters in the format must match the input. The format characters
are: space, ignore input character; **c**, character (array), default to
a space; **d**, integer, default zero; **f**, double, default zero;
**s**, get a C string, trailing spaces are stripped and it is null
terminated, default an empty string. **sscanf** returns the number of
input fields converted (may be less than expected if the input line is
short) or −1 if an error is found.

static int **sprintf**(char \*, const char \*, ...)

A version of **sprintf**(3) whose format’s behave like FORTRAN formats
where field widths are sacrosanct. Literal characters are copied as is.
If the text or number to be printed is larger than the given field
width, then the field is filled in with asterisks. The format characters
are: **d**, integer; **D**, integer where zero is written as spaces;
**s**, right-justified string (a negative field width left-justifies);
**c**, character (array), zero characters are converted to spaces;
**f**, floating point, normal **printf** precisions are used.

I/O FUNCTIONS
-------------

ostream &**operator\<\<**(ostream &s, const PDB &p)

Output the current PDB record on the given output stream.

istream &**operator\>\>**(istream &s, PDB &p)

Read a line from the given input stream and convert to a PDB record.

SEE ALSO
--------

‘‘Protein Data Bank Atomic Coordinate and Bibliographic Entry Format
Description,’’ February 1992, Brookhaven National Laboratory, the January
1993 Protein Data Bank Quarterly Newsletter, ‘‘Annotating PDB Files with
Scene Information,’’ Gregory S. Couch, *et. al.*, (submitted for
publication).

NOTES
-----

The subtype field of USERxx structure tells what the *xx* part was. The
rest of the line, up to the card sequence portion, is the text field.

Due to the way Brookhaven encodes their files, atom names often have
leading blanks and sometimes have embedded blanks. Residue names
occasionally have leading blanks too. To be entirely consistent with the
PDB format, the programmer should put those blanks in before using the
**chars** member function.

BUGS
----

Routines are needed to convert to and from PDB typesetting conventions
in **COMPND**, **SOURCE**, **AUTHOR**, and **JRNL** records. Also, some
new record types have appeared since 1994, that currently show up as
**UNKNOWN**, such as **TITLE**.

COPYRIGHT
---------

Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

* Redistributions of source code must retain the above copyright notice, this
  list of conditions and the following disclaimer.

* Redistributions in binary form must reproduce the above copyright notice,
  this list of conditions and the following disclaimer in the documentation
  and/or other materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.


Copyright © 1994 The Regents of the University of California. All rights
reserved.

Redistribution and use in source and binary forms are permitted provided
that the above copyright notice and this paragraph are duplicated in all
such forms and that any documentation, advertising materials, and other
materials related to such distribution and use acknowledge that the
software was developed by the University of California, San Francisco.
The name of the University may not be used to endorse or promote
products derived from this software without specific prior written
permission. THIS SOFTWARE IS PROVIDED ‘‘AS IS’’ AND WITHOUT ANY EXPRESS
OR IMPLIED WARRANTIES, INCLUDING, WITHOUT LIMITATION, THE IMPLIED
WARRANTIES OF MERCHANTIBILITY AND FITNESS FOR A PARTICULAR PURPOSE.

* * * * *

keywords: ZDOCK, M-ZDOCK, ZDOCK output, PDB, C++, Python, parser, rotations, affine, transformations, structures, libzdock, libpdb, libpdb++, zlab, Weng Lab, Arjan van der Velde
