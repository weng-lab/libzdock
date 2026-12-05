// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! Typed PDB record parsing and formatting.
//!
//! Rust port of the C++17 `zdock::pdb::Record` layer (`include/Record.hpp`,
//! `src/record/`): the February 1992 Brookhaven PDB format, the PDBRUN 5/6
//! USER scene annotation records, and the zlab ZDATOM mark_sur extension,
//! reproducing the C++ class's record text byte-for-byte.
//!
//! See `docs/libpdbpp-rewrite-plan.md` (the C++ specification and work log)
//! and `docs/libpdb-rust-port-plan.md` (this port's plan and work log).
//!
//! The record API lands phase by phase, with the C++ test suite in
//! `test/record.cpp` as the executable specification; R1 added the record
//! and payload types, R2 the column-table walk and the shared fixed-format
//! field parser and emitters, and R3 the simple families' parse and
//! format paths with their golden tests.
//!
//! Beyond the record layer, [`Zdock`] ports the (M-)ZDOCK output parser
//! (`zdock::ZDOCK`) and [`Pdb`] the PDB file wrapper (`zdock::PDB`).

mod columns;
mod cscan;
mod error;
mod fields;
mod linalg;
mod payload;
mod pdb;
mod reader;
mod record;
mod record_text;
mod record_type;
mod zdock;

pub use columns::{ColumnKind, ColumnReader, ColumnSpec, ColumnWriter};
pub use error::Error;
pub use fields::{MAX_INT_DIGITS, MAX_REAL_DIGITS, parse_fixed_int, parse_fixed_real};
pub use payload::{
    AggrgtRecord, AgrdesRecord, AnisouRecord, AtomRecord, AuthorRecord, CaveatRecord, CmpontRecord,
    CompndRecord, ConectBond, ConectRecord, Cryst1Record, ExpdtaRecord, FormulRecord, HeaderRecord,
    HelixRecord, HetRecord, JrnlRecord, KeywdsRecord, MasterRecord, MdltypRecord, ModelRecord,
    Monostate, MtrixRecord, NummdlRecord, ObslteRecord, OrigxRecord, RecordPayload, Residue,
    RevdatRecord, ScaleRecord, SeqresRecord, SheetAtom, SheetRecord, SiteRecord, SourceRecord,
    SplitRecord, SprsdeRecord, SsbondRecord, SymopRecord, TerRecord, TitleRecord, TrnsfmRecord,
    TurnRecord, TvectRecord, UnknownRecord, UserAngleRecord, UserBgColorRecord, UserCNameRecord,
    UserChainRecord, UserColorRecord, UserDistanceRecord, UserEyePosRecord, UserFileRecord,
    UserFocusRecord, UserGfxBeginRecord, UserGfxFontRecord, UserGfxLabelRecord, UserGfxPointRecord,
    UserMarknameRecord, UserObjectRecord, UserPdbrunRecord, UserRadiusRecord, UserRecord,
    UserViewportRecord, UserWindowRecord, Zdatom, payload_for,
};
pub use pdb::{Coord, Matrix, Model, Pdb, RecordCoord};
pub use reader::read_record_line;
pub use record::{ParseContext, Record, WriteContext};
pub use record_type::{GfxType, RecordType};
pub use zdock::{Prediction, Structure, Zdock};
