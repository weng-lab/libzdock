// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! Typed payloads for PDB records.
//!
//! Ported one-for-one from the C++ payload structs in `include/Record.hpp`:
//! one payload struct per distinct record layout, with record kinds of
//! identical columns sharing a struct. Field names follow Rust conventions
//! (`serialNum` → `serial_num`); the C++ `type` fields are renamed `kind`
//! because `type` is a Rust keyword.

use crate::record_type::{GfxType, RecordType};

/// Residue identification shared by every residue-bearing record: name as
/// parsed (trailing blanks stripped), chain and insertion codes as single
/// characters defaulting to blanks.
#[derive(Clone, Debug, PartialEq)]
pub struct Residue {
    pub name: String,
    pub chain_id: char,
    pub seq_num: i32,
    pub insert_code: char,
}

impl Default for Residue {
    fn default() -> Self {
        Self {
            name: String::new(),
            chain_id: ' ',
            seq_num: 0,
            insert_code: ' ',
        }
    }
}

/// Payload for records with no fields (END, ENDMDL, USER GFX END).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Monostate;

/// The UNKNOWN fallback payload: the line right-aligned in 72 columns with
/// `*` overflow.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct UnknownRecord {
    pub junk: String,
}

/// The zlab mark_sur extension carried on an atom record; the standard
/// ATOM columns are never overloaded with it.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Zdatom {
    /// the C++ `type` field (renamed: `type` is a Rust keyword)
    pub kind: i32,
    pub surface: i32,
    pub rad: f64,
    pub segid: String,
    pub chg: f64,
}

/// Shared by ATOM, HETATM, SIGATM, and the ZDATOM kind (identical layouts).
/// Occupancy and temp factor stay unset unless their columns parsed, so a
/// clean ZDATOM parse never carries a leaked value from a failed standard
/// attempt.
#[derive(Clone, Debug, PartialEq)]
pub struct AtomRecord {
    pub serial_num: i32,
    pub name: String,
    pub alt_loc: char,
    pub residue: Residue,
    pub xyz: [f64; 3],
    pub occupancy: Option<f64>,
    pub temp_factor: Option<f64>,
    pub element: String,
    pub charge: String,
    /// wwPDB segID (columns 73-76), kept when present on a line whose tail
    /// breaks the pinned blank-column literal; empty for records parsed
    /// through the strict standard layout, which requires those columns
    /// blank
    pub segid: String,
    pub zdatom: Option<Zdatom>,
}

impl Default for AtomRecord {
    fn default() -> Self {
        Self {
            serial_num: 0,
            name: String::new(),
            alt_loc: ' ',
            residue: Residue::default(),
            xyz: [0.0; 3],
            occupancy: None,
            temp_factor: None,
            element: String::new(),
            charge: String::new(),
            segid: String::new(),
            zdatom: None,
        }
    }
}

/// Continuation numbers are typed ints; the legacy C++ char union member
/// that produced the misaligned `%2d` store is unrepresentable here.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct AuthorRecord {
    pub continuation: i32,
    pub authors: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct CompndRecord {
    pub continuation: i32,
    pub compound: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct KeywdsRecord {
    pub continuation: i32,
    pub keywds: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct SourceRecord {
    pub continuation: i32,
    pub name: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct MdltypRecord {
    pub continuation: i32,
    pub comment: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct ExpdtaRecord {
    pub continuation: i32,
    pub technique: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct TitleRecord {
    pub continuation: i32,
    pub text: String,
}

/// Shared by AGRDES, CMPDES, MTXDES, SYMDES, FTNOTE, and REMARK.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct AgrdesRecord {
    pub num: i32,
    pub text: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct CaveatRecord {
    pub continuation: i32,
    pub id: String,
    pub text: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct HeaderRecord {
    pub classification: String,
    pub timestamp: String,
    pub id: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct AggrgtRecord {
    pub serial_num: i32,
    pub num_components: i32,
    pub cmpont_serial_nums: [i32; 14],
}

/// Shared by ANISOU and SIGUIJ.
#[derive(Clone, Debug, PartialEq)]
pub struct AnisouRecord {
    pub serial_num: i32,
    pub name: String,
    pub alt_loc: char,
    pub residue: Residue,
    pub u: [i32; 6],
}

impl Default for AnisouRecord {
    fn default() -> Self {
        Self {
            serial_num: 0,
            name: String::new(),
            alt_loc: ' ',
            residue: Residue::default(),
            u: [0; 6],
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct CmpontRecord {
    pub seq_num: i32,
    pub residues: [Residue; 2],
}

/// The C++ `ConectRecord::Bond`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ConectBond {
    pub hydrogen: [i32; 2],
    pub salt: i32,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct ConectRecord {
    pub serial_num: i32,
    pub covalent: [i32; 4],
    pub bonds: [ConectBond; 2],
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Cryst1Record {
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub alpha: f64,
    pub beta: f64,
    pub gamma: f64,
    pub space_grp: String,
    pub z: i32,
}

#[derive(Clone, Debug, PartialEq)]
pub struct FormulRecord {
    pub component: i32,
    pub het_id: String,
    pub continuation: i32,
    /// `'*'` excludes the residue from the formula
    pub exclude: char,
    pub formula: String,
}

impl Default for FormulRecord {
    fn default() -> Self {
        Self {
            component: 0,
            het_id: String::new(),
            continuation: 0,
            exclude: ' ',
            formula: String::new(),
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct HelixRecord {
    pub serial_num: i32,
    pub id: String,
    pub residues: [Residue; 2],
    /// the C++ `type` field (renamed: `type` is a Rust keyword)
    pub kind: i32,
    pub comment: String,
    pub length: i32,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct HetRecord {
    pub het_grp: Residue,
    pub num_atoms: i32,
    pub text: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct JrnlRecord {
    pub text: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct MasterRecord {
    pub num_remark: i32,
    pub num_ftnote: i32,
    pub num_het: i32,
    pub num_helix: i32,
    pub num_sheet: i32,
    pub num_turn: i32,
    pub num_site: i32,
    pub num_transform: i32,
    pub num_coordinate: i32,
    pub num_ter: i32,
    pub num_conect: i32,
    pub num_seqres: i32,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct ModelRecord {
    pub num: i32,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct NummdlRecord {
    pub number: i32,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct MtrixRecord {
    pub row_num: i32,
    pub serial_num: i32,
    pub m1: f64,
    pub m2: f64,
    pub m3: f64,
    pub v: f64,
    pub given: i32,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct OrigxRecord {
    pub row_num: i32,
    pub o1: f64,
    pub o2: f64,
    pub o3: f64,
    pub t: f64,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct ScaleRecord {
    pub row_num: i32,
    pub s1: f64,
    pub s2: f64,
    pub s3: f64,
    pub u: f64,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct SymopRecord {
    pub row_num: i32,
    pub serial_num: i32,
    pub s1: f64,
    pub s2: f64,
    pub s3: f64,
    pub t: f64,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct ObslteRecord {
    pub continuation: i32,
    pub timestamp: String,
    pub old_id: String,
    pub id_map: [String; 9],
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct RevdatRecord {
    pub modification: i32,
    pub continuation: i32,
    pub timestamp: String,
    pub id: String,
    pub mod_type: i32,
    pub record: [String; 4],
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct SeqresRecord {
    pub serial_num: i32,
    pub chain_id: char,
    pub count: i32,
    pub names: [String; 13],
}

/// The C++ `SheetRecord::Atom`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SheetAtom {
    pub name: String,
    pub residue: Residue,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct SheetRecord {
    pub strand_num: i32,
    pub id: String,
    pub count: i32,
    pub residues: [Residue; 2],
    pub sense: i32,
    pub atoms: [SheetAtom; 2],
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct SiteRecord {
    pub seq_num: i32,
    pub id: String,
    pub count: i32,
    pub residues: [Residue; 4],
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct SplitRecord {
    pub continuation: i32,
    pub id_map: [String; 14],
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct SprsdeRecord {
    pub continuation: i32,
    pub timestamp: String,
    pub id: String,
    pub supersede: [String; 9],
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct SsbondRecord {
    pub seq_num: i32,
    pub residues: [Residue; 2],
    pub sym1: i32,
    pub sym2: i32,
    pub length: f64,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct TerRecord {
    pub serial_num: i32,
    pub residue: Residue,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct TrnsfmRecord {
    pub result_serial_num: i32,
    pub apply_serial_num: i32,
    pub source_serial_num: i32,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct TurnRecord {
    pub seq_num: i32,
    pub id: String,
    pub residues: [Residue; 2],
    pub comment: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct TvectRecord {
    pub serial_num: i32,
    pub t1: f64,
    pub t2: f64,
    pub t3: f64,
    pub comment: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserRecord {
    pub subtype: String,
    pub text: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserPdbrunRecord {
    pub version: i32,
}

/// Shared by USER EYEPOS and USER ATPOS.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserEyePosRecord {
    pub xyz: [f64; 3],
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserWindowRecord {
    pub left: f64,
    pub right: f64,
    pub bottom: f64,
    pub top: f64,
    pub hither: f64,
    pub yon: f64,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserFocusRecord {
    pub focus: f64,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserViewportRecord {
    pub xmin: f64,
    pub xmax: f64,
    pub ymin: f64,
    pub ymax: f64,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserBgColorRecord {
    pub rgb: [f64; 3],
}

/// PDBRUN v5 carries the obsolete leading `which` field; it stays unset
/// under v6 instead of shifting the atom numbers.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserAngleRecord {
    pub which: Option<i32>,
    pub atom0: i32,
    pub atom1: i32,
    pub atom2: i32,
    pub atom3: i32,
    pub angle: f64,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserDistanceRecord {
    pub which: Option<i32>,
    pub atom0: i32,
    pub atom1: i32,
    pub distance: f64,
}

/// v5 has no model column; it stays unset under v5.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserFileRecord {
    pub model: Option<i32>,
    pub filename: String,
}

/// Shared by USER MARKNAME and USER MARK.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserMarknameRecord {
    pub markname: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserCNameRecord {
    pub rgb: [f64; 3],
    pub name: String,
}

/// Shared by USER COLOR and USER GFX COLOR.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserColorRecord {
    pub rgb: [f64; 3],
    pub spec: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserRadiusRecord {
    pub radius: f64,
}

/// Shared by USER OBJECT and USER ENDOBJ.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserObjectRecord {
    pub model: i32,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserChainRecord {
    pub atom0: i32,
    pub atom1: i32,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserGfxBeginRecord {
    pub primitive: GfxType,
    /// the captured text when the primitive is unknown
    pub unknown: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserGfxFontRecord {
    pub size: i32,
    pub name: String,
}

/// v5 labels carry coordinates before the text; they stay unset under v6.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserGfxLabelRecord {
    pub xyz: Option<[f64; 3]>,
    pub text: String,
}

/// Shared by USER GFX NORMAL, VERTEX, TEXTPOS, MOVE, DRAW, MARKER, and
/// POINT (identical layouts).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct UserGfxPointRecord {
    pub xyz: [f64; 3],
}

/// One payload alternative per distinct record layout; record kinds with
/// identical columns share a struct (as the legacy C++ typedefs did). The
/// C++ `std::variant<...>` maps to this enum.
#[derive(Clone, Debug, PartialEq)]
pub enum RecordPayload {
    Monostate(Monostate),
    Unknown(UnknownRecord),
    Atom(AtomRecord),
    Author(AuthorRecord),
    Title(TitleRecord),
    Compnd(CompndRecord),
    Keywds(KeywdsRecord),
    Source(SourceRecord),
    Mdltyp(MdltypRecord),
    Expdta(ExpdtaRecord),
    Agrdes(AgrdesRecord),
    Caveat(CaveatRecord),
    Header(HeaderRecord),
    Aggrgt(AggrgtRecord),
    Anisou(AnisouRecord),
    Cmpont(CmpontRecord),
    Conect(ConectRecord),
    Cryst1(Cryst1Record),
    Formul(FormulRecord),
    Helix(HelixRecord),
    Het(HetRecord),
    Jrnl(JrnlRecord),
    Master(MasterRecord),
    Model(ModelRecord),
    Mtrix(MtrixRecord),
    Nummdl(NummdlRecord),
    Obslte(ObslteRecord),
    Origx(OrigxRecord),
    Revdat(RevdatRecord),
    Scale(ScaleRecord),
    Seqres(SeqresRecord),
    Sheet(SheetRecord),
    Site(SiteRecord),
    Split(SplitRecord),
    Sprsde(SprsdeRecord),
    Ssbond(SsbondRecord),
    Symop(SymopRecord),
    Ter(TerRecord),
    Trnsfm(TrnsfmRecord),
    Turn(TurnRecord),
    Tvect(TvectRecord),
    User(UserRecord),
    UserPdbrun(UserPdbrunRecord),
    UserEyePos(UserEyePosRecord),
    UserWindow(UserWindowRecord),
    UserFocus(UserFocusRecord),
    UserViewport(UserViewportRecord),
    UserBgColor(UserBgColorRecord),
    UserAngle(UserAngleRecord),
    UserDistance(UserDistanceRecord),
    UserFile(UserFileRecord),
    UserMarkname(UserMarknameRecord),
    UserCName(UserCNameRecord),
    UserColor(UserColorRecord),
    UserRadius(UserRadiusRecord),
    UserObject(UserObjectRecord),
    UserChain(UserChainRecord),
    UserGfxBegin(UserGfxBeginRecord),
    UserGfxFont(UserGfxFontRecord),
    UserGfxLabel(UserGfxLabelRecord),
    UserGfxPoint(UserGfxPointRecord),
}

/// Default-constructs the payload a record of the given kind carries,
/// mirroring the C++ `payloadFor(RecordType)` case for case.
#[must_use]
pub fn payload_for(kind: RecordType) -> RecordPayload {
    match kind {
        RecordType::End | RecordType::Endmdl | RecordType::UserGfxEnd => {
            RecordPayload::Monostate(Monostate)
        }
        RecordType::Anisou | RecordType::Siguij => RecordPayload::Anisou(AnisouRecord::default()),
        RecordType::Atom | RecordType::Hetatm | RecordType::Sigatm | RecordType::Zdatom => {
            RecordPayload::Atom(AtomRecord::default())
        }
        RecordType::Author => RecordPayload::Author(AuthorRecord::default()),
        RecordType::Caveat => RecordPayload::Caveat(CaveatRecord::default()),
        RecordType::Compnd => RecordPayload::Compnd(CompndRecord::default()),
        RecordType::Conect => RecordPayload::Conect(ConectRecord::default()),
        RecordType::Cryst1 => RecordPayload::Cryst1(Cryst1Record::default()),
        RecordType::Formul => RecordPayload::Formul(FormulRecord::default()),
        RecordType::Ftnote
        | RecordType::Remark
        | RecordType::Symdes
        | RecordType::Mtxdes
        | RecordType::Cmpdes
        | RecordType::Agrdes => RecordPayload::Agrdes(AgrdesRecord::default()),
        RecordType::Header => RecordPayload::Header(HeaderRecord::default()),
        RecordType::Helix => RecordPayload::Helix(HelixRecord::default()),
        RecordType::Het => RecordPayload::Het(HetRecord::default()),
        RecordType::Jrnl => RecordPayload::Jrnl(JrnlRecord::default()),
        RecordType::Keywds => RecordPayload::Keywds(KeywdsRecord::default()),
        RecordType::Master => RecordPayload::Master(MasterRecord::default()),
        RecordType::Mdltyp => RecordPayload::Mdltyp(MdltypRecord::default()),
        RecordType::Model => RecordPayload::Model(ModelRecord::default()),
        RecordType::Mtrix => RecordPayload::Mtrix(MtrixRecord::default()),
        RecordType::Nummdl => RecordPayload::Nummdl(NummdlRecord::default()),
        RecordType::Obslte => RecordPayload::Obslte(ObslteRecord::default()),
        RecordType::Origx => RecordPayload::Origx(OrigxRecord::default()),
        RecordType::Revdat => RecordPayload::Revdat(RevdatRecord::default()),
        RecordType::Scale => RecordPayload::Scale(ScaleRecord::default()),
        RecordType::Seqres => RecordPayload::Seqres(SeqresRecord::default()),
        RecordType::Sheet => RecordPayload::Sheet(SheetRecord::default()),
        RecordType::Site => RecordPayload::Site(SiteRecord::default()),
        RecordType::Source => RecordPayload::Source(SourceRecord::default()),
        RecordType::Split => RecordPayload::Split(SplitRecord::default()),
        RecordType::Sprsde => RecordPayload::Sprsde(SprsdeRecord::default()),
        RecordType::Ssbond => RecordPayload::Ssbond(SsbondRecord::default()),
        RecordType::Symop => RecordPayload::Symop(SymopRecord::default()),
        RecordType::Ter => RecordPayload::Ter(TerRecord::default()),
        RecordType::Title => RecordPayload::Title(TitleRecord::default()),
        RecordType::Trnsfm => RecordPayload::Trnsfm(TrnsfmRecord::default()),
        RecordType::Turn => RecordPayload::Turn(TurnRecord::default()),
        RecordType::Tvect => RecordPayload::Tvect(TvectRecord::default()),
        RecordType::User => RecordPayload::User(UserRecord::default()),
        RecordType::UserPdbrun => RecordPayload::UserPdbrun(UserPdbrunRecord::default()),
        RecordType::UserEyePos | RecordType::UserAtPos => {
            RecordPayload::UserEyePos(UserEyePosRecord::default())
        }
        RecordType::UserWindow => RecordPayload::UserWindow(UserWindowRecord::default()),
        RecordType::UserFocus => RecordPayload::UserFocus(UserFocusRecord::default()),
        RecordType::UserViewport => RecordPayload::UserViewport(UserViewportRecord::default()),
        RecordType::UserBgColor => RecordPayload::UserBgColor(UserBgColorRecord::default()),
        RecordType::UserAngle => RecordPayload::UserAngle(UserAngleRecord::default()),
        RecordType::UserDistance => RecordPayload::UserDistance(UserDistanceRecord::default()),
        RecordType::UserFile => RecordPayload::UserFile(UserFileRecord::default()),
        RecordType::UserMarkname | RecordType::UserMark => {
            RecordPayload::UserMarkname(UserMarknameRecord::default())
        }
        RecordType::UserCName => RecordPayload::UserCName(UserCNameRecord::default()),
        RecordType::UserColor | RecordType::UserGfxColor => {
            RecordPayload::UserColor(UserColorRecord::default())
        }
        RecordType::UserRadius => RecordPayload::UserRadius(UserRadiusRecord::default()),
        RecordType::UserObject | RecordType::UserEndObj => {
            RecordPayload::UserObject(UserObjectRecord::default())
        }
        RecordType::UserChain => RecordPayload::UserChain(UserChainRecord::default()),
        RecordType::UserGfxBegin => RecordPayload::UserGfxBegin(UserGfxBeginRecord::default()),
        RecordType::UserGfxFont => RecordPayload::UserGfxFont(UserGfxFontRecord::default()),
        RecordType::UserGfxLabel => RecordPayload::UserGfxLabel(UserGfxLabelRecord::default()),
        RecordType::UserGfxNormal
        | RecordType::UserGfxVertex
        | RecordType::UserGfxTextPos
        | RecordType::UserGfxMove
        | RecordType::UserGfxDraw
        | RecordType::UserGfxMarker
        | RecordType::UserGfxPoint => RecordPayload::UserGfxPoint(UserGfxPointRecord::default()),
        RecordType::Aggrgt => RecordPayload::Aggrgt(AggrgtRecord::default()),
        RecordType::Expdta => RecordPayload::Expdta(ExpdtaRecord::default()),
        RecordType::Cmpont => RecordPayload::Cmpont(CmpontRecord::default()),
        RecordType::Unknown => RecordPayload::Unknown(UnknownRecord::default()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record_type::RecordType;

    type PayloadCheck = dyn Fn(&RecordPayload) -> bool;

    /// Invariant: payload_for maps every record kind to exactly the payload
    /// the C++ payloadFor assigns, case for case.
    #[test]
    fn payload_for_matches_the_cxx_mapping() {
        let expected: [(RecordType, &PayloadCheck); 82] = [
            (RecordType::End, &|p| {
                matches!(p, RecordPayload::Monostate(_))
            }),
            (RecordType::Endmdl, &|p| {
                matches!(p, RecordPayload::Monostate(_))
            }),
            (RecordType::UserGfxEnd, &|p| {
                matches!(p, RecordPayload::Monostate(_))
            }),
            (RecordType::Anisou, &|p| {
                matches!(p, RecordPayload::Anisou(_))
            }),
            (RecordType::Siguij, &|p| {
                matches!(p, RecordPayload::Anisou(_))
            }),
            (RecordType::Atom, &|p| matches!(p, RecordPayload::Atom(_))),
            (RecordType::Hetatm, &|p| matches!(p, RecordPayload::Atom(_))),
            (RecordType::Sigatm, &|p| matches!(p, RecordPayload::Atom(_))),
            (RecordType::Zdatom, &|p| matches!(p, RecordPayload::Atom(_))),
            (RecordType::Author, &|p| {
                matches!(p, RecordPayload::Author(_))
            }),
            (RecordType::Caveat, &|p| {
                matches!(p, RecordPayload::Caveat(_))
            }),
            (RecordType::Compnd, &|p| {
                matches!(p, RecordPayload::Compnd(_))
            }),
            (RecordType::Conect, &|p| {
                matches!(p, RecordPayload::Conect(_))
            }),
            (RecordType::Cryst1, &|p| {
                matches!(p, RecordPayload::Cryst1(_))
            }),
            (RecordType::Formul, &|p| {
                matches!(p, RecordPayload::Formul(_))
            }),
            (RecordType::Ftnote, &|p| {
                matches!(p, RecordPayload::Agrdes(_))
            }),
            (RecordType::Remark, &|p| {
                matches!(p, RecordPayload::Agrdes(_))
            }),
            (RecordType::Symdes, &|p| {
                matches!(p, RecordPayload::Agrdes(_))
            }),
            (RecordType::Mtxdes, &|p| {
                matches!(p, RecordPayload::Agrdes(_))
            }),
            (RecordType::Cmpdes, &|p| {
                matches!(p, RecordPayload::Agrdes(_))
            }),
            (RecordType::Agrdes, &|p| {
                matches!(p, RecordPayload::Agrdes(_))
            }),
            (RecordType::Header, &|p| {
                matches!(p, RecordPayload::Header(_))
            }),
            (RecordType::Helix, &|p| matches!(p, RecordPayload::Helix(_))),
            (RecordType::Het, &|p| matches!(p, RecordPayload::Het(_))),
            (RecordType::Jrnl, &|p| matches!(p, RecordPayload::Jrnl(_))),
            (RecordType::Keywds, &|p| {
                matches!(p, RecordPayload::Keywds(_))
            }),
            (RecordType::Master, &|p| {
                matches!(p, RecordPayload::Master(_))
            }),
            (RecordType::Mdltyp, &|p| {
                matches!(p, RecordPayload::Mdltyp(_))
            }),
            (RecordType::Model, &|p| matches!(p, RecordPayload::Model(_))),
            (RecordType::Mtrix, &|p| matches!(p, RecordPayload::Mtrix(_))),
            (RecordType::Nummdl, &|p| {
                matches!(p, RecordPayload::Nummdl(_))
            }),
            (RecordType::Obslte, &|p| {
                matches!(p, RecordPayload::Obslte(_))
            }),
            (RecordType::Origx, &|p| matches!(p, RecordPayload::Origx(_))),
            (RecordType::Revdat, &|p| {
                matches!(p, RecordPayload::Revdat(_))
            }),
            (RecordType::Scale, &|p| matches!(p, RecordPayload::Scale(_))),
            (RecordType::Seqres, &|p| {
                matches!(p, RecordPayload::Seqres(_))
            }),
            (RecordType::Sheet, &|p| matches!(p, RecordPayload::Sheet(_))),
            (RecordType::Site, &|p| matches!(p, RecordPayload::Site(_))),
            (RecordType::Source, &|p| {
                matches!(p, RecordPayload::Source(_))
            }),
            (RecordType::Split, &|p| matches!(p, RecordPayload::Split(_))),
            (RecordType::Sprsde, &|p| {
                matches!(p, RecordPayload::Sprsde(_))
            }),
            (RecordType::Ssbond, &|p| {
                matches!(p, RecordPayload::Ssbond(_))
            }),
            (RecordType::Symop, &|p| matches!(p, RecordPayload::Symop(_))),
            (RecordType::Ter, &|p| matches!(p, RecordPayload::Ter(_))),
            (RecordType::Title, &|p| matches!(p, RecordPayload::Title(_))),
            (RecordType::Trnsfm, &|p| {
                matches!(p, RecordPayload::Trnsfm(_))
            }),
            (RecordType::Turn, &|p| matches!(p, RecordPayload::Turn(_))),
            (RecordType::Tvect, &|p| matches!(p, RecordPayload::Tvect(_))),
            (RecordType::User, &|p| matches!(p, RecordPayload::User(_))),
            (RecordType::UserPdbrun, &|p| {
                matches!(p, RecordPayload::UserPdbrun(_))
            }),
            (RecordType::UserEyePos, &|p| {
                matches!(p, RecordPayload::UserEyePos(_))
            }),
            (RecordType::UserAtPos, &|p| {
                matches!(p, RecordPayload::UserEyePos(_))
            }),
            (RecordType::UserWindow, &|p| {
                matches!(p, RecordPayload::UserWindow(_))
            }),
            (RecordType::UserFocus, &|p| {
                matches!(p, RecordPayload::UserFocus(_))
            }),
            (RecordType::UserViewport, &|p| {
                matches!(p, RecordPayload::UserViewport(_))
            }),
            (RecordType::UserBgColor, &|p| {
                matches!(p, RecordPayload::UserBgColor(_))
            }),
            (RecordType::UserAngle, &|p| {
                matches!(p, RecordPayload::UserAngle(_))
            }),
            (RecordType::UserDistance, &|p| {
                matches!(p, RecordPayload::UserDistance(_))
            }),
            (RecordType::UserFile, &|p| {
                matches!(p, RecordPayload::UserFile(_))
            }),
            (RecordType::UserMarkname, &|p| {
                matches!(p, RecordPayload::UserMarkname(_))
            }),
            (RecordType::UserMark, &|p| {
                matches!(p, RecordPayload::UserMarkname(_))
            }),
            (RecordType::UserCName, &|p| {
                matches!(p, RecordPayload::UserCName(_))
            }),
            (RecordType::UserColor, &|p| {
                matches!(p, RecordPayload::UserColor(_))
            }),
            (RecordType::UserGfxColor, &|p| {
                matches!(p, RecordPayload::UserColor(_))
            }),
            (RecordType::UserRadius, &|p| {
                matches!(p, RecordPayload::UserRadius(_))
            }),
            (RecordType::UserObject, &|p| {
                matches!(p, RecordPayload::UserObject(_))
            }),
            (RecordType::UserEndObj, &|p| {
                matches!(p, RecordPayload::UserObject(_))
            }),
            (RecordType::UserChain, &|p| {
                matches!(p, RecordPayload::UserChain(_))
            }),
            (RecordType::UserGfxBegin, &|p| {
                matches!(p, RecordPayload::UserGfxBegin(_))
            }),
            (RecordType::UserGfxFont, &|p| {
                matches!(p, RecordPayload::UserGfxFont(_))
            }),
            (RecordType::UserGfxLabel, &|p| {
                matches!(p, RecordPayload::UserGfxLabel(_))
            }),
            (RecordType::UserGfxNormal, &|p| {
                matches!(p, RecordPayload::UserGfxPoint(_))
            }),
            (RecordType::UserGfxVertex, &|p| {
                matches!(p, RecordPayload::UserGfxPoint(_))
            }),
            (RecordType::UserGfxTextPos, &|p| {
                matches!(p, RecordPayload::UserGfxPoint(_))
            }),
            (RecordType::UserGfxMove, &|p| {
                matches!(p, RecordPayload::UserGfxPoint(_))
            }),
            (RecordType::UserGfxDraw, &|p| {
                matches!(p, RecordPayload::UserGfxPoint(_))
            }),
            (RecordType::UserGfxMarker, &|p| {
                matches!(p, RecordPayload::UserGfxPoint(_))
            }),
            (RecordType::UserGfxPoint, &|p| {
                matches!(p, RecordPayload::UserGfxPoint(_))
            }),
            (RecordType::Aggrgt, &|p| {
                matches!(p, RecordPayload::Aggrgt(_))
            }),
            (RecordType::Expdta, &|p| {
                matches!(p, RecordPayload::Expdta(_))
            }),
            (RecordType::Cmpont, &|p| {
                matches!(p, RecordPayload::Cmpont(_))
            }),
            (RecordType::Unknown, &|p| {
                matches!(p, RecordPayload::Unknown(_))
            }),
        ];
        assert_eq!(expected.len(), RecordType::ALL.len());
        for (kind, matches) in expected {
            assert!(matches(&payload_for(kind)), "wrong payload for {kind}");
        }
    }

    /// Invariant: defaults mirror the C++ member initializers — single-char
    /// codes are blanks (never NUL) and spec-optional columns stay unset.
    #[test]
    fn defaults_mirror_the_cxx_member_initializers() {
        let residue = Residue::default();
        assert_eq!(residue.name, "");
        assert_eq!(residue.chain_id, ' ');
        assert_eq!(residue.seq_num, 0);
        assert_eq!(residue.insert_code, ' ');

        let atom = AtomRecord::default();
        assert_eq!(atom.alt_loc, ' ');
        assert_eq!(atom.xyz, [0.0; 3]);
        assert_eq!(atom.occupancy, None);
        assert_eq!(atom.temp_factor, None);
        assert_eq!(atom.zdatom, None);

        let anisou = AnisouRecord::default();
        assert_eq!(anisou.alt_loc, ' ');
        assert_eq!(anisou.u, [0; 6]);

        let formul = FormulRecord::default();
        assert_eq!(formul.exclude, ' ');

        let angle = UserAngleRecord::default();
        assert_eq!(angle.which, None);
    }
}
