// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! The docking transforms: a port of `TransformUtil`, `TransformLigand` and
//! `TransformMultimer` (`src/zdock/Transform*`), which place the ligand of a
//! ZDOCK prediction, or each subunit of an M-ZDOCK prediction, in the
//! receptor's frame.
//!
//! Built on nalgebra rather than Eigen's exact operation order: results
//! agree with the C++ classes to within rounding (about 1e-12 on protein
//! coordinates), not bit for bit. The order in which the rotations and
//! translations compose, and their directions, are the C++ classes' exactly;
//! `tests/differential_transform.rs` compares both on every fixture
//! prediction.

use crate::error::Error;
use crate::pdb::Coord;
use crate::zdock::{Prediction, Structure, Zdock};
use nalgebra::{Isometry3, Point3, Translation3, UnitQuaternion, Vector3};
use std::f64::consts::PI;

/// A rigid transform: a rotation, then a translation.
pub type Rigid = Isometry3<f64>;

/// The Z-X-Z Euler rotation of the three angles, or its inverse.
pub fn euler_rotation(r: [f64; 3], inverse: bool) -> Rigid {
    let z = Vector3::z_axis();
    let x = Vector3::x_axis();
    let q = UnitQuaternion::from_axis_angle(&z, r[0])
        * UnitQuaternion::from_axis_angle(&x, r[1])
        * UnitQuaternion::from_axis_angle(&z, r[2]);
    let t = Rigid::from_parts(Translation3::identity(), q);
    if inverse { t.inverse() } else { t }
}

/// A grid translation brought into the box: cells at or past half the box
/// size count from the far side (C integer division for the half).
pub fn boxed_grid_coord(v: [i32; 3], boxsize: i32) -> Vector3<f64> {
    let half = boxsize / 2;
    let wrap = |c: i32| f64::from(if c >= half { c - boxsize } else { c });
    Vector3::new(wrap(v[0]), wrap(v[1]), wrap(v[2]))
}

fn translation(v: [f64; 3]) -> Rigid {
    Rigid::translation(v[0], v[1], v[2])
}

fn negated(v: [f64; 3]) -> [f64; 3] {
    v.map(|x| -x)
}

/// Applies a transform to coordinates.
pub fn apply(t: &Rigid, coords: &[Coord]) -> Vec<Coord> {
    coords
        .iter()
        .map(|c| {
            let p = t.transform_point(&Point3::new(c[0], c[1], c[2]));
            [p.x, p.y, p.z]
        })
        .collect()
}

/// Places a ZDOCK prediction's ligand (`zdock::TransformLigand`).
#[derive(Clone, Debug)]
pub struct LigandTransform {
    receptor: Structure,
    spacing: f64,
    boxsize: i32,
    switched: bool,
    fixed: bool,
    t0: Rigid,
    t1: Rigid,
    t2: Rigid,
}

impl LigandTransform {
    /// The transform for a ZDOCK file; M-ZDOCK output has no ligand.
    pub fn new(zdock: &Zdock) -> Result<Self, Error> {
        let unsupported =
            || Error::ZdockUnsupported("Ligand transformation requires ZDOCK output".into());
        let receptor = zdock.receptor().map_err(|_| unsupported())?.clone();
        let ligand = zdock.ligand().map_err(|_| unsupported())?;
        Ok(Self {
            t0: translation(negated(ligand.translation)) * euler_rotation(receptor.rotation, false),
            t1: translation(receptor.translation) * euler_rotation(ligand.rotation, true),
            t2: euler_rotation(ligand.rotation, false) * translation(negated(ligand.translation)),
            receptor,
            spacing: zdock.spacing(),
            boxsize: zdock.boxsize(),
            switched: zdock.is_switched(),
            fixed: zdock.is_fixed(),
        })
    }

    /// The grid translation in coordinate units, or its opposite.
    fn box_translation(&self, t: [i32; 3], opposite: bool) -> Rigid {
        let s = if opposite {
            -self.spacing
        } else {
            self.spacing
        };
        Rigid::from_parts(
            Translation3::from(s * boxed_grid_coord(t, self.boxsize)),
            UnitQuaternion::identity(),
        )
    }

    /// The rigid transform that takes the input ligand to this pose.
    pub fn pose(&self, pred: &Prediction) -> Rigid {
        if self.switched {
            // the receptor was rotated rather than the ligand
            let t =
                euler_rotation(pred.rotation, true) * self.box_translation(pred.translation, false);
            self.t1 * t * self.t0
        } else {
            let t = translation(self.receptor.translation)
                * self.box_translation(pred.translation, true)
                * euler_rotation(pred.rotation, false)
                * self.t2;
            if self.fixed {
                t
            } else {
                // the receptor had an initial random rotation: back to its frame
                euler_rotation(self.receptor.rotation, true) * t
            }
        }
    }

    /// The ligand coordinates in this pose.
    pub fn apply(&self, coords: &[Coord], pred: &Prediction) -> Vec<Coord> {
        apply(&self.pose(pred), coords)
    }
}

/// Places the subunits of an M-ZDOCK prediction (`zdock::TransformMultimer`).
#[derive(Clone, Debug)]
pub struct MultimerTransform {
    spacing: f64,
    boxsize: i32,
    symmetry: i32,
    alpha: f64,
    beta: f64,
    factor: f64,
    t0: Rigid,
}

impl MultimerTransform {
    /// Chain identifiers for the subunits, in order: up to 52.
    pub const CHAINS: &'static str = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz";

    /// The transform for an M-ZDOCK file.
    pub fn new(zdock: &Zdock) -> Result<Self, Error> {
        let unsupported =
            || Error::ZdockUnsupported("Multimer transformation requires M-ZDOCK output".into());
        let structure = zdock.structure().map_err(|_| unsupported())?;
        let symmetry = zdock.symmetry().map_err(|_| unsupported())?;
        // Pierce, Tong & Weng 2005: beta = 360/n, alpha = (180 - beta)/2,
        // |d| = |L| / (2 cos alpha)
        let beta = 2.0 * PI / f64::from(symmetry);
        let alpha = 0.5 * (PI - beta);
        Ok(Self {
            spacing: zdock.spacing(),
            boxsize: zdock.boxsize(),
            symmetry,
            alpha,
            beta,
            factor: 1.0 / (2.0 * alpha.cos()),
            t0: euler_rotation(structure.rotation, true)
                * translation(negated(structure.translation)),
        })
    }

    /// The number of subunits.
    pub fn symmetry(&self) -> i32 {
        self.symmetry
    }

    /// The rigid transform that takes the input structure to subunit `n`
    /// (counted from 0) of this pose.
    pub fn pose(&self, pred: &Prediction, n: usize) -> Result<Rigid, Error> {
        let component = i32::try_from(n)
            .ok()
            .filter(|&n| n < self.symmetry)
            .ok_or_else(|| {
                Error::ZdockUnsupported("Multimer component is outside the symmetry range".into())
            })?;
        let d = boxed_grid_coord(pred.translation, self.boxsize);
        let d = euler_rotation([0.0, 0.0, self.alpha], true) * (self.spacing * self.factor * d);
        let initial = Rigid::from_parts(Translation3::from(d), UnitQuaternion::identity());
        Ok(
            euler_rotation([0.0, 0.0, self.beta * f64::from(component)], true)
                * initial
                * euler_rotation([pred.rotation[0], pred.rotation[1], 0.0], true)
                * self.t0,
        )
    }

    /// The coordinates of subunit `n` of this pose.
    pub fn apply(
        &self,
        coords: &[Coord],
        pred: &Prediction,
        n: usize,
    ) -> Result<Vec<Coord>, Error> {
        Ok(apply(&self.pose(pred, n)?, coords))
    }
}
