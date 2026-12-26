// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! The Eigen reduction the PDB wrapper uses (the centroid), in Eigen's exact
//! floating-point evaluation order, so results match the C++ build bit for
//! bit. The order is that of the default build (`-O3`, SSE2 on x86-64 or
//! NEON on arm64: two doubles per packet); a build with wider vectors
//! (`-march=native` with AVX) sums in another order and differs in the last
//! bits, from this port and from the default C++ build alike.

use crate::pdb::Coord;

/// `m.rowwise().sum()` of a `3 x n` matrix (Eigen 3.4,
/// `packetwise_redux_impl`): rows 0 and 1 form one packet, summed as column
/// 0 plus groups of four columns added pairwise, then the remaining columns
/// one by one; row 2, outside the packet, is summed in order.
pub(crate) fn rowwise_sum(m: &[Coord]) -> Coord {
    let Some(first) = m.first() else {
        return [0.0; 3];
    };
    let size = m.len();
    let size4 = (size - 1) & !3;
    let (mut p0, mut p1) = (first[0], first[1]);
    let mut i = 1;
    while i < size4 {
        let (a, b, c, d) = (m[i], m[i + 1], m[i + 2], m[i + 3]);
        p0 += (a[0] + b[0]) + (c[0] + d[0]);
        p1 += (a[1] + b[1]) + (c[1] + d[1]);
        i += 4;
    }
    for c in &m[i..] {
        p0 += c[0];
        p1 += c[1];
    }
    let mut p2 = first[2];
    for c in &m[1..] {
        p2 += c[2];
    }
    [p0, p1, p2]
}

/// `m.rowwise().mean()`: the sum divided by the column count.
pub(crate) fn rowwise_mean(m: &[Coord]) -> Coord {
    #[allow(clippy::cast_precision_loss)]
    let n = m.len() as f64;
    rowwise_sum(m).map(|s| s / n)
}
