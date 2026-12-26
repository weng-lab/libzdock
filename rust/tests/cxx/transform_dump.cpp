// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

// Differential driver for tests/differential_transform.rs: reads (M-)ZDOCK
// file paths from stdin and, for every prediction (and every subunit of an
// M-ZDOCK one), prints the probe points the transform places, one line each.

#include "Exception.hpp"
#include "TransformLigand.hpp"
#include "TransformMultimer.hpp"
#include "ZDOCK.hpp"

#include <cstdio>
#include <iostream>
#include <string>

int main() {
  zdock::PDB::Matrix probe(3, 4);
  probe << 0.0, 1.0, -37.5, 112.25,
           0.0, 2.0, 18.0, -64.5,
           0.0, 3.0, 5.125, 9.0;
  std::string path;
  while (std::getline(std::cin, path)) {
    const zdock::ZDOCK z(path);
    const auto print = [](const zdock::PDB::Matrix &m) {
      for (long c = 0; c < m.cols(); ++c) {
        std::printf("%.17g %.17g %.17g%s", m(0, c), m(1, c), m(2, c),
                    c + 1 < m.cols() ? " " : "\n");
      }
    };
    if (z.ismzdock()) {
      const zdock::TransformMultimer t(z);
      for (const auto &p : z.predictions()) {
        for (int n = 0; n < z.symmetry(); ++n) {
          print(t.txMultimer(probe, p, n));
        }
      }
    } else {
      const zdock::TransformLigand t(z);
      for (const auto &p : z.predictions()) {
        print(t.txLigand(probe, p));
      }
    }
  }
  return 0;
}
