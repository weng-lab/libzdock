// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

// Differential driver for tests/differential_zdock.rs: reads (M-)ZDOCK file
// paths from stdin, one per line, and prints one summary line per file:
// the error message, or every parsed value (doubles as their bits) and the
// hex of the text operator<< writes.

#include "Exception.hpp"
#include "ZDOCK.hpp"

#include <cinttypes>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <sstream>
#include <string>

namespace {

void bits(double x) {
  std::uint64_t u;
  std::memcpy(&u, &x, sizeof u);
  std::printf(" %016" PRIx64, u);
}

void hex(const std::string &s) {
  std::printf(" ");
  for (unsigned char c : s) {
    std::printf("%02x", c);
  }
}

void structure(const zdock::Structure &s) {
  hex(s.filename);
  for (double x : s.translation) {
    bits(x);
  }
  for (double x : s.rotation) {
    bits(x);
  }
}

} // namespace

int main() {
  std::string path;
  while (std::getline(std::cin, path)) {
    try {
      const zdock::ZDOCK z(path);
      std::printf("OK %d %d %d %d %d", z.ismzdock(), z.isswitched(),
                  z.isfixed(), z.version(), z.boxsize());
      bits(z.spacing());
      if (z.ismzdock()) {
        std::printf(" %d", z.symmetry());
        structure(z.structure());
      } else {
        structure(z.receptor());
        structure(z.ligand());
      }
      std::printf(" %zu", z.npredictions());
      for (const auto &p : z.predictions()) {
        for (double x : p.rotation) {
          bits(x);
        }
        std::printf(" %d %d %d", p.translation[0], p.translation[1],
                    p.translation[2]);
        bits(p.score);
      }
      std::ostringstream text;
      text << z;
      hex(text.str());
      std::printf("\n");
    } catch (const zdock::Exception &e) {
      std::printf("ERR %s\n", e.what());
    }
  }
  return 0;
}
