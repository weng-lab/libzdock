// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

// Differential driver for tests/differential_pdb.rs: reads PDB file paths
// from stdin, one per line, and prints one summary line per file: the error
// message, or the records, models, atoms, matrix and centroid (doubles as
// their bits; texts as an FNV-1a hash), then the records again after a
// setMatrix shift.

#include "Exception.hpp"
#include "PDB.hpp"

#include <cinttypes>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <string>

namespace {

std::uint64_t fnv(std::uint64_t h, const std::string &s) {
  for (unsigned char c : s) {
    h = (h ^ c) * 0x100000001b3ULL;
  }
  return (h ^ '\n') * 0x100000001b3ULL;
}

void bits(double x) {
  std::uint64_t u;
  std::memcpy(&u, &x, sizeof u);
  std::printf(" %016" PRIx64, u);
}

void records(const zdock::PDB &p) {
  std::uint64_t h = 0xcbf29ce484222325ULL;
  for (const auto &r : p.records()) {
    h = fnv(h, r->chars());
  }
  std::printf(" %zu:%016" PRIx64, p.records().size(), h);
}

void matrix(const zdock::PDB::Matrix &m) {
  std::printf(" m%ld", static_cast<long>(m.cols()));
  for (long i = 0; i < m.cols(); ++i) {
    bits(m(0, i));
    bits(m(1, i));
    bits(m(2, i));
  }
}

} // namespace

int main() {
  std::string path;
  while (std::getline(std::cin, path)) {
    try {
      zdock::PDB p(path);
      std::printf("OK");
      records(p);
      std::printf(" models %zu", p.nmodels());
      for (const auto &m : p.models()) {
        std::printf(" [%d %zu]", m->modelNum(), m->atoms().size());
        matrix(m->matrix());
      }
      std::printf(" atoms");
      for (const auto &a : p.atoms()) {
        std::printf(" %d", a->asAtom().serialNum);
      }
      matrix(p.matrix());
      if (p.matrix().cols() > 0) {
        const auto c = p.centroid();
        std::printf(" c");
        bits(c(0));
        bits(c(1));
        bits(c(2));
      }
      zdock::PDB::Matrix shifted = p.matrix();
      shifted.array() += 1.5;
      p.setMatrix(shifted);
      records(p);
      std::printf("\n");
    } catch (const zdock::Exception &e) {
      std::printf("ERR %s\n", e.what());
    }
  }
  return 0;
}
