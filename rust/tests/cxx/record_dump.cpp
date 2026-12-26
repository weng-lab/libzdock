// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

// The C++ side of the differential fuzz test (rust/tests/differential.rs).
// Reads "<pdbrun version digit>|<record line>" lines and prints, per line,
// what Record::parse made of it; the Rust test prints the same summary.

#include "Record.hpp"

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <string>

namespace p = zdock::pdb;

namespace {

void bits(std::string &out, double value) {
  std::uint64_t raw = 0;
  std::memcpy(&raw, &value, sizeof(raw));
  char buf[20];
  std::snprintf(buf, sizeof(buf), " %016llx",
                static_cast<unsigned long long>(raw));
  out += buf;
}

} // namespace

int main() {
  std::ios::sync_with_stdio(false);
  std::string input;
  while (std::getline(std::cin, input)) {
    p::ParseContext context;
    context.pdbrunVersion = input[0] - '0';
    const auto record = p::Record::parse(input.substr(2), context);
    std::string out = std::to_string(context.pdbrunVersion) + "\t" +
                      std::to_string(context.coordinateRejections) + "\t";
    if (!record) {
      std::cout << out << "NONE\n";
      continue;
    }
    out += to_string(record->type()) + "\t" +
           record->chars(p::WriteContext{5}) + "\t" +
           record->chars(p::WriteContext{6}) + "\t";
    if (record->isAtom()) {
      const auto &atom = record->asAtom();
      for (const double x : atom.xyz)
        bits(out, x);
      bits(out, atom.occupancy.value_or(-1.0));
      bits(out, atom.tempFactor.value_or(-1.0));
      if (atom.zdatom) {
        bits(out, atom.zdatom->rad);
        bits(out, atom.zdatom->chg);
      }
    }
    std::cout << out << '\n';
  }
  return 0;
}
