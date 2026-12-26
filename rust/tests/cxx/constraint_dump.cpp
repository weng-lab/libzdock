// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

// Differential driver for tests/differential_constraints.rs: parses each
// stdin line as one constraint and prints the error message, or the
// written text and the distance's bits.

#include "Constraints.hpp"
#include "Exception.hpp"

#include <cinttypes>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <sstream>
#include <string>

int main() {
  std::string line;
  while (std::getline(std::cin, line)) {
    std::istringstream input(line + "\n");
    zdock::Constraint c;
    try {
      input >> c;
      std::ostringstream text;
      text << c;
      std::uint64_t u;
      std::memcpy(&u, &c.distance, sizeof u);
      std::printf("OK %s %016" PRIx64 "\n", text.str().c_str(), u);
    } catch (const zdock::Exception &e) {
      std::printf("ERR %s\n", e.what());
    }
  }
  return 0;
}
