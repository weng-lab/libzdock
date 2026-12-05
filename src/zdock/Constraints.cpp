// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

#include "Constraints.hpp"
#include "Utils.hpp"
#include <fstream>
#include <regex>

namespace zdock {

Constraints::Constraints(const std::string &filename)
    : filename_(Utils::realpath(filename)) {
  std::ifstream infile(filename_);
  std::string line;
  int linenum = 1;
  if (infile.is_open()) {
    Constraint c;
    try {
      while (infile >> c) {
        cons_.push_back(c);
        linenum++;
      }
    } catch (const ConstraintException &e) {
      throw ConstraintException(
          "Error reading constraints (line: " + std::to_string(linenum) + ")");
    }
  } else {
    throw ConstraintException("Error opening file '" + filename_ + "'");
  }
}

const std::vector<Constraint> &Constraints::constraints() const {
  return cons_;
}

std::istream &operator>>(std::istream &s, Constraint &c) {
  // serial, atom, residue, chain, residue number (may be negative): twice
  const std::regex r(
      "^([0-9]+)\\s+([A-Z0-9]+)\\s+([A-Z0-9]+)\\s+(.)\\s+(-?[0-9]+)"
      "\\s+([0-9]+)\\s+([A-Z0-9]+)\\s+([A-Z0-9]+)\\s+(.)\\s+(-?[0-9]+)"
      "\\s+([0-9.]+)(\\s+(MIN|MAX))?$");
  std::smatch cm;
  std::string line;
  std::string ctype;
  if (std::getline(s, line)) {
    if (!line.empty() && '\r' == line.back()) {
      line.pop_back(); // CRLF file
    }
    if (std::regex_match(line, cm, r)) {
      try {
        c.recCoord.serialNum = std::stoi(cm[1]);
        c.recCoord.atomName = cm[2];
        c.recCoord.resName = cm[3];
        c.recCoord.chain = cm[4].str().c_str()[0];
        c.recCoord.resNum = std::stoi(cm[5]);
        c.ligCoord.serialNum = std::stoi(cm[6]);
        c.ligCoord.atomName = cm[7];
        c.ligCoord.resName = cm[8];
        c.ligCoord.chain = cm[9].str().c_str()[0];
        c.ligCoord.resNum = std::stoi(cm[10]);
        c.distance = std::stod(cm[11]);
        c.constraintType =
            ("MIN" == std::string(cm[13]) ? Constraint::MIN : Constraint::MAX);
      } catch (const std::exception &) {
        throw ConstraintException("Constraint format error; invalid number");
      }
    } else {
      throw ConstraintException("Constraint format error");
    }
  }
  return s;
}

} // namespace zdock
