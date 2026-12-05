// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

#include "CreateMultimer.hpp"
#include "PDB.hpp"
#include "TransformMultimer.hpp"
#include "Utils.hpp"
#include <string>
#include <unistd.h>

namespace zdock {

CreateMultimer::CreateMultimer(const std::string &zdockoutput,
                               const std::string &structure, const size_t n,
                               const int mer, const bool allrecords)
    : zdockfn_(zdockoutput), structurefn_(structure), n_(n), mer_(mer),
      allrecords_(allrecords) {}

void CreateMultimer::doCreate() {
  std::string recfn; // structure file name
  ZDOCK z(zdockfn_); // zdock output parser

  // check n within range
  if (n_ < 1 || n_ > z.npredictions()) {
    throw CreateMultimerException("Invalid prediction; valid range 1 - " +
                                  std::to_string(z.npredictions()));
  }

  // check m within range
  constexpr int chainCount =
      sizeof(TransformMultimer::CHAINS) / sizeof(TransformMultimer::CHAINS[0]);
  if (mer_ < -1 || mer_ >= z.symmetry() || mer_ >= chainCount ||
      (-1 == mer_ && z.symmetry() > chainCount)) {
    throw CreateMultimerException("Invalid component; valid range 0 - " +
                                  std::to_string(z.symmetry() - 1));
  }

  // grab prediction
  const zdock::Prediction &pred = z.predictions()[n_ - 1];

  // figure out structure file name
  if ("" == structurefn_) {
    recfn = Utils::copath(zdockfn_, z.structure().filename);
  } else {
    recfn = structurefn_;
  }

  // load structure
  PDB rec(recfn);
  TransformMultimer t(z);
  const auto m = rec.matrix();
  if (-1 == mer_) {
    for (int i = 0; i < z.symmetry(); ++i) {
      rec.setMatrix(t.txMultimer(m, pred, i));
      for (const auto &x : (allrecords_ ? rec.records() : rec.atoms())) {
        if (zdock::pdb::RecordType::ATOM == x->type() ||
            zdock::pdb::RecordType::HETATM == x->type()) {
          // each copy keeps the monomer's serials (as with -m and createlig
          // -c): they fit the five-digit column, and CONECT records stay valid
          x->asAtom().residue.chainId =
              TransformMultimer::CHAINS[i].c_str()[0];
        }
        std::cout << *x << '\n'; // no flush
      }
    }
  } else {
    rec.setMatrix(t.txMultimer(m, pred, mer_));
    for (const auto &x : (allrecords_ ? rec.records() : rec.atoms())) {
      if (zdock::pdb::RecordType::ATOM == x->type() ||
          zdock::pdb::RecordType::HETATM == x->type()) {
        x->asAtom().residue.chainId =
            TransformMultimer::CHAINS[mer_].c_str()[0];
      }
      std::cout << *x << '\n'; // no flush
    }
  }
}

/**
 * @brief Print command usage
 *
 * @param cmd command name
 * @param err error message if any
 */
void usage(const std::string &cmd, const std::string &err = "") {
  // print error if any
  if ("" != err) {
    std::cerr << "Error: " << err << std::endl << std::endl;
  }
  // print usage
  std::cerr << "usage: " << cmd << " [options] <zdock output>\n\n"
            << "  -n <integer>    index of prediction in M-ZDOCK file "
               "(defaults to 1; the top prediction)\n"
            << "  -r <filename>   structure PDB filename; defaults to structure "
               "in M-ZDOCK output\n"
            << "  -m <mer>        component of multimer to output (all if not "
               "specified)\n"
            << "  -a              return all records (by default only ATOM and "
               "HETATM are returned)\n"
            << std::endl;
}

} // namespace zdock

int main(int argc, char *argv[]) {
  std::string zdockfn, recfn;
  bool allrecords = false;
  size_t n = 1;
  int m = -1;
  int c;
  try {
    while ((c = getopt(argc, argv, "ahn:r:m:")) != -1) {
      switch (c) {
    case 'a':
      allrecords = true;
      break;
    case 'm': // prediction index
      m = zdock::Utils::parseInt(optarg);
      break;
    case 'n': // prediction index
      n = zdock::Utils::parseInt(optarg);
      break;
    case 'r': // alternative ligand
      recfn = optarg;
      break;
    case 'h': // usage
      zdock::usage(argv[0]);
      return 0;
    case '?':
      zdock::usage(argv[0]);
      return 1;
    default:
      return 1;
      }
    }
  } catch (const zdock::Exception &e) {
    zdock::usage(argv[0], e.what());
    return 1;
  }
  if (argc > optind) {
    zdockfn = argv[optind]; // zdock file
  } else {
    zdock::usage(argv[0], "No ZDOCK output file specified.");
    return 1;
  }
  try {
    zdock::CreateMultimer c(zdockfn, recfn, n, m, allrecords);
    c.doCreate();
  } catch (const zdock::Exception &e) {
    // something went wrong
    zdock::usage(argv[0], e.what());
    return 1;
  }
  return 0;
}
