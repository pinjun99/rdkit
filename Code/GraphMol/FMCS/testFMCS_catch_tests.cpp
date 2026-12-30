//
// Copyright (C) David Cosgrove and other RDKit contributors 2026.
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.

#include <chrono>
#include <string>

#include <GraphMol/SmilesParse/SmilesParse.h>

#include "FMCS.h"

#include <catch2/catch_all.hpp>

using namespace RDKit;

TEST_CASE("Github9034") {
  std::vector<ROMOL_SPTR> mols;
  const char *smi[] = {
      "C1CCCCC1",
      "C1CCCC1",
  };

  for (auto &i : smi) {
    mols.emplace_back(v2::SmilesParse::MolFromSmiles(i));
  }
  MCSParameters p;
  p.Verbose = true;
  p.StoreAll = true;
  auto res = findMCS(mols, &p);
  // The bug was a crash caused by p.Verbose = true.  So the real test
  // is whether this completes correctly, but check a few things.
  CHECK(res.DegenerateSmartsQueryMolDict.size() == 4);
  for (const auto &r : res.DegenerateSmartsQueryMolDict) {
    CHECK(r.second->getNumAtoms() == 5);
  }
}

TEST_CASE("Github10092") {
  // Highly branched pair from github #10092. A single seed-growing step can
  // spend a long time in substructure matching, so timeout and the progress
  // callback must be checked during matching as well as between steps.
  const std::string arm = "C(C(C)(C)C)(C(C)(C)C)C(C)(C)C";
  const std::string smi1 = "C(" + arm + ")(" + arm + ")" + arm;
  const std::string smi2 = smi1.substr(0, smi1.size() - 1) + "O";
  std::vector<ROMOL_SPTR> mols{
      v2::SmilesParse::MolFromSmiles(smi1),
      v2::SmilesParse::MolFromSmiles(smi2),
  };
  REQUIRE(mols[0]);
  REQUIRE(mols[1]);

  MCSParameters p;
  p.Timeout = 2;
  const auto t0 = std::chrono::steady_clock::now();
  const auto res = findMCS(mols, &p);
  const auto elapsed =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
          .count();
  CHECK(res.Canceled);
  CHECK(res.NumAtoms >= 22);
  CHECK(res.NumBonds >= 21);
  CHECK(elapsed < 20.0);

  unsigned int callbackCalls = 0;
  MCSParameters progressParams;
  progressParams.Timeout = 0;
  progressParams.ProgressCallbackUserData = &callbackCalls;
  progressParams.ProgressCallback = [](const MCSProgressData &,
                                       const MCSParameters &, void *userData) {
    auto *calls = static_cast<unsigned int *>(userData);
    ++(*calls);
    return *calls < 8;
  };
  const auto t1 = std::chrono::steady_clock::now();
  const auto progressRes = findMCS(mols, &progressParams);
  const auto progressElapsed =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t1)
          .count();
  CHECK(progressRes.Canceled);
  CHECK(callbackCalls >= 8);
  CHECK(progressRes.NumAtoms >= 22);
  CHECK(progressElapsed < 20.0);

  // An easy pair must still finish normally when a timeout is set.
  std::vector<ROMOL_SPTR> easyMols{
      v2::SmilesParse::MolFromSmiles("C1CCCCC1"),
      v2::SmilesParse::MolFromSmiles("C1CCCC1"),
  };
  MCSParameters easyParams;
  easyParams.Timeout = 5;
  const auto easyRes = findMCS(easyMols, &easyParams);
  CHECK(!easyRes.Canceled);
  CHECK(easyRes.NumAtoms == 5);
}
