#ifndef MULTIFRAGMENTATION_TESTS_TESTCHECK_H
#define MULTIFRAGMENTATION_TESTS_TESTCHECK_H

#include <cstdio>

#include <CLHEP/Random/RandGauss.h>
#include <CLHEP/Random/Random.h>

namespace smm::test {

  inline int& Failures() {
    static int failures = 0;
    return failures;
  }

  inline void Check(bool ok, const char* what) {
    std::printf("  [%s] %s\n", ok ? " ok " : "FAIL", what);
    if (!ok) { ++Failures(); }
  }

  inline int Report() {
    std::printf("\n%s: %d failed\n", Failures() > 0 ? "FAIL" : "OK", Failures());
    return Failures() > 0 ? 1 : 0;
  }

  inline void Seed(long seed) {
    CLHEP::HepRandom::setTheSeed(seed);
    CLHEP::RandGauss::setFlag(false);
  }

}

#endif
