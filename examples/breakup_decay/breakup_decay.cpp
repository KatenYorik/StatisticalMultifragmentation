#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <utility>

#include <CLHEP/Random/Random.h>

#include "G4DeexPrecoParameters.hh"
#include "G4NuclearLevelData.hh"
#include "G4NucleiProperties.hh"

#include "StatisticalMultifragmentation/StatisticalMultifragmentation.h"
#include "StatisticalMultifragmentation/decay/Geant4Decay.h"

using namespace smm;

namespace {
  double Seconds(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  }
}

int main(int argc, char** argv) {
  const int A0 = argc > 1 ? std::atoi(argv[1]) : 197;
  const int Z0 = argc > 2 ? std::atoi(argv[2]) : 79;
  const double energyPerNucleon = argc > 3 ? std::atof(argv[3]) : 5.;
  const long events = argc > 4 ? std::atol(argv[4]) : 1000;
  const long seed = argc > 5 ? std::atol(argv[5]) : 12345;

  Geant4Decay::PrepareParticles();
  G4NuclearLevelData::GetInstance()->GetParameters()->SetVerbose(0);
  CLHEP::HepRandom::setTheSeed(seed);

  StatisticalMultifragmentation model;
  Geant4Decay decay;

  const double mass = G4NucleiProperties::GetNuclearMass(A0, Z0) + energyPerNucleon * A0;
  const Particle source(AtomicMass(MultifragmentationUInt(A0)), ChargeNumber(MultifragmentationUInt(Z0)),
                        LorentzVector(0., 0., 0., mass));

  double temperature = 0., primaryMultiplicity = 0., finalMultiplicity = 0., boundCharge = 0.;
  double breakUpTime = 0., decayTime = 0., maxEnergyBalance = 0.;
  long chargeViolations = 0;
  std::map<std::pair<int, int>, double> yields;
  for (long i = 0; i < events; ++i) {
    auto start = std::chrono::steady_clock::now();
    const ParticleVector primaries = model.BreakItUp(source);
    breakUpTime += Seconds(start);
    temperature += model.GetLastTemperature();
    primaryMultiplicity += double(primaries.size());

    start = std::chrono::steady_clock::now();
    const ParticleVector products = decay.Decay(primaries);
    decayTime += Seconds(start);
    finalMultiplicity += double(products.size());

    LorentzVector total = decay.GetRadiated();
    int A = 0, Z = 0;
    for (const Particle& p : products) {
      const int a = MultifragmentationInt(p.GetAtomicMass());
      const int z = MultifragmentationInt(p.GetChargeNumber());
      A += a;
      Z += z;
      total += p.GetMomentum();
      if (z >= 2) { boundCharge += z; }
      if (a <= 7) { yields[{a, z}] += 1.; }
    }
    if (A != A0 || Z != Z0) { ++chargeViolations; }
    maxEnergyBalance = std::max(maxEnergyBalance, std::abs((total - source.GetMomentum()).e()));
  }

  const double n = double(events);
  std::printf("source (%d, %d), E*/A = %.2f MeV, %ld events, seed %ld\n", A0, Z0, energyPerNucleon, events, seed);
  std::printf("break-up temperature %.3f MeV, multiplicity: primary %.2f, final %.2f, Z_bound %.2f\n", temperature / n,
              primaryMultiplicity / n, finalMultiplicity / n, boundCharge / n);
  std::printf("final yields per event:");
  for (const auto& [key, count] : yields) { std::printf(" (%d,%d) %.3f", key.first, key.second, count / n); }
  std::printf("\nA, Z violations %ld; max |E_final + E_gamma - E_source| %.3e MeV\n", chargeViolations, maxEnergyBalance);
  std::printf("time per event: break-up %.3f ms, Geant4 de-excitation (Fermi AN) %.3f ms\n", 1e3 * breakUpTime / n,
              1e3 * decayTime / n);
  return 0;
}
