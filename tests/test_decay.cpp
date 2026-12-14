#include <algorithm>
#include <cmath>
#include <cstdio>

#include "G4DeexPrecoParameters.hh"
#include "G4NuclearLevelData.hh"
#include "G4NucleiProperties.hh"

#include "StatisticalMultifragmentation/StatisticalMultifragmentation.h"
#include "StatisticalMultifragmentation/decay/Geant4Decay.h"
#include "StatisticalMultifragmentation/model/Fragment.h"

#include "TestCheck.h"

using namespace smm;
using smm::test::Check;

int main() {
  Geant4Decay::PrepareParticles();
  G4NuclearLevelData::GetInstance()->GetParameters()->SetVerbose(0);
  smm::test::Seed(12345);

  std::printf("\n== Geant4 de-excitation (Fermi AN) of break-up products\n");
  StatisticalMultifragmentation model;
  Geant4Decay decay;

  long events = 0, badSum = 0, unbound = 0, products = 0;
  double maxEnergy = 0., maxMomentum = 0.;
  for (const double energyPerNucleon : {3., 5., 8.}) {
    const double mass = G4NucleiProperties::GetNuclearMass(197, 79) + energyPerNucleon * 197.;
    LorentzVector momentum(0., 0., 0., mass);
    momentum.boost(Vector3(0., 0., 0.2));
    const Particle source(AtomicMass(197), ChargeNumber(79), momentum);
    for (int i = 0; i < 200; ++i, ++events) {
      const ParticleVector finalProducts = decay.Decay(model.BreakItUp(source));
      LorentzVector total = decay.GetRadiated();
      int sumA = 0, sumZ = 0;
      for (const Particle& p : finalProducts) {
        ++products;
        const int a = MultifragmentationInt(p.GetAtomicMass());
        const int z = MultifragmentationInt(p.GetChargeNumber());
        sumA += a;
        sumZ += z;
        total += p.GetMomentum();
        if (a > 1 && a <= 16 && Fragment(p.GetAtomicMass(), p.GetChargeNumber()).GetMinSeparationEnergy() < 0.) {
          ++unbound;
        }
      }
      if (sumA != 197 || sumZ != 79) { ++badSum; }
      maxEnergy = std::max(maxEnergy, std::abs(total.e() - source.GetMomentum().e()));
      maxMomentum = std::max(maxMomentum, (total.vect() - source.GetMomentum().vect()).mag());
    }
  }
  std::printf("  %ld events, %ld products: max |dE| = %.3g MeV, max |dp| = %.3g MeV/c (gammas included)\n", events,
              products, maxEnergy, maxMomentum);
  Check(badSum == 0, "Sum A and Sum Z are conserved");
  Check(maxEnergy < 1e-2, "energy is conserved within 10 keV");
  Check(maxMomentum < 1e-2, "momentum is conserved within 10 keV/c");
  Check(unbound == 0, "no unbound light nuclei among the final products");
  return smm::test::Report();
}
