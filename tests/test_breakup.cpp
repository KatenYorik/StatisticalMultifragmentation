#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <utility>
#include <vector>

#include "StatisticalMultifragmentation/StatisticalMultifragmentation.h"
#include "StatisticalMultifragmentation/model/Fragment.h"
#include "StatisticalMultifragmentation/model/Parameters.h"
#include "StatisticalMultifragmentation/model/Temperature.h"
#include "StatisticalMultifragmentation/sampler/MicrocanonicalRJMCMC.h"

#include "TestCheck.h"

using namespace smm;
using smm::test::Check;

namespace {
  Fragment MakeFragment(int A, int Z) {
    return Fragment(AtomicMass(MultifragmentationUInt(A)), ChargeNumber(MultifragmentationUInt(Z)));
  }

  Particle MakeNucleus(int A, int Z, double excitation, const Vector3& beta) {
    LorentzVector momentum(0., 0., 0., MakeFragment(A, Z).GetGroundStateMass() + excitation);
    momentum.boost(beta);
    return Particle(AtomicMass(MultifragmentationUInt(A)), ChargeNumber(MultifragmentationUInt(Z)), momentum);
  }

  void TestConservation() {
    std::printf("\n== conservation: A, Z, 4-momentum, excitation of products\n");
    const std::vector<std::pair<int, int>> sources{{40, 18}, {100, 44}, {197, 79}};
    const std::vector<double> perNucleon{1., 3., 5., 8., 12.};
    const std::vector<Vector3> betas{{0., 0., 0.}, {0.3, 0.2, -0.4}};
    constexpr int kEvents = 100;

    long badSum = 0, events = 0, brokeUp = 0;
    double maxEnergy = 0., maxMomentum = 0., maxExcitation = 0.;
    for (const auto& [A0, Z0] : sources) {
      for (const double energyPerNucleon : perNucleon) {
        for (const Vector3& beta : betas) {
          StatisticalMultifragmentation model;
          const Particle nucleus = MakeNucleus(A0, Z0, energyPerNucleon * A0, beta);
          for (int i = 0; i < kEvents; ++i, ++events) {
            const ParticleVector products = model.BreakItUp(nucleus);
            brokeUp += products.size() > 1;
            const Temperature temperature(parameters, model.GetLastTemperature());
            int sumA = 0, sumZ = 0;
            LorentzVector total;
            for (const Particle& product : products) {
              const int a = MultifragmentationInt(product.GetAtomicMass());
              sumA += a;
              sumZ += MultifragmentationInt(product.GetChargeNumber());
              total += product.GetMomentum();
              if (products.size() > 1 && a > 3) {
                const Fragment fragment(product.GetAtomicMass(), product.GetChargeNumber());
                maxExcitation = std::max(maxExcitation,
                                         std::abs(fragment.GetExcitationEnergy(temperature) - product.GetExcitationEnergy()));
              }
            }
            if (sumA != A0 || sumZ != Z0) { ++badSum; }
            maxEnergy = std::max(maxEnergy, std::abs(total.e() - nucleus.GetMomentum().e()));
            maxMomentum = std::max(maxMomentum, (total.vect() - nucleus.GetMomentum().vect()).mag());
          }
        }
      }
    }
    std::printf("  %ld events, %ld broke up: max |dE| = %.3g MeV, max |dp| = %.3g MeV/c, max |dU| = %.3g MeV\n", events,
                brokeUp, maxEnergy, maxMomentum, maxExcitation);
    Check(brokeUp > events / 2, "most events break up");
    Check(badSum == 0, "Sum A and Sum Z are conserved");
    Check(maxEnergy < 1e-5, "Sum E = E of the source within 1e-5 MeV");
    Check(maxMomentum < 1e-5, "Sum p = p of the source within 1e-5 MeV/c");
    Check(maxExcitation < 1e-5, "excitation of a product (A > 3) = U(T) of its fragment within 1e-5 MeV");
  }

  void TestNoBreakUp() {
    std::printf("\n== no break-up: the source is returned whole\n");
    const auto expectWhole = [](int A, int Z, double excitation, const char* what) {
      StatisticalMultifragmentation model;
      const Particle nucleus = MakeNucleus(A, Z, excitation, Vector3(0.1, 0., 0.));
      bool whole = true;
      for (int i = 0; i < 20 && whole; ++i) {
        const ParticleVector products = model.BreakItUp(nucleus);
        whole = products.size() == 1 && products[0].GetNucleiData() == nucleus.GetNucleiData()
                && products[0].GetMomentum() == nucleus.GetMomentum();
      }
      Check(whole, what);
    };
    expectWhole(197, 79, 0., "E* = 0: (197, 79) whole");
    expectWhole(100, 44, 1., "E* = 1 MeV, below threshold: (100, 44) whole");
    expectWhole(1, 1, 0., "proton at E* = 0");
    expectWhole(1, 1, 50., "proton at E* = 50 MeV");
    expectWhole(4, 2, 0., "alpha at E* = 0");

    bool light = true;
    for (const auto& [A, Z] : std::vector<std::pair<int, int>>{{2, 1}, {3, 1}, {4, 2}, {5, 2}, {8, 4}, {12, 6}}) {
      for (const double excitation : {5., 30., 100.}) {
        StatisticalMultifragmentation model;
        const Particle nucleus = MakeNucleus(A, Z, excitation, Vector3());
        try {
          for (int i = 0; i < 20; ++i) {
            int sumA = 0;
            for (const Particle& product : model.BreakItUp(nucleus)) {
              sumA += MultifragmentationInt(product.GetAtomicMass());
            }
            light = light && sumA == A;
          }
        } catch (const std::exception& e) {
          std::printf("  (%d, %d), E* = %g MeV: %s\n", A, Z, excitation, e.what());
          light = false;
        }
      }
    }
    Check(light, "light sources (A = 2...12): no exceptions, Sum A conserved");

    bool thrown = false;
    try {
      StatisticalMultifragmentation model;
      (void)model.BreakItUp(Particle(AtomicMass(4), ChargeNumber(6), LorentzVector(0., 0., 0., 4000.)));
    } catch (const std::invalid_argument&) {
      thrown = true;
    }
    Check(thrown, "Z > A: std::invalid_argument");
  }

  void TestRetries() {
    std::printf("\n== retries: kinematic failure of a channel (cold fragmentation preset)\n");
    parameters = presets::ColdFragmentation();
    int failures = 0, whole = 0, brokeUp = 0;
    for (double excitation = 6.5; excitation <= 10.; excitation += 0.25) {
      const Particle nucleus = MakeNucleus(197, 79, excitation, Vector3(0.1, 0., 0.));
      MicrocanonicalRJMCMC ensemble;
      const PartitionSample sample =
        ensemble.Sample(nucleus.GetAtomicMass(), nucleus.GetChargeNumber(), nucleus.GetExcitationEnergy());
      ParticleVector direct;
      const ChannelStatus status = sample.ok ? ensemble.GetParticles(direct) : ChannelStatus::ChannelClosed;

      StatisticalMultifragmentation model;
      const ParticleVector products = model.BreakItUp(nucleus);
      if (status == ChannelStatus::NoKineticEnergy) {
        ++failures;
        whole += products.size() == 1 && products[0].GetMomentum() == nucleus.GetMomentum();
      }
      brokeUp += products.size() > 1;
    }
    parameters = Parameters();
    Check(failures > 0, "NoKineticEnergy is reproduced");
    Check(whole == failures, "after the attempts are exhausted the source is returned whole");
    Check(brokeUp > 0, "above the threshold the source breaks up");
  }

  void TestNuclides() {
    std::printf("\n== nuclides: selection rule and unbound ground states\n");
    Check(MakeFragment(1, 0).IsKnownNuclide() && MakeFragment(1, 1).IsKnownNuclide(), "nucleons are allowed");
    Check(!MakeFragment(2, 2).IsKnownNuclide() && !MakeFragment(5, 0).IsKnownNuclide()
            && !MakeFragment(4, 4).IsKnownNuclide(),
          "Z = 0 and Z = A are forbidden for A > 1");
    Check(MakeFragment(197, 67).IsKnownNuclide() && !MakeFragment(197, 67).IsInMassTable(),
          "(197, 67) is allowed though not in AME12");
    bool unbound = true, bound = true;
    for (const auto& [a, z] : std::vector<std::pair<int, int>>{{5, 2}, {5, 3}, {6, 4}, {7, 2}, {8, 4}, {9, 5}}) {
      unbound = unbound && MakeFragment(a, z).GetMinSeparationEnergy() < 0.;
    }
    for (const auto& [a, z] : std::vector<std::pair<int, int>>{{1, 0}, {1, 1}, {2, 1}, {3, 1}, {3, 2}, {4, 2}, {6, 3},
                                                                {12, 6}, {56, 26}, {197, 79}, {208, 82}}) {
      bound = bound && MakeFragment(a, z).GetMinSeparationEnergy() > 0.;
    }
    Check(unbound, "5He, 5Li, 6Be, 7He, 8Be, 9B are unbound");
    Check(bound, "n, p, d, t, 3He, alpha, 6Li, 12C, 56Fe, 197Au, 208Pb are bound");

    StatisticalMultifragmentation model;
    const Particle nucleus = MakeNucleus(197, 67, 8. * 197, Vector3());
    int brokeUp = 0;
    for (int i = 0; i < 20; ++i) { brokeUp += model.BreakItUp(nucleus).size() > 1; }
    Check(brokeUp == 20, "(197, 67) at E*/A = 8 MeV breaks up");
  }
}

int main() {
  smm::test::Seed(12345);
  TestConservation();
  TestNoBreakUp();
  TestRetries();
  TestNuclides();
  return smm::test::Report();
}
