#include "StatisticalMultifragmentation/StatisticalMultifragmentation.h"

#include <atomic>
#include <sstream>

#include "G4Exception.hh"

using namespace smm;

namespace {
  constexpr MultifragmentationUInt kMaxAttempts = 20;

  ParticleVector NoBreakUp(const Particle& nucleus) {
    return {nucleus};
  }

  std::atomic<bool> sourceWarned{false};
  std::atomic<bool> productWarned{false};
  std::atomic<bool> unboundWarned{false};

  void WarnIfNotInMassTable(const Fragment& fragment, const char* role, const char* code, std::atomic<bool>& issued) {
    if (fragment.IsInMassTable() || issued.exchange(true)) { return; }
    std::ostringstream message;
    message << role << " (A, Z) = (" << MultifragmentationInt(fragment.GetAtomicMass()) << ", "
            << MultifragmentationInt(fragment.GetChargeNumber()) << ") is not in the AME12 mass table: its mass"
            << " comes from the Geant4 theoretical table or mass formula. Further warnings of this kind are suppressed.";
    G4Exception("smm::StatisticalMultifragmentation::BreakItUp", code, JustWarning, message.str().c_str());
  }

  void WarnIfUnbound(const Fragment& fragment) {
    if (unboundWarned.load()) { return; }
    const MultifragmentationFloat separationEnergy = fragment.GetMinSeparationEnergy();
    if (separationEnergy >= 0. || unboundWarned.exchange(true)) { return; }
    std::ostringstream message;
    message << "Fragment (A, Z) = (" << MultifragmentationInt(fragment.GetAtomicMass()) << ", "
            << MultifragmentationInt(fragment.GetChargeNumber()) << ") is unbound in its ground state: the smallest"
            << " separation energy is " << separationEnergy << " MeV. It is kept in the products."
            << " Further warnings of this kind are suppressed.";
    G4Exception("smm::StatisticalMultifragmentation::BreakItUp", "smm_mass_03", JustWarning, message.str().c_str());
  }
}

StatisticalMultifragmentation::StatisticalMultifragmentation(const RJMCMCConfig& config)
  : ensemble_(config)
{}

ParticleVector StatisticalMultifragmentation::BreakItUp(const Particle& nucleus) {
  const AtomicMass atomicMass = nucleus.GetAtomicMass();
  const ChargeNumber chargeNumber = nucleus.GetChargeNumber();
  const MultifragmentationFloat excitationEnergy = nucleus.GetExcitationEnergy();

  lastTemperature_ = 0.;

  ParticleVector products;
  for (MultifragmentationUInt attempt = 0; attempt < kMaxAttempts; ++attempt) {
    const PartitionSample sample = ensemble_.Sample(atomicMass, chargeNumber, excitationEnergy);
    WarnIfNotInMassTable(ensemble_.GetChain()->GetFragmentCache().GetFragment({atomicMass, chargeNumber}), "Source nucleus",
                         "smm_mass_01", sourceWarned);
    if (!sample.ok) { return NoBreakUp(nucleus); }

    lastTemperature_ = sample.temperature.value;

    if (sample.fragments.size() <= 1) { return NoBreakUp(nucleus); }

    if (ensemble_.GetParticles(products) != ChannelStatus::Ok) { continue; }

    for (const Fragment& fragment : sample.fragments) {
      WarnIfNotInMassTable(fragment, "Fragment", "smm_mass_02", productWarned);
      WarnIfUnbound(fragment);
    }

    const Vector3 boost = nucleus.GetMomentum().boostVector();
    for (Particle& product : products) {
      LorentzVector momentum = product.GetMomentum();
      momentum.boost(boost);
      product = Particle(product.GetAtomicMass(), product.GetChargeNumber(), momentum);
    }
    return products;
  }

  return NoBreakUp(nucleus);
}

MultifragmentationFloat StatisticalMultifragmentation::GetEnsembleTemperature() const {
  return ensemble_.GetMeanTemperature();
}

MultifragmentationFloat StatisticalMultifragmentation::GetLastTemperature() const {
  return lastTemperature_;
}
