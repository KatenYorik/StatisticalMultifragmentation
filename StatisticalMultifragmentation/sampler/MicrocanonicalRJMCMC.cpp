#include "StatisticalMultifragmentation/sampler/MicrocanonicalRJMCMC.h"

#include <algorithm>
#include <stdexcept>

using namespace smm;

MicrocanonicalRJMCMC::MicrocanonicalRJMCMC(const RJMCMCConfig& config)
  : config_(config) {
  if (!(config_.burnInPerNucleon >= 0.) || !(config_.thinningPerNucleon >= 0.)) {
    throw std::invalid_argument("smm::MicrocanonicalRJMCMC: burn-in and thinning must be non-negative");
  }
}

void MicrocanonicalRJMCMC::Run(std::uint64_t steps, bool accumulate) {
  for (std::uint64_t i = 0; i < steps; ++i) {
    chain_->Step();
    if (accumulate) {
      sumTemperature_ += chain_->GetTemperature().value;
      sumMultiplicity_ += chain_->GetMultiplicity();
      ++accumulated_;
    }
  }
  steps_ += steps;
}

PartitionSample MicrocanonicalRJMCMC::Sample(AtomicMass atomicMass, ChargeNumber chargeNumber,
                                             MultifragmentationFloat excitationEnergy) {
  const MultifragmentationFloat A0 = MultifragmentationFloat(atomicMass);
  const bool sameNucleus = chain_ && atomicMass == atomicMass_ && chargeNumber == chargeNumber_;

  if (!sameNucleus || excitationEnergy != excitationEnergy_) {
    if (!sameNucleus) {
      chain_ = std::make_unique<PartitionChain>(atomicMass, chargeNumber, config_.chain);
      atomicMass_ = atomicMass;
      chargeNumber_ = chargeNumber;
    }
    excitationEnergy_ = excitationEnergy;
    sumTemperature_ = 0.;
    sumMultiplicity_ = 0.;
    accumulated_ = 0;
    steps_ = 0;

    started_ = chain_->Reset(excitationEnergy);
    if (started_) {
      const auto burnIn = std::max<std::uint64_t>(1, std::uint64_t(config_.burnInPerNucleon * A0));
      Run(burnIn / 2, false);
      Run(burnIn - burnIn / 2, true);
    }
  }

  PartitionSample sample;
  if (!started_) { return sample; }

  Run(std::max<std::uint64_t>(1, std::uint64_t(config_.thinningPerNucleon * A0)), true);

  sample.ok = true;
  sample.fragments.reserve(chain_->GetMultiplicity());
  for (const Fragment* fragment : chain_->GetChannel().GetFragments()) {
    sample.fragments.push_back(*fragment);
  }
  sample.temperature = chain_->GetTemperature();
  return sample;
}

ChannelStatus MicrocanonicalRJMCMC::GetParticles(ParticleVector& products) {
  if (!chain_ || !started_) {
    throw std::logic_error("smm::MicrocanonicalRJMCMC: GetParticles() without a successful Sample()");
  }
  return chain_->GetParticles(products);
}

MultifragmentationFloat MicrocanonicalRJMCMC::GetMeanTemperature() const {
  return accumulated_ > 0 ? sumTemperature_ / MultifragmentationFloat(accumulated_) : 0.;
}

MultifragmentationFloat MicrocanonicalRJMCMC::GetMeanMultiplicity() const {
  return accumulated_ > 0 ? sumMultiplicity_ / MultifragmentationFloat(accumulated_) : 0.;
}

const PartitionChain* MicrocanonicalRJMCMC::GetChain() const {
  return chain_.get();
}

std::uint64_t MicrocanonicalRJMCMC::GetStepsDone() const {
  return steps_;
}
