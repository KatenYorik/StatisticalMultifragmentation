#include "StatisticalMultifragmentation/sampler/PartitionWeight.h"

#include <stdexcept>
#include <string>

#include "StatisticalMultifragmentation/model/Parameters.h"
#include "StatisticalMultifragmentation/model/Temperature.h"

using namespace smm;

PartitionWeightValue smm::EvaluateWeight(const Channel& channel, MultifragmentationFloat excitationEnergy,
                                         MultifragmentationFloat initialGuess) {
  PartitionWeightValue result;

  result.status = channel.CheckFragments();
  if (result.status != ChannelStatus::Ok) { return result; }

  result.temperature = channel.FindTemperature(excitationEnergy, initialGuess);
  if (result.temperature.status != ChannelStatus::Ok) {
    result.status = result.temperature.status;
    return result;
  }

  const Temperature temperature(parameters, result.temperature.value);
  result.logWeight = channel.GetEntropy(temperature);
  return result;
}

FragmentCache::FragmentCache(AtomicMass atomicMass, ChargeNumber chargeNumber)
  : atomicMass_(atomicMass)
  , chargeNumber_(chargeNumber) {
  if (atomicMass_ < AtomicMass(1) || MultifragmentationUInt(chargeNumber_) > MultifragmentationUInt(atomicMass_)) {
    throw std::invalid_argument("smm::FragmentCache: unphysical source (A, Z) = ("
                                + std::to_string(MultifragmentationUInt(atomicMass_)) + ", "
                                + std::to_string(MultifragmentationUInt(chargeNumber_)) + ")");
  }
  const MultifragmentationUInt size =
    (MultifragmentationUInt(atomicMass_) + 1) * (MultifragmentationUInt(chargeNumber_) + 1);
  fragments_.resize(size);
  built_.assign(size, false);
}

AtomicMass FragmentCache::GetAtomicMass() const {
  return atomicMass_;
}

ChargeNumber FragmentCache::GetChargeNumber() const {
  return chargeNumber_;
}

MultifragmentationUInt FragmentCache::Index(const NucleiData& nuclei) const {
  const MultifragmentationInt A = MultifragmentationInt(nuclei.atomicMass);
  const MultifragmentationInt Z = MultifragmentationInt(nuclei.chargeNumber);
  if (A < 1 || Z > A || A > MultifragmentationInt(atomicMass_) || Z > MultifragmentationInt(chargeNumber_)) {
    throw std::invalid_argument("smm::FragmentCache: fragment (A, Z) = (" + std::to_string(A) + ", "
                                + std::to_string(Z) + ") does not fit the source");
  }
  return MultifragmentationUInt(A) * (MultifragmentationUInt(chargeNumber_) + 1) + MultifragmentationUInt(Z);
}

const Fragment& FragmentCache::GetFragment(const NucleiData& nuclei) const {
  const MultifragmentationUInt index = Index(nuclei);
  if (!built_[index]) {
    fragments_[index] = Fragment(nuclei.atomicMass, nuclei.chargeNumber);
    built_[index] = true;
  }
  return fragments_[index];
}

FragmentVector FragmentCache::GetFragments(const Partition& partition) const {
  FragmentVector fragments;
  fragments.reserve(partition.size());
  for (const auto& nuclei : partition) {
    fragments.push_back(GetFragment(nuclei));
  }
  return fragments;
}

Channel FragmentCache::MakeChannel(const Partition& partition) const {
  std::vector<const Fragment*> fragments;
  fragments.reserve(partition.size());
  for (const auto& nuclei : partition) {
    fragments.push_back(&GetFragment(nuclei));
  }
  return Channel(atomicMass_, chargeNumber_, fragments);
}
