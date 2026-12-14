#ifndef MULTIFRAGMENTATION_PARTITIONWEIGHT_H
#define MULTIFRAGMENTATION_PARTITIONWEIGHT_H

#include <limits>
#include <vector>

#include "StatisticalMultifragmentation/channel/Channel.h"
#include "StatisticalMultifragmentation/model/Fragment.h"
#include "StatisticalMultifragmentation/util/DataTypes.h"

namespace smm {

  using Partition = std::vector<NucleiData>;

  constexpr MultifragmentationUInt kChannelStatusCount =
    static_cast<MultifragmentationUInt>(ChannelStatus::TemperatureNotFound) + 1;

  struct PartitionWeightValue {
    ChannelStatus status = ChannelStatus::Ok;

    MultifragmentationFloat logWeight = -std::numeric_limits<MultifragmentationFloat>::infinity();

    ChannelTemperature temperature;
  };

  struct PartitionSample {
    bool ok = false;

    FragmentVector fragments;

    ChannelTemperature temperature;
  };

  PartitionWeightValue EvaluateWeight(const Channel& channel, MultifragmentationFloat excitationEnergy,
                                      MultifragmentationFloat initialGuess);

  class FragmentCache {
  public:
    FragmentCache(AtomicMass atomicMass, ChargeNumber chargeNumber);

    AtomicMass GetAtomicMass() const;

    ChargeNumber GetChargeNumber() const;

    const Fragment& GetFragment(const NucleiData& nuclei) const;

    FragmentVector GetFragments(const Partition& partition) const;

    Channel MakeChannel(const Partition& partition) const;

  private:
    MultifragmentationUInt Index(const NucleiData& nuclei) const;

    AtomicMass atomicMass_;
    ChargeNumber chargeNumber_;

    mutable std::vector<Fragment> fragments_;
    mutable std::vector<bool> built_;
  };

}

#endif
