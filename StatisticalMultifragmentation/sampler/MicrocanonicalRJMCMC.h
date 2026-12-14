#ifndef MULTIFRAGMENTATION_MICROCANONICALRJMCMC_H
#define MULTIFRAGMENTATION_MICROCANONICALRJMCMC_H

#include <cstdint>
#include <memory>

#include "StatisticalMultifragmentation/channel/Channel.h"
#include "StatisticalMultifragmentation/sampler/PartitionChain.h"
#include "StatisticalMultifragmentation/sampler/PartitionWeight.h"
#include "StatisticalMultifragmentation/util/DataTypes.h"

namespace smm {

  struct RJMCMCConfig {
    ChainConfig chain;

    MultifragmentationFloat burnInPerNucleon = 20.;

    MultifragmentationFloat thinningPerNucleon = 1.;
  };

  class MicrocanonicalRJMCMC {
  public:
    explicit MicrocanonicalRJMCMC(const RJMCMCConfig& config = RJMCMCConfig());

    PartitionSample Sample(AtomicMass atomicMass, ChargeNumber chargeNumber,
                           MultifragmentationFloat excitationEnergy);

    ChannelStatus GetParticles(ParticleVector& products);

    MultifragmentationFloat GetMeanTemperature() const;

    MultifragmentationFloat GetMeanMultiplicity() const;

    const PartitionChain* GetChain() const;

    std::uint64_t GetStepsDone() const;

  private:
    void Run(std::uint64_t steps, bool accumulate);

    RJMCMCConfig config_;

    std::unique_ptr<PartitionChain> chain_;

    AtomicMass atomicMass_{0};
    ChargeNumber chargeNumber_{0};
    MultifragmentationFloat excitationEnergy_ = -1.;
    bool started_ = false;

    MultifragmentationFloat sumTemperature_ = 0.;
    MultifragmentationFloat sumMultiplicity_ = 0.;
    std::uint64_t accumulated_ = 0;
    std::uint64_t steps_ = 0;
  };

}

#endif
