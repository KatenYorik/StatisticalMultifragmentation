#ifndef MULTIFRAGMENTATION_STATISTICALMF_H
#define MULTIFRAGMENTATION_STATISTICALMF_H

#include "StatisticalMultifragmentation/channel/Channel.h"
#include "StatisticalMultifragmentation/sampler/MicrocanonicalRJMCMC.h"
#include "StatisticalMultifragmentation/util/DataTypes.h"
#include "StatisticalMultifragmentation/util/Particle.h"

namespace smm {

  class StatisticalMultifragmentation {
  public:
    explicit StatisticalMultifragmentation(const RJMCMCConfig& config = RJMCMCConfig());

    ParticleVector BreakItUp(const Particle& nucleus);

    [[nodiscard]] MultifragmentationFloat GetEnsembleTemperature() const;

    [[nodiscard]] MultifragmentationFloat GetLastTemperature() const;

  private:
    MicrocanonicalRJMCMC ensemble_;
    MultifragmentationFloat lastTemperature_ = 0.;
  };
}

#endif
