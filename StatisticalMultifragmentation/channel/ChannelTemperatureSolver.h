#ifndef MULTIFRAGMENTATION_CHANNELTEMPERATURESOLVER_H
#define MULTIFRAGMENTATION_CHANNELTEMPERATURESOLVER_H

#include "StatisticalMultifragmentation/channel/Channel.h"
#include "StatisticalMultifragmentation/util/DataTypes.h"

namespace smm {

  ChannelTemperature SolveChannelTemperature(const Channel& channel, MultifragmentationFloat excitationEnergy,
                                             MultifragmentationFloat initialGuess);

}

#endif
