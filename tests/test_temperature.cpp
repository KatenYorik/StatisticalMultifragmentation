#include <algorithm>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

#include "StatisticalMultifragmentation/channel/Channel.h"
#include "StatisticalMultifragmentation/channel/ChannelTemperatureSolver.h"
#include "StatisticalMultifragmentation/model/Parameters.h"
#include "StatisticalMultifragmentation/model/Temperature.h"
#include "StatisticalMultifragmentation/sampler/PartitionChain.h"

#include "TestCheck.h"

using namespace smm;
using smm::test::Check;

namespace {
  struct Deviations {
    long channels = 0;
    long solved = 0;
    double energy = 0.;
    double heatCapacity = 0.;
    double chain = 0.;
    long mismatches = 0;
  };

  void Probe(const Channel& channel, double excitation, double chainTemperature, Deviations& d) {
    ++d.channels;
    const ChannelTemperature found = channel.FindTemperature(excitation, 1.);
    const ChannelTemperature direct = SolveChannelTemperature(channel, excitation, 1.);
    if (found.status != direct.status || found.value != direct.value) { ++d.mismatches; }
    if (found.status != ChannelStatus::Ok) { return; }
    ++d.solved;

    const double T = found.value;
    d.energy = std::max(d.energy, std::abs(channel.GetEnergy(Temperature(parameters, T)) - excitation) / excitation);
    d.chain = std::max(d.chain, std::abs(T - chainTemperature));

    const double h = 1e-5;
    const double numeric =
      (channel.GetEnergy(Temperature(parameters, T + h)) - channel.GetEnergy(Temperature(parameters, T - h))) / (2. * h);
    const double analytic = channel.GetHeatCapacity(Temperature(parameters, T));
    d.heatCapacity = std::max(d.heatCapacity, std::abs(numeric - analytic) / std::abs(analytic));
  }
}

int main() {
  smm::test::Seed(12345);
  std::printf("\n== channel temperature: E*(T) = E* on chain states\n");
  Deviations d;
  for (const auto& [A0, Z0] : std::vector<std::pair<int, int>>{{40, 18}, {100, 44}, {197, 79}}) {
    for (const double energyPerNucleon : {1., 3., 5., 8.}) {
      const double excitation = energyPerNucleon * A0;
      PartitionChain chain{AtomicMass(MultifragmentationUInt(A0)), ChargeNumber(MultifragmentationUInt(Z0))};
      if (!chain.Reset(excitation)) { continue; }
      for (int i = 0; i < 20 * A0; ++i) { chain.Step(); }
      for (int i = 0; i < 300; ++i) {
        for (int k = 0; k < A0 / 4; ++k) { chain.Step(); }
        Probe(chain.GetChannel(), excitation, chain.GetTemperature().value, d);
      }
    }
  }
  std::printf("  %ld channels, %ld solved: max |E(T) - E*| / E* = %.3g, max |dE/dT - C| / C = %.3g,"
              " max |T - T(chain)| = %.3g MeV\n",
              d.channels, d.solved, d.energy, d.heatCapacity, d.chain);
  Check(d.solved == d.channels, "every chain state has a temperature");
  Check(d.mismatches == 0, "Channel::FindTemperature = SolveChannelTemperature");
  Check(d.energy < 1e-9, "the root satisfies E*(T) = E* within 1e-9 relative");
  Check(d.heatCapacity < 1e-6, "GetHeatCapacity = dE*/dT (central difference) within 1e-6 relative");
  Check(d.chain < 1e-9, "the chain carries the temperature of its channel");
  return smm::test::Report();
}
