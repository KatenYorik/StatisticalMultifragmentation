#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "StatisticalMultifragmentation/model/Fragment.h"
#include "StatisticalMultifragmentation/sampler/PartitionChain.h"
#include "StatisticalMultifragmentation/sampler/PartitionWeight.h"

#include "TestCheck.h"

using namespace smm;
using smm::test::Check;

namespace {
  NucleiData Nuclei(int a, int z) {
    return {AtomicMass(MultifragmentationUInt(a)), ChargeNumber(MultifragmentationUInt(z))};
  }

  std::vector<int> Key(Partition partition) {
    std::sort(partition.begin(), partition.end());
    std::vector<int> key;
    for (const NucleiData& x : partition) { key.push_back(int(x.atomicMass) * 1000 + int(x.chargeNumber)); }
    return key;
  }

  void Partitions(int A0, int Z0, unsigned maxMultiplicity, const std::function<void(const Partition&)>& visit) {
    const FragmentCache cache{AtomicMass(MultifragmentationUInt(A0)), ChargeNumber(MultifragmentationUInt(Z0))};
    std::vector<NucleiData> species;
    for (int a = 1; a <= A0; ++a) {
      for (int z = 0; z <= std::min(a, Z0); ++z) {
        if (cache.GetFragment(Nuclei(a, z)).GetSpinDegeneracy() > 0) { species.push_back(Nuclei(a, z)); }
      }
    }
    Partition current;
    std::function<void(std::size_t, int, int)> recurse = [&](std::size_t start, int restA, int restZ) {
      if (restA == 0) {
        if (restZ == 0) { visit(current); }
        return;
      }
      if (maxMultiplicity > 0 && current.size() >= maxMultiplicity) { return; }
      for (std::size_t s = start; s < species.size(); ++s) {
        const int a = int(species[s].atomicMass), z = int(species[s].chargeNumber);
        if (a > restA) { break; }
        if (z > restZ || restZ - z > restA - a) { continue; }
        current.push_back(species[s]);
        recurse(s, restA - a, restZ - z);
        current.pop_back();
      }
    };
    recurse(0, A0, Z0);
  }

  void Balance(const std::string& name, const ChainConfig& base, int A0, int Z0, double energyPerNucleon,
               unsigned maxMultiplicity, long steps) {
    const FragmentCache cache{AtomicMass(MultifragmentationUInt(A0)), ChargeNumber(MultifragmentationUInt(Z0))};
    const double excitation = energyPerNucleon * A0;

    std::vector<std::pair<std::vector<int>, double>> logs;
    double maxLog = -1e300;
    Partitions(A0, Z0, maxMultiplicity, [&](const Partition& partition) {
      const PartitionWeightValue value = EvaluateWeight(cache.MakeChannel(partition), excitation, 1.);
      if (value.status != ChannelStatus::Ok) { return; }
      logs.push_back({Key(partition), value.logWeight});
      maxLog = std::max(maxLog, value.logWeight);
    });
    double norm = 0.;
    for (const auto& entry : logs) { norm += std::exp(entry.second - maxLog); }
    std::map<std::vector<int>, double> exact;
    for (const auto& entry : logs) { exact[entry.first] = std::exp(entry.second - maxLog) / norm; }

    ChainConfig config = base;
    config.maxMultiplicity = maxMultiplicity;
    PartitionChain chain(AtomicMass(MultifragmentationUInt(A0)), ChargeNumber(MultifragmentationUInt(Z0)), config);
    if (!chain.Reset(excitation)) {
      Check(false, "the chain finds a starting partition");
      return;
    }
    for (int i = 0; i < 20000; ++i) { chain.Step(); }
    std::map<std::vector<int>, long> histogram;
    for (long i = 0; i < steps; ++i) {
      chain.Step();
      ++histogram[Key(chain.GetPartition())];
    }

    long outside = 0;
    for (const auto& [key, count] : histogram) {
      if (exact.count(key) == 0) { outside += count; }
    }
    double distance = 0., noise = 0.;
    for (const auto& [key, p] : exact) {
      const auto it = histogram.find(key);
      const double f = it == histogram.end() ? 0. : double(it->second) / double(steps);
      distance += 0.5 * std::abs(f - p);
      noise += 0.4 * std::sqrt(p * (1. - p) / double(steps));
    }
    std::printf("  %-14s (%d, %d), E*/A = %.0f MeV, M <= %s: %zu partitions, TV = %.4f (noise ~ %.4f), outside %ld\n",
                name.c_str(), A0, Z0, energyPerNucleon,
                maxMultiplicity > 0 ? std::to_string(maxMultiplicity).c_str() : "inf", exact.size(), distance, noise,
                outside);
    Check(outside == 0, "the chain stays on the support of the weight");
    Check(distance < 10. * noise + 0.002, "chain frequencies = exact distribution (detailed balance)");
  }
}

int main() {
  smm::test::Seed(12345);
  std::printf("\n== detailed balance: chain against full enumeration of (A, Z) partitions\n");

  const ChainConfig uniform;
  ChainConfig hypergeometric;
  hypergeometric.splitCharge = SplitChargeLaw::Hypergeometric;
  ChainConfig multiway = hypergeometric;
  multiway.arityWeights = {1., 1., 1.};

  Balance("uniform", uniform, 12, 6, 2., 0, 3000000);
  Balance("uniform", uniform, 12, 6, 5., 0, 3000000);
  Balance("uniform", uniform, 16, 8, 8., 0, 3000000);
  Balance("uniform", uniform, 16, 8, 4., 3, 2000000);
  Balance("hypergeometric", hypergeometric, 16, 8, 8., 0, 3000000);
  Balance("J = 2, 3, 4", multiway, 16, 8, 8., 0, 3000000);
  return smm::test::Report();
}
