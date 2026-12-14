#ifndef MULTIFRAGMENTATION_PARTITIONCHAIN_H
#define MULTIFRAGMENTATION_PARTITIONCHAIN_H

#include <array>
#include <cstdint>
#include <vector>

#include "StatisticalMultifragmentation/channel/Channel.h"
#include "StatisticalMultifragmentation/sampler/PartitionWeight.h"
#include "StatisticalMultifragmentation/util/DataTypes.h"

namespace smm {

  enum class MoveType : MultifragmentationUInt {
    Split,
    Merge,
    Shift,
    Exchange,
  };

  constexpr MultifragmentationUInt kMoveTypeCount = 4;

  constexpr MultifragmentationUInt kMaxArity = 4;

  enum class SplitChargeLaw : MultifragmentationUInt {
    Uniform,
    Hypergeometric,
  };

  struct MoveProbabilities {
    MultifragmentationFloat splitMerge = 0.3;
    MultifragmentationFloat shift = 0.25;
    MultifragmentationFloat exchange = 0.15;
  };

  struct ChainConfig {
    MoveProbabilities moves;

    std::array<MultifragmentationFloat, kMaxArity - 1> arityWeights{1., 0., 0.};

    SplitChargeLaw splitCharge = SplitChargeLaw::Uniform;

    MultifragmentationUInt maxMultiplicity = 0;
  };

  struct ChainStatistics {
    std::array<std::uint64_t, kMoveTypeCount> proposed{};
    std::array<std::uint64_t, kMoveTypeCount> accepted{};

    std::array<std::uint64_t, kMaxArity - 1> splitProposed{};
    std::array<std::uint64_t, kMaxArity - 1> splitAccepted{};
    std::array<std::uint64_t, kMaxArity - 1> mergeProposed{};
    std::array<std::uint64_t, kMaxArity - 1> mergeAccepted{};

    std::array<std::uint64_t, kChannelStatusCount> zeroWeight{};

    std::uint64_t weightEvaluations = 0;
    std::uint64_t temperatureEvaluations = 0;
  };

  class PartitionChain {
  public:
    PartitionChain(AtomicMass atomicMass, ChargeNumber chargeNumber, const ChainConfig& config = ChainConfig());

    PartitionChain(const PartitionChain&) = delete;

    PartitionChain& operator=(const PartitionChain&) = delete;

    bool Reset(MultifragmentationFloat excitationEnergy);

    bool SetState(const Partition& partition);

    bool Step();

    const Channel& GetChannel() const { return channel_; }

    Partition GetPartition() const;

    MultifragmentationUInt GetMultiplicity() const { return channel_.GetMultiplicity(); }

    MultifragmentationFloat GetExcitationEnergy() const { return excitationEnergy_; }

    MultifragmentationFloat GetLogWeight() const { return current_.logWeight; }

    const ChannelTemperature& GetTemperature() const { return current_.temperature; }

    ChannelStatus GetParticles(ParticleVector& products);

    const FragmentCache& GetFragmentCache() const { return cache_; }

    const ChainStatistics& GetStatistics() const { return statistics_; }

    void ResetStatistics();

  private:
    using Pieces = std::array<NucleiData, kMaxArity>;

    bool TrySplit();

    bool TryMerge();

    bool TryTransfer(MoveType type);

    MultifragmentationUInt DrawArity() const;

    void DrawDistinct(MultifragmentationUInt size, MultifragmentationUInt J, MultifragmentationUInt (&drawn)[kMaxArity],
                      MultifragmentationUInt (&sorted)[kMaxArity]) const;

    void DrawCharges(MultifragmentationInt z, MultifragmentationUInt J, const MultifragmentationInt (&masses)[kMaxArity],
                     MultifragmentationInt (&charges)[kMaxArity]) const;

    MultifragmentationFloat LogChargeProbability(const Pieces& pieces, MultifragmentationUInt J) const;

    MultifragmentationFloat LogSplitProbability(const NucleiData& x, const Pieces& pieces,
                                                MultifragmentationUInt J) const;

    MultifragmentationFloat LogMergeProbability(const Pieces& pieces, MultifragmentationUInt J) const;

    MultifragmentationFloat LogChoose(MultifragmentationInt n, MultifragmentationInt k) const;

    bool TryAccept(MoveType type, MultifragmentationFloat logProposalRatio);

    NucleiData NucleiAt(MultifragmentationUInt index) const;

    void Add(const NucleiData& nuclei);

    void Replace(MultifragmentationUInt index, const NucleiData& nuclei);

    void Insert(MultifragmentationUInt index, const NucleiData& nuclei);

    void Resync();

    PartitionWeightValue Weigh(const Channel& channel);

    MultifragmentationFloat InitialGuess() const;

    MultifragmentationFloat TransferProbability(MoveType type, const NucleiData& removed1,
                                                const NucleiData& removed2, const NucleiData& added1,
                                                const NucleiData& added2) const;

    MultifragmentationFloat Count(const NucleiData& nuclei) const;

    MultifragmentationUInt RandomIndex(MultifragmentationUInt size) const;

    ChainConfig config_;

    MultifragmentationFloat arityTotal_ = 0.;

    std::vector<MultifragmentationFloat> logFactorial_;

    FragmentCache cache_;
    Channel channel_;
    MultifragmentationFloat excitationEnergy_ = 0.;

    PartitionWeightValue current_;
    std::uint64_t acceptedSinceResync_ = 0;

    ChainStatistics statistics_;
  };

}

#endif
