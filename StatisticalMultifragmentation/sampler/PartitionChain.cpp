#include "StatisticalMultifragmentation/sampler/PartitionChain.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include <CLHEP/Random/RandFlat.h>

#include "G4Log.hh"
#include "G4Pow.hh"

#include "StatisticalMultifragmentation/model/Parameters.h"
#include "StatisticalMultifragmentation/model/Temperature.h"

using namespace smm;

namespace {
  constexpr MultifragmentationFloat kProbabilityTolerance = 1e-12;

  constexpr std::uint64_t kResyncEvery = 4096;

  struct Quantum {
    MultifragmentationInt atomicMass;
    MultifragmentationInt chargeNumber;
    MultifragmentationFloat probability;
  };

  MultifragmentationInt MassOf(const NucleiData& nuclei) {
    return MultifragmentationInt(nuclei.atomicMass);
  }

  MultifragmentationInt ChargeOf(const NucleiData& nuclei) {
    return MultifragmentationInt(nuclei.chargeNumber);
  }

  NucleiData MakeNuclei(MultifragmentationInt atomicMass, MultifragmentationInt chargeNumber) {
    return {AtomicMass(MultifragmentationUInt(atomicMass)), ChargeNumber(MultifragmentationUInt(chargeNumber))};
  }

  bool IsPhysical(MultifragmentationInt atomicMass, MultifragmentationInt chargeNumber) {
    return atomicMass >= 1 && chargeNumber >= 0 && chargeNumber <= atomicMass;
  }

  MultifragmentationInt SplitChargeCount(MultifragmentationInt a, MultifragmentationInt z,
                                         MultifragmentationInt k) {
    return std::min(k, z) - std::max(0, z - (a - k)) + 1;
  }

  std::int64_t SmallChoose(std::int64_t n, MultifragmentationUInt r) {
    if (n < std::int64_t(r)) { return 0; }
    std::int64_t c = 1;
    for (MultifragmentationUInt i = 0; i < r; ++i) {
      c = c * (n - std::int64_t(i)) / std::int64_t(i + 1);
    }
    return c;
  }

  std::int64_t ChargeVectorCount(MultifragmentationInt z, MultifragmentationUInt J,
                                 const MultifragmentationInt (&masses)[kMaxArity]) {
    std::int64_t total = 0;
    for (MultifragmentationUInt subset = 0; subset < (1u << J); ++subset) {
      std::int64_t rest = z;
      std::int64_t sign = 1;
      for (MultifragmentationUInt i = 0; i < J; ++i) {
        if ((subset >> i) & 1u) {
          rest -= masses[i] + 1;
          sign = -sign;
        }
      }
      if (rest >= 0) { total += sign * SmallChoose(rest + J - 1, J - 1); }
    }
    return total;
  }

  MultifragmentationInt DrawHypergeometric(MultifragmentationInt total, MultifragmentationInt protons,
                                           MultifragmentationInt draws,
                                           const std::vector<MultifragmentationFloat>& logFactorial) {
    const MultifragmentationInt low = std::max(0, draws - (total - protons));
    const MultifragmentationInt high = std::min(draws, protons);
    if (low == high) { return low; }
    const auto logChoose = [&](MultifragmentationInt n, MultifragmentationInt k) {
      return logFactorial[size_t(n)] - logFactorial[size_t(k)] - logFactorial[size_t(n - k)];
    };
    MultifragmentationFloat p =
      std::exp(logChoose(protons, low) + logChoose(total - protons, draws - low) - logChoose(total, draws));
    MultifragmentationFloat cumulative = p;
    const MultifragmentationFloat u = CLHEP::RandFlat::shoot();
    MultifragmentationInt x = low;
    while (u >= cumulative && x < high) {
      p *= MultifragmentationFloat(protons - x) * MultifragmentationFloat(draws - x)
           / (MultifragmentationFloat(x + 1) * MultifragmentationFloat(total - protons - draws + x + 1));
      ++x;
      cumulative += p;
    }
    return x;
  }

  struct SortGroups {
    NucleiData sort[kMaxArity]{};
    MultifragmentationUInt multiplicity[kMaxArity]{};
    MultifragmentationUInt count = 0;
  };

  SortGroups GroupSorts(const std::array<NucleiData, kMaxArity>& pieces, MultifragmentationUInt J) {
    std::array<NucleiData, kMaxArity> sorted = pieces;
    for (MultifragmentationUInt t = 1; t < J; ++t) {
      for (MultifragmentationUInt q = t; q > 0 && sorted[q] < sorted[q - 1]; --q) { std::swap(sorted[q], sorted[q - 1]); }
    }
    SortGroups groups;
    for (MultifragmentationUInt t = 0; t < J; ++t) {
      if (groups.count > 0 && groups.sort[groups.count - 1] == sorted[t]) {
        ++groups.multiplicity[groups.count - 1];
      } else {
        groups.sort[groups.count] = sorted[t];
        groups.multiplicity[groups.count] = 1;
        ++groups.count;
      }
    }
    return groups;
  }

  MultifragmentationUInt GetQuanta(MoveType type, const NucleiData& donor, Quantum (&quanta)[2]) {
    if (type == MoveType::Exchange) {
      quanta[0] = {0, 1, 1.};
      return 1;
    }
    const MultifragmentationInt a = MassOf(donor);
    const MultifragmentationInt z = ChargeOf(donor);
    MultifragmentationUInt count = 0;
    if (z > 0) { quanta[count++] = {1, 1, MultifragmentationFloat(z) / a}; }
    if (z < a) { quanta[count++] = {1, 0, MultifragmentationFloat(a - z) / a}; }
    return count;
  }

  MultifragmentationUInt TypeIndex(MoveType type) {
    return static_cast<MultifragmentationUInt>(type);
  }

  MultifragmentationUInt StatusIndex(ChannelStatus status) {
    return static_cast<MultifragmentationUInt>(status);
  }
}

PartitionChain::PartitionChain(AtomicMass atomicMass, ChargeNumber chargeNumber, const ChainConfig& config)
  : config_(config)
  , cache_(atomicMass, chargeNumber)
  , channel_(atomicMass, chargeNumber) {
  const MoveProbabilities& moves = config_.moves;
  if (!(moves.splitMerge > 0. && moves.shift >= 0. && moves.exchange >= 0.)
      || std::abs(2. * moves.splitMerge + moves.shift + moves.exchange - 1.) > kProbabilityTolerance) {
    throw std::invalid_argument(
      "smm::PartitionChain: move probabilities must satisfy 2*splitMerge + shift + exchange = 1,"
      " splitMerge > 0");
  }
  const auto& weights = config_.arityWeights;
  if (!(weights[0] > 0.) || !std::all_of(weights.begin(), weights.end(), [](MultifragmentationFloat w) {
        return w >= 0. && std::isfinite(w);
      })) {
    throw std::invalid_argument("smm::PartitionChain: arity weights must be finite, >= 0, with w_2 > 0");
  }
  if (std::any_of(weights.begin() + 1, weights.end(), [](MultifragmentationFloat w) { return w > 0.; })) {
    for (MultifragmentationFloat w : weights) { arityTotal_ += w; }
  }

  logFactorial_.assign(size_t(MultifragmentationUInt(atomicMass)) + 1, 0.);
  G4Pow* g4pow = G4Pow::GetInstance();
  for (size_t n = 2; n < logFactorial_.size(); ++n) {
    logFactorial_[n] = logFactorial_[n - 1] + g4pow->logZ(MultifragmentationInt(n));
  }
}

void PartitionChain::ResetStatistics() {
  statistics_ = ChainStatistics();
}

Partition PartitionChain::GetPartition() const {
  Partition partition;
  partition.reserve(GetMultiplicity());
  for (MultifragmentationUInt i = 0; i < GetMultiplicity(); ++i) {
    partition.push_back(NucleiAt(i));
  }
  return partition;
}

NucleiData PartitionChain::NucleiAt(MultifragmentationUInt index) const {
  const Fragment& fragment = channel_.GetFragment(index);
  return {fragment.GetAtomicMass(), fragment.GetChargeNumber()};
}

MultifragmentationFloat PartitionChain::Count(const NucleiData& nuclei) const {
  return MultifragmentationFloat(channel_.GetFragmentCount(nuclei.atomicMass, nuclei.chargeNumber));
}

MultifragmentationFloat PartitionChain::LogChoose(MultifragmentationInt n, MultifragmentationInt k) const {
  if (k < 0 || k > n) { return -std::numeric_limits<MultifragmentationFloat>::infinity(); }
  return logFactorial_[size_t(n)] - logFactorial_[size_t(k)] - logFactorial_[size_t(n - k)];
}

MultifragmentationUInt PartitionChain::RandomIndex(MultifragmentationUInt size) const {
  const auto index = MultifragmentationUInt(CLHEP::RandFlat::shootInt(long(size)));
  return std::min(index, size - 1);
}

MultifragmentationUInt PartitionChain::DrawArity() const {
  if (arityTotal_ <= 0.) { return 2; }
  MultifragmentationFloat u = CLHEP::RandFlat::shoot() * arityTotal_;
  MultifragmentationUInt chosen = 2;
  for (MultifragmentationUInt J = 2; J <= kMaxArity; ++J) {
    const MultifragmentationFloat w = config_.arityWeights[J - 2];
    if (w <= 0.) { continue; }
    chosen = J;
    if (u < w) { break; }
    u -= w;
  }
  return chosen;
}

void PartitionChain::DrawDistinct(MultifragmentationUInt size, MultifragmentationUInt J,
                                  MultifragmentationUInt (&drawn)[kMaxArity],
                                  MultifragmentationUInt (&sorted)[kMaxArity]) const {
  if (J == 2) {
    const MultifragmentationUInt i = RandomIndex(size);
    MultifragmentationUInt j = RandomIndex(size - 1);
    if (j >= i) { ++j; }
    drawn[0] = i;
    drawn[1] = j;
    sorted[0] = std::min(i, j);
    sorted[1] = std::max(i, j);
    return;
  }
  for (MultifragmentationUInt t = 0; t < J; ++t) {
    MultifragmentationUInt r = RandomIndex(size - t);
    MultifragmentationUInt position = 0;
    for (; position < t && sorted[position] <= r; ++position) { ++r; }
    for (MultifragmentationUInt q = t; q > position; --q) { sorted[q] = sorted[q - 1]; }
    sorted[position] = r;
    drawn[t] = r;
  }
}

void PartitionChain::DrawCharges(MultifragmentationInt z, MultifragmentationUInt J,
                                 const MultifragmentationInt (&masses)[kMaxArity],
                                 MultifragmentationInt (&charges)[kMaxArity]) const {
  if (config_.splitCharge == SplitChargeLaw::Uniform && J == 2) {
    const MultifragmentationInt a = masses[0] + masses[1];
    const MultifragmentationInt k = masses[0];
    charges[0] = std::max(0, z - (a - k))
                 + MultifragmentationInt(RandomIndex(MultifragmentationUInt(SplitChargeCount(a, z, k))));
    charges[1] = z - charges[0];
    return;
  }

  MultifragmentationUInt last = 0;
  for (MultifragmentationUInt t = 1; t < J; ++t) {
    if (masses[t] > masses[last]) { last = t; }
  }

  if (config_.splitCharge == SplitChargeLaw::Uniform) {
    while (true) {
      MultifragmentationInt rest = z;
      for (MultifragmentationUInt t = 0; t < J; ++t) {
        if (t == last) { continue; }
        charges[t] = MultifragmentationInt(RandomIndex(MultifragmentationUInt(std::min(masses[t], z) + 1)));
        rest -= charges[t];
      }
      if (rest >= 0 && rest <= masses[last]) {
        charges[last] = rest;
        return;
      }
    }
  }

  MultifragmentationInt restA = 0;
  for (MultifragmentationUInt t = 0; t < J; ++t) { restA += masses[t]; }
  MultifragmentationInt restZ = z;
  for (MultifragmentationUInt t = 0; t < J; ++t) {
    if (t == last) { continue; }
    charges[t] = DrawHypergeometric(restA, restZ, masses[t], logFactorial_);
    restA -= masses[t];
    restZ -= charges[t];
  }
  charges[last] = restZ;
}

MultifragmentationFloat PartitionChain::LogChargeProbability(const Pieces& pieces, MultifragmentationUInt J) const {
  if (J == 2) {
    const MultifragmentationInt k0 = MassOf(pieces[0]);
    const MultifragmentationInt k1 = MassOf(pieces[1]);
    const MultifragmentationInt z0 = ChargeOf(pieces[0]);
    const MultifragmentationInt z1 = ChargeOf(pieces[1]);
    if (config_.splitCharge == SplitChargeLaw::Uniform) {
      return -G4Log(MultifragmentationFloat(SplitChargeCount(k0 + k1, z0 + z1, k0)));
    }
    MultifragmentationFloat logP = -LogChoose(k0 + k1, z0 + z1);
    logP += LogChoose(k0, z0);
    logP += LogChoose(k1, z1);
    return logP;
  }
  MultifragmentationInt masses[kMaxArity]{};
  MultifragmentationInt a = 0;
  MultifragmentationInt z = 0;
  for (MultifragmentationUInt t = 0; t < J; ++t) {
    masses[t] = MassOf(pieces[t]);
    a += masses[t];
    z += ChargeOf(pieces[t]);
  }
  if (config_.splitCharge == SplitChargeLaw::Uniform) {
    const MultifragmentationFloat count = J == 2 ? MultifragmentationFloat(SplitChargeCount(a, z, masses[0]))
                                                 : MultifragmentationFloat(ChargeVectorCount(z, J, masses));
    return -G4Log(count);
  }
  MultifragmentationFloat logP = -LogChoose(a, z);
  for (MultifragmentationUInt t = 0; t < J; ++t) { logP += LogChoose(masses[t], ChargeOf(pieces[t])); }
  return logP;
}

MultifragmentationFloat PartitionChain::LogSplitProbability(const NucleiData& x, const Pieces& pieces,
                                                            MultifragmentationUInt J) const {
  if (J == 2) {
    const MultifragmentationFloat logOrderings = pieces[0] == pieces[1]
                                                   ? logFactorial_[2] - logFactorial_[2]
                                                   : logFactorial_[2] - logFactorial_[1] - logFactorial_[1];
    return G4Log(Count(x) / MultifragmentationFloat(GetMultiplicity())) + logOrderings
           + LogChargeProbability(pieces, 2) - LogChoose(MassOf(x) - 1, 1);
  }
  const SortGroups groups = GroupSorts(pieces, J);
  MultifragmentationFloat logOrderings = logFactorial_[J];
  for (MultifragmentationUInt v = 0; v < groups.count; ++v) { logOrderings -= logFactorial_[groups.multiplicity[v]]; }
  return G4Log(Count(x) / MultifragmentationFloat(GetMultiplicity())) + logOrderings
         + LogChargeProbability(pieces, J) - LogChoose(MassOf(x) - 1, MultifragmentationInt(J) - 1);
}

MultifragmentationFloat PartitionChain::LogMergeProbability(const Pieces& pieces, MultifragmentationUInt J) const {
  if (J == 2) {
    MultifragmentationFloat logSets = -LogChoose(MultifragmentationInt(GetMultiplicity()), 2);
    if (pieces[0] == pieces[1]) {
      logSets += LogChoose(MultifragmentationInt(Count(pieces[0])), 2);
      return logSets;
    }
    const bool swapped = pieces[1] < pieces[0];
    logSets += LogChoose(MultifragmentationInt(Count(pieces[swapped ? 1 : 0])), 1);
    logSets += LogChoose(MultifragmentationInt(Count(pieces[swapped ? 0 : 1])), 1);
    return logSets;
  }
  const SortGroups groups = GroupSorts(pieces, J);
  MultifragmentationFloat logSets = -LogChoose(MultifragmentationInt(GetMultiplicity()), MultifragmentationInt(J));
  for (MultifragmentationUInt v = 0; v < groups.count; ++v) {
    logSets += LogChoose(MultifragmentationInt(Count(groups.sort[v])), MultifragmentationInt(groups.multiplicity[v]));
  }
  return logSets;
}

MultifragmentationFloat PartitionChain::InitialGuess() const {
  if (current_.temperature.value > 0.) { return current_.temperature.value; }
  return std::sqrt(8. * std::max(excitationEnergy_, 0.) / MultifragmentationFloat(cache_.GetAtomicMass()));
}

PartitionWeightValue PartitionChain::Weigh(const Channel& channel) {
  const PartitionWeightValue value = EvaluateWeight(channel, excitationEnergy_, InitialGuess());
  ++statistics_.weightEvaluations;
  statistics_.temperatureEvaluations += value.temperature.evaluations;
  if (value.status != ChannelStatus::Ok) { ++statistics_.zeroWeight[StatusIndex(value.status)]; }
  return value;
}

void PartitionChain::Add(const NucleiData& nuclei) {
  channel_.AddFragment(cache_.GetFragment(nuclei));
}

void PartitionChain::Replace(MultifragmentationUInt index, const NucleiData& nuclei) {
  Add(nuclei);
  channel_.RemoveFragment(index);
}

void PartitionChain::Insert(MultifragmentationUInt index, const NucleiData& nuclei) {
  if (index < GetMultiplicity()) {
    Add(NucleiAt(index));
    Replace(index, nuclei);
  } else {
    Add(nuclei);
  }
}

bool PartitionChain::SetState(const Partition& partition) {
  if (config_.maxMultiplicity > 0 && partition.size() > config_.maxMultiplicity) { return false; }
  Channel proposed = cache_.MakeChannel(partition);
  const PartitionWeightValue value = Weigh(proposed);
  if (value.status != ChannelStatus::Ok) { return false; }

  channel_ = std::move(proposed);
  current_ = value;
  acceptedSinceResync_ = 0;
  return true;
}

void PartitionChain::Resync() {
  channel_ = Channel(cache_.GetAtomicMass(), cache_.GetChargeNumber(), channel_.GetFragments());
  const PartitionWeightValue value = EvaluateWeight(channel_, excitationEnergy_, InitialGuess());
  if (value.status == ChannelStatus::Ok) { current_ = value; }
  acceptedSinceResync_ = 0;
}

bool PartitionChain::Reset(MultifragmentationFloat excitationEnergy) {
  excitationEnergy_ = excitationEnergy;
  current_ = PartitionWeightValue();
  while (GetMultiplicity() > 0) {
    channel_.RemoveFragment(GetMultiplicity() - 1);
  }

  const MultifragmentationInt A0 = MultifragmentationInt(cache_.GetAtomicMass());
  const MultifragmentationInt Z0 = MultifragmentationInt(cache_.GetChargeNumber());
  bool started = SetState({MakeNuclei(A0, Z0)});

  for (MultifragmentationInt k = 1; !started && 2 * k <= A0; ++k) {
    for (MultifragmentationInt z = std::max(0, Z0 - (A0 - k)); !started && z <= std::min(k, Z0); ++z) {
      started = SetState({MakeNuclei(A0 - k, Z0 - z), MakeNuclei(k, z)});
    }
  }

  ResetStatistics();
  return started;
}

bool PartitionChain::Step() {
  if (GetMultiplicity() == 0) {
    throw std::logic_error("smm::PartitionChain: Step() without a successful Reset()");
  }
  const MultifragmentationFloat u = CLHEP::RandFlat::shoot();
  const MoveProbabilities& moves = config_.moves;
  if (u < moves.splitMerge) { return TrySplit(); }
  if (u < 2. * moves.splitMerge) { return TryMerge(); }
  if (u < 2. * moves.splitMerge + moves.shift) { return TryTransfer(MoveType::Shift); }
  return TryTransfer(MoveType::Exchange);
}

ChannelStatus PartitionChain::GetParticles(ParticleVector& products) {
  return channel_.GetParticles(Temperature(parameters, current_.temperature.value), products);
}

bool PartitionChain::TryAccept(MoveType type, MultifragmentationFloat logProposalRatio) {
  const PartitionWeightValue value = Weigh(channel_);
  if (value.status != ChannelStatus::Ok) { return false; }

  const MultifragmentationFloat logAlpha = value.logWeight - current_.logWeight + logProposalRatio;
  if (std::isnan(logAlpha)) { return false; }
  if (logAlpha < 0. && !(G4Log(CLHEP::RandFlat::shoot()) < logAlpha)) { return false; }

  current_ = value;
  ++statistics_.accepted[TypeIndex(type)];
  ++acceptedSinceResync_;
  return true;
}

bool PartitionChain::TrySplit() {
  ++statistics_.proposed[TypeIndex(MoveType::Split)];
  const MultifragmentationUInt J = DrawArity();
  ++statistics_.splitProposed[J - 2];
  const MultifragmentationUInt M = GetMultiplicity();
  if (config_.maxMultiplicity > 0 && M + J - 1 > config_.maxMultiplicity) { return false; }

  const MultifragmentationUInt i = RandomIndex(M);
  const NucleiData x = NucleiAt(i);
  const MultifragmentationInt a = MassOf(x);
  if (a < MultifragmentationInt(J)) { return false; }

  MultifragmentationUInt drawn[kMaxArity]{};
  MultifragmentationUInt cuts[kMaxArity]{};
  DrawDistinct(MultifragmentationUInt(a - 1), J - 1, drawn, cuts);
  MultifragmentationInt masses[kMaxArity]{};
  MultifragmentationInt previous = 0;
  for (MultifragmentationUInt t = 0; t + 1 < J; ++t) {
    masses[t] = MultifragmentationInt(cuts[t]) + 1 - previous;
    previous = MultifragmentationInt(cuts[t]) + 1;
  }
  masses[J - 1] = a - previous;
  MultifragmentationInt charges[kMaxArity]{};
  DrawCharges(ChargeOf(x), J, masses, charges);
  Pieces pieces{};
  for (MultifragmentationUInt t = 0; t < J; ++t) { pieces[t] = MakeNuclei(masses[t], charges[t]); }

  const MultifragmentationFloat logForward = LogSplitProbability(x, pieces, J);

  Replace(i, pieces[0]);
  for (MultifragmentationUInt t = 1; t < J; ++t) { Add(pieces[t]); }

  const MultifragmentationFloat logBackward = LogMergeProbability(pieces, J);
  if (TryAccept(MoveType::Split, logBackward - logForward)) {
    ++statistics_.splitAccepted[J - 2];
    if (acceptedSinceResync_ >= kResyncEvery) { Resync(); }
    return true;
  }

  for (MultifragmentationUInt t = J - 1; t >= 1; --t) {
    channel_.RemoveFragment(M + t - 1);
  }
  Replace(i, x);
  return false;
}

bool PartitionChain::TryMerge() {
  ++statistics_.proposed[TypeIndex(MoveType::Merge)];
  const MultifragmentationUInt J = DrawArity();
  ++statistics_.mergeProposed[J - 2];
  const MultifragmentationUInt M = GetMultiplicity();
  if (M < J) { return false; }

  MultifragmentationUInt drawn[kMaxArity]{};
  MultifragmentationUInt sorted[kMaxArity]{};
  DrawDistinct(M, J, drawn, sorted);
  Pieces pieces{};
  Pieces removed{};
  MultifragmentationInt aw = 0;
  MultifragmentationInt zw = 0;
  for (MultifragmentationUInt t = 0; t < J; ++t) {
    pieces[t] = NucleiAt(drawn[t]);
    removed[t] = NucleiAt(sorted[t]);
    aw += MassOf(pieces[t]);
    zw += ChargeOf(pieces[t]);
  }
  const NucleiData w = MakeNuclei(aw, zw);
  const MultifragmentationFloat logForward = LogMergeProbability(pieces, J);

  Replace(sorted[0], w);
  for (MultifragmentationUInt t = J - 1; t >= 1; --t) { channel_.RemoveFragment(sorted[t]); }

  const MultifragmentationFloat logBackward = LogSplitProbability(w, pieces, J);
  if (TryAccept(MoveType::Merge, logBackward - logForward)) {
    ++statistics_.mergeAccepted[J - 2];
    if (acceptedSinceResync_ >= kResyncEvery) { Resync(); }
    return true;
  }

  for (MultifragmentationUInt t = 1; t < J; ++t) { Insert(sorted[t], removed[t]); }
  Replace(sorted[0], removed[0]);
  return false;
}

bool PartitionChain::TryTransfer(MoveType type) {
  ++statistics_.proposed[TypeIndex(type)];
  const MultifragmentationUInt M = GetMultiplicity();
  if (M < 2) { return false; }

  const MultifragmentationUInt i = RandomIndex(M);
  MultifragmentationUInt j = RandomIndex(M - 1);
  if (j >= i) { ++j; }
  const NucleiData donor = NucleiAt(i);
  const NucleiData acceptor = NucleiAt(j);

  Quantum quanta[2]{};
  const MultifragmentationUInt quantumCount = GetQuanta(type, donor, quanta);
  MultifragmentationUInt chosen = 0;
  if (quantumCount == 2 && CLHEP::RandFlat::shoot() >= quanta[0].probability) { chosen = 1; }
  const Quantum& quantum = quanta[chosen];

  const MultifragmentationInt donorA = MassOf(donor) - quantum.atomicMass;
  const MultifragmentationInt donorZ = ChargeOf(donor) - quantum.chargeNumber;
  const MultifragmentationInt acceptorA = MassOf(acceptor) + quantum.atomicMass;
  const MultifragmentationInt acceptorZ = ChargeOf(acceptor) + quantum.chargeNumber;
  if (!IsPhysical(donorA, donorZ) || !IsPhysical(acceptorA, acceptorZ)) { return false; }
  const NucleiData donorAfter = MakeNuclei(donorA, donorZ);
  const NucleiData acceptorAfter = MakeNuclei(acceptorA, acceptorZ);

  if (donorAfter == acceptor) {
    ++statistics_.accepted[TypeIndex(type)];
    return false;
  }

  const MultifragmentationFloat forward = TransferProbability(type, donor, acceptor, donorAfter, acceptorAfter);

  Replace(i, donorAfter);
  Replace(j, acceptorAfter);

  const MultifragmentationFloat backward = TransferProbability(type, donorAfter, acceptorAfter, donor, acceptor);
  if (TryAccept(type, G4Log(backward / forward))) {
    if (acceptedSinceResync_ >= kResyncEvery) { Resync(); }
    return true;
  }

  Replace(j, acceptor);
  Replace(i, donor);
  return false;
}

MultifragmentationFloat PartitionChain::TransferProbability(MoveType type, const NucleiData& removed1,
                                                            const NucleiData& removed2,
                                                            const NucleiData& added1,
                                                            const NucleiData& added2) const {
  MultifragmentationFloat total = 0.;
  const auto addRealizations = [&](const NucleiData& donor, const NucleiData& acceptor) {
    const MultifragmentationFloat orderedPairs =
      donor == acceptor ? Count(donor) * (Count(donor) - 1.) : Count(donor) * Count(acceptor);
    Quantum quanta[2]{};
    const MultifragmentationUInt quantumCount = GetQuanta(type, donor, quanta);
    for (MultifragmentationUInt q = 0; q < quantumCount; ++q) {
      const MultifragmentationInt donorA = MassOf(donor) - quanta[q].atomicMass;
      const MultifragmentationInt donorZ = ChargeOf(donor) - quanta[q].chargeNumber;
      const MultifragmentationInt acceptorA = MassOf(acceptor) + quanta[q].atomicMass;
      const MultifragmentationInt acceptorZ = ChargeOf(acceptor) + quanta[q].chargeNumber;
      if (!IsPhysical(donorA, donorZ) || !IsPhysical(acceptorA, acceptorZ)) { continue; }
      const NucleiData donorAfter = MakeNuclei(donorA, donorZ);
      const NucleiData acceptorAfter = MakeNuclei(acceptorA, acceptorZ);
      if ((donorAfter == added1 && acceptorAfter == added2) || (donorAfter == added2 && acceptorAfter == added1)) {
        total += orderedPairs * quanta[q].probability;
      }
    }
  };
  addRealizations(removed1, removed2);
  if (removed1 != removed2) { addRealizations(removed2, removed1); }

  const MultifragmentationFloat M = GetMultiplicity();
  return total / (M * (M - 1.));
}
