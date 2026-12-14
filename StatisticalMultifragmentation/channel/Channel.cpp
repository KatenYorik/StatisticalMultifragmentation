#include "StatisticalMultifragmentation/channel/Channel.h"

#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

#include <CLHEP/Random/RandFlat.h>
#include <CLHEP/Random/RandGauss.h>
#include <CLHEP/Units/PhysicalConstants.h>

#include "G4Log.hh"
#include "G4Pow.hh"

#include "StatisticalMultifragmentation/channel/ChannelTemperatureSolver.h"
#include "StatisticalMultifragmentation/model/Parameters.h"

using namespace smm;

namespace {
  constexpr MultifragmentationFloat kPlacementRadiusFactor = 2.;

  constexpr MultifragmentationUInt kMaxPlacementAttempts = 1000;

  constexpr MultifragmentationUInt kMaxLayoutRestarts = 100;

  constexpr MultifragmentationUInt kCoulombSteps = 101;

  MultifragmentationFloat CoulombTimeStep(MultifragmentationUInt step) {
    if (step <= 51) { return 2. * CLHEP::fermi; }
    if (step <= 76) { return 4. * CLHEP::fermi; }
    return 10. * CLHEP::fermi;
  }

  constexpr MultifragmentationUInt kMaxNewtonIterations = 50;

  Vector3 RandomDirection() {
    const MultifragmentationFloat cosTheta = 2. * CLHEP::RandFlat::shoot() - 1.;
    const MultifragmentationFloat sinTheta = std::sqrt((1. - cosTheta) * (1. + cosTheta));
    const MultifragmentationFloat phi = CLHEP::twopi * CLHEP::RandFlat::shoot();
    return {sinTheta * std::cos(phi), sinTheta * std::sin(phi), cosTheta};
  }

  Vector3 RandomGaussVector() {
    return {CLHEP::RandGauss::shoot(), CLHEP::RandGauss::shoot(), CLHEP::RandGauss::shoot()};
  }

  std::vector<const Fragment*> PointersTo(const FragmentVector& fragments) {
    std::vector<const Fragment*> pointers;
    pointers.reserve(fragments.size());
    for (const auto& fragment : fragments) {
      pointers.push_back(&fragment);
    }
    return pointers;
  }
}

Channel::Channel(AtomicMass atomicMass, ChargeNumber chargeNumber)
  : nucleus_(atomicMass, chargeNumber)
{
  coulombEnergy_ = nucleus_.GetCoulombEnergy();

  constant_ = -nucleus_.GetTerms().constant;

  const MultifragmentationUInt A0 = MultifragmentationUInt(atomicMass);
  fragmentCounts_.assign((A0 + 1) * (MultifragmentationUInt(chargeNumber) + 1), 0);

  logInteger_.assign(A0 + 2, 0.);
  G4Pow* g4pow = G4Pow::GetInstance();
  for (MultifragmentationUInt n = 1; n <= A0 + 1; ++n) {
    logInteger_[n] = g4pow->logZ(MultifragmentationInt(n));
  }
  logSourceMass_ = 1.5 * logInteger_[A0];

  logFreeVolume_.assign(A0 + 1, 0.);
  for (MultifragmentationUInt M = 2; M <= A0; ++M) {
    logFreeVolume_[M] = G4Log(parameters.GetFreeVolume(atomicMass, M));
  }
}

Channel::Channel(AtomicMass atomicMass, ChargeNumber chargeNumber, const std::vector<const Fragment*>& fragments)
  : Channel(atomicMass, chargeNumber)
{
  if (fragments.empty()) {
    throw std::invalid_argument("smm::Channel: empty partition");
  }

  MultifragmentationUInt sumA = 0;
  MultifragmentationUInt sumZ = 0;
  for (const Fragment* fragment : fragments) {
    sumA += MultifragmentationUInt(fragment->GetAtomicMass());
    sumZ += MultifragmentationUInt(fragment->GetChargeNumber());
  }
  if (sumA != MultifragmentationUInt(atomicMass) || sumZ != MultifragmentationUInt(chargeNumber)) {
    throw std::invalid_argument("smm::Channel: partition does not conserve A or Z: sum A = "
                                + std::to_string(sumA) + ", sum Z = " + std::to_string(sumZ));
  }

  fragments_.reserve(fragments.size());
  for (const Fragment* fragment : fragments) {
    AddFragment(*fragment);
  }
}

Channel::Channel(AtomicMass atomicMass, ChargeNumber chargeNumber, const FragmentVector& fragments)
  : Channel(atomicMass, chargeNumber, PointersTo(fragments))
{}

MultifragmentationUInt Channel::CountIndex(AtomicMass atomicMass, ChargeNumber chargeNumber) const {
  return MultifragmentationUInt(atomicMass) * (MultifragmentationUInt(nucleus_.GetChargeNumber()) + 1)
         + MultifragmentationUInt(chargeNumber);
}

bool Channel::FitsSource(AtomicMass atomicMass, ChargeNumber chargeNumber) const {
  return atomicMass <= nucleus_.GetAtomicMass() && chargeNumber <= nucleus_.GetChargeNumber();
}

void Channel::AddFragment(const Fragment& fragment) {
  const AtomicMass atomicMass = fragment.GetAtomicMass();
  const ChargeNumber chargeNumber = fragment.GetChargeNumber();
  if (!FitsSource(atomicMass, chargeNumber)) {
    throw std::invalid_argument("smm::Channel: fragment (A, Z) = ("
                                + std::to_string(MultifragmentationUInt(atomicMass)) + ", "
                                + std::to_string(MultifragmentationUInt(chargeNumber))
                                + ") is heavier than the source");
  }

  const FragmentTerms& terms = fragment.GetTerms();
  constant_ += terms.constant;
  bulk_ += terms.bulk;
  surface_ += terms.surface;
  surfaceZero_ += terms.surfaceZero;
  coulombEnergy_ -= fragment.GetCoulombEnergy();
  sumA_ += MultifragmentationUInt(atomicMass);
  sumZ_ += MultifragmentationUInt(chargeNumber);

  logMass_ += 1.5 * logInteger_[MultifragmentationUInt(atomicMass)];
  const MultifragmentationUInt degeneracy = fragment.GetSpinDegeneracy();
  if (degeneracy > 0) {
    logDegeneracy_ += logInteger_[degeneracy];
  } else {
    ++excludedFragments_;
  }
  if (!fragment.IsKnownNuclide()) { ++unknownNuclides_; }
  MultifragmentationUInt& count = fragmentCounts_[CountIndex(atomicMass, chargeNumber)];
  ++count;
  logFactorials_ += logInteger_[count];

  fragments_.push_back(&fragment);
}

void Channel::RemoveFragment(MultifragmentationUInt index) {
  if (index >= GetMultiplicity()) {
    throw std::out_of_range("smm::Channel::RemoveFragment: index " + std::to_string(index)
                            + " >= M = " + std::to_string(GetMultiplicity()));
  }

  const Fragment& fragment = *fragments_[index];
  const AtomicMass atomicMass = fragment.GetAtomicMass();
  const ChargeNumber chargeNumber = fragment.GetChargeNumber();
  const FragmentTerms& terms = fragment.GetTerms();
  constant_ -= terms.constant;
  bulk_ -= terms.bulk;
  surface_ -= terms.surface;
  surfaceZero_ -= terms.surfaceZero;
  coulombEnergy_ += fragment.GetCoulombEnergy();
  sumA_ -= MultifragmentationUInt(atomicMass);
  sumZ_ -= MultifragmentationUInt(chargeNumber);

  logMass_ -= 1.5 * logInteger_[MultifragmentationUInt(atomicMass)];
  const MultifragmentationUInt degeneracy = fragment.GetSpinDegeneracy();
  if (degeneracy > 0) {
    logDegeneracy_ -= logInteger_[degeneracy];
  } else {
    --excludedFragments_;
  }
  if (!fragment.IsKnownNuclide()) { --unknownNuclides_; }
  MultifragmentationUInt& count = fragmentCounts_[CountIndex(atomicMass, chargeNumber)];
  logFactorials_ -= logInteger_[count];
  --count;

  if (index + 1 < GetMultiplicity()) { fragments_[index] = fragments_.back(); }
  fragments_.pop_back();
}

const std::vector<const Fragment*>& Channel::GetFragments() const {
  return fragments_;
}

MultifragmentationUInt Channel::GetFragmentCount(AtomicMass atomicMass, ChargeNumber chargeNumber) const {
  return FitsSource(atomicMass, chargeNumber) ? fragmentCounts_[CountIndex(atomicMass, chargeNumber)] : 0;
}

ChannelStatus Channel::CheckFragments() const {
  if (excludedFragments_ > 0) { return ChannelStatus::ExcludedLightFragment; }

  if (unknownNuclides_ > 0) { return ChannelStatus::UnknownNuclide; }
  return ChannelStatus::Ok;
}

void Channel::RequireComplete(const char* method) const {
  if (sumA_ != MultifragmentationUInt(nucleus_.GetAtomicMass())
      || sumZ_ != MultifragmentationUInt(nucleus_.GetChargeNumber())) {
    throw std::logic_error(std::string("smm::Channel::") + method
                           + ": fragments do not conserve A or Z of the source: sum A = "
                           + std::to_string(sumA_) + ", sum Z = " + std::to_string(sumZ_));
  }
}

MultifragmentationFloat Channel::GetCoulombEnergy() const {
  return coulombEnergy_;
}

MultifragmentationFloat Channel::GetTranslationalEnergy(const Temperature& temperature) const {
  return GetTranslationalHeatCapacity() * temperature.GetValue();
}

ChannelTemperature Channel::FindTemperature(MultifragmentationFloat excitationEnergy,
                                            MultifragmentationFloat initialGuess) const {
  RequireComplete("FindTemperature");
  return SolveChannelTemperature(*this, excitationEnergy, initialGuess);
}

MultifragmentationFloat Channel::GetEntropy(const Temperature& temperature) const {
  const MultifragmentationFloat internal =
    2. * temperature.GetValue() * bulk_ + surface_ * temperature.GetSurfaceEntropyPerA23();
  return internal + logDegeneracy_ + GetTranslationalEntropy(temperature);
}

MultifragmentationFloat Channel::GetTranslationalEntropy(const Temperature& temperature) const {
  const MultifragmentationUInt multiplicity = GetMultiplicity();
  if (multiplicity <= 1) { return 0.; }
  const MultifragmentationFloat lambda = temperature.GetThermalWavelength();
  const MultifragmentationFloat entropy =
    logMass_ - logFactorials_ - logSourceMass_
    + MultifragmentationFloat(multiplicity - 1) * (logFreeVolume_[multiplicity] - 3. * G4Log(lambda) + 1.5);
  return parameters.LimitTranslationalEntropy(entropy);
}

const std::vector<Vector3>& Channel::GetPositions() const {
  return positions_;
}

const ChannelDiagnostics& Channel::GetDiagnostics() const {
  return diagnostics_;
}

void Channel::SetCoulombPropagation(bool enabled) {
  coulombPropagation_ = enabled;
}

ChannelStatus Channel::PrepareLayout() {
  const MultifragmentationUInt multiplicity = GetMultiplicity();
  G4Pow* g4pow = G4Pow::GetInstance();
  const MultifragmentationFloat r0 = parameters.Getr0();

  placementRadius_ = kPlacementRadiusFactor * r0 * g4pow->Z13(MultifragmentationInt(nucleus_.GetAtomicMass()));

  radii_.resize(multiplicity);
  charged_.clear();
  for (MultifragmentationUInt i = 0; i < multiplicity; ++i) {
    const Fragment& fragment = *fragments_[i];
    radii_[i] = r0 * g4pow->Z13(MultifragmentationInt(fragment.GetAtomicMass()));
    if (fragment.GetChargeNumber() > ChargeNumber(0)) { charged_.push_back(i); }
  }

  for (MultifragmentationUInt i = 0; i < multiplicity; ++i) {
    for (MultifragmentationUInt j = i + 1; j < multiplicity; ++j) {
      if (radii_[i] + radii_[j] > placementRadius_) { return ChannelStatus::InfeasibleGeometry; }
    }
  }
  return ChannelStatus::Ok;
}

ChannelStatus Channel::GetParticles(const Temperature& temperature, ParticleVector& products) {
  products.clear();
  diagnostics_ = ChannelDiagnostics();
  RequireComplete("GetParticles");

  const ChannelStatus fragmentsStatus = CheckFragments();
  if (fragmentsStatus != ChannelStatus::Ok) { return fragmentsStatus; }
  const ChannelStatus layoutStatus = PrepareLayout();
  if (layoutStatus != ChannelStatus::Ok) { return layoutStatus; }

  const MultifragmentationUInt multiplicity = GetMultiplicity();

  masses_.resize(multiplicity);
  MultifragmentationFloat sumMasses = 0.;
  for (MultifragmentationUInt i = 0; i < multiplicity; ++i) {
    masses_[i] = fragments_[i]->GetInvariantMass(temperature);
    sumMasses += masses_[i];
  }

  const MultifragmentationFloat kineticEnergy =
    nucleus_.GetGroundStateMass() + GetEnergy(temperature) - sumMasses;

  positions_.assign(multiplicity, Vector3());
  velocities_.assign(multiplicity, Vector3());

  if (multiplicity > 1) {
    if (kineticEnergy <= 0.) { return ChannelStatus::NoKineticEnergy; }

    const ChannelStatus placement = PlaceFragments();
    if (placement != ChannelStatus::Ok) { return placement; }

    SampleThermalVelocities(temperature);
    velocities_ = thermalVelocities_;
    if (coulombPropagation_) { PropagateCoulomb(); }
    ScaleCoulombImpulse();

    if (!ScaleToEnergy(kineticEnergy)) { return ChannelStatus::NoKineticEnergy; }
  }

  Vector3 totalMomentum;
  for (MultifragmentationUInt i = 0; i < multiplicity; ++i) {
    totalMomentum += masses_[i] * velocities_[i];
  }

  products.reserve(multiplicity);
  for (MultifragmentationUInt i = 0; i < multiplicity; ++i) {
    const Vector3 momentum = masses_[i] * velocities_[i] - (masses_[i] / sumMasses) * totalMomentum;
    const MultifragmentationFloat energy = std::sqrt(momentum.mag2() + masses_[i] * masses_[i]);
    products.emplace_back(fragments_[i]->GetAtomicMass(), fragments_[i]->GetChargeNumber(),
                          LorentzVector(momentum, energy));
  }
  return ChannelStatus::Ok;
}

ChannelStatus Channel::PlaceFragments() {
  const MultifragmentationUInt multiplicity = GetMultiplicity();

  for (MultifragmentationUInt restart = 0; restart < kMaxLayoutRestarts; ++restart) {
    diagnostics_.layoutRestarts = restart;
    bool placed = true;

    for (MultifragmentationUInt i = 0; i < multiplicity && placed; ++i) {
      const MultifragmentationFloat reach = placementRadius_ - radii_[i];
      placed = false;

      for (MultifragmentationUInt attempt = 0; attempt < kMaxPlacementAttempts && !placed; ++attempt) {
        positions_[i] = reach * std::cbrt(CLHEP::RandFlat::shoot()) * RandomDirection();

        placed = true;
        for (MultifragmentationUInt j = 0; j < i; ++j) {
          const MultifragmentationFloat minDistance = radii_[i] + radii_[j];
          if ((positions_[i] - positions_[j]).mag2() < minDistance * minDistance) {
            placed = false;
            break;
          }
        }
      }
    }

    if (placed) { return ChannelStatus::Ok; }
  }
  return ChannelStatus::PlacementFailed;
}

void Channel::SampleThermalVelocities(const Temperature& temperature) {
  const MultifragmentationUInt multiplicity = GetMultiplicity();
  thermalVelocities_.resize(multiplicity);

  Vector3 totalMomentum;
  MultifragmentationFloat totalMass = 0.;
  for (MultifragmentationUInt i = 0; i < multiplicity; ++i) {
    thermalVelocities_[i] = std::sqrt(temperature.GetValue() / masses_[i]) * RandomGaussVector();
    totalMomentum += masses_[i] * thermalVelocities_[i];
    totalMass += masses_[i];
  }

  const Vector3 centerOfMassVelocity = totalMomentum / totalMass;
  MultifragmentationFloat kineticEnergy = 0.;
  for (MultifragmentationUInt i = 0; i < multiplicity; ++i) {
    thermalVelocities_[i] -= centerOfMassVelocity;
    kineticEnergy += 0.5 * masses_[i] * thermalVelocities_[i].mag2();
  }

  if (kineticEnergy > 0.) {
    const MultifragmentationFloat scale = std::sqrt(GetTranslationalEnergy(temperature) / kineticEnergy);
    for (auto& velocity : thermalVelocities_) {
      velocity *= scale;
    }
  }
}

void Channel::CoulombAccelerations(const std::vector<Vector3>& positions,
                                   std::vector<Vector3>& accelerations) const {
  for (const MultifragmentationUInt i : charged_) {
    accelerations[i] = Vector3();
  }
  for (std::size_t a = 0; a < charged_.size(); ++a) {
    const MultifragmentationUInt i = charged_[a];
    const MultifragmentationFloat chargeI = MultifragmentationFloat(fragments_[i]->GetChargeNumber());
    for (std::size_t b = a + 1; b < charged_.size(); ++b) {
      const MultifragmentationUInt j = charged_[b];
      const MultifragmentationFloat chargeJ = MultifragmentationFloat(fragments_[j]->GetChargeNumber());
      const Vector3 separation = positions[i] - positions[j];
      const MultifragmentationFloat distance2 = separation.mag2();
      const Vector3 force =
        (CLHEP::elm_coupling * chargeI * chargeJ / (distance2 * std::sqrt(distance2))) * separation;
      accelerations[i] += force / masses_[i];
      accelerations[j] -= force / masses_[j];
    }
  }
}

MultifragmentationFloat Channel::CoulombPotential(const std::vector<Vector3>& positions) const {
  MultifragmentationFloat potential = 0.;
  for (std::size_t a = 0; a < charged_.size(); ++a) {
    const MultifragmentationUInt i = charged_[a];
    for (std::size_t b = a + 1; b < charged_.size(); ++b) {
      const MultifragmentationUInt j = charged_[b];
      potential += CLHEP::elm_coupling * MultifragmentationFloat(fragments_[i]->GetChargeNumber())
                   * MultifragmentationFloat(fragments_[j]->GetChargeNumber())
                   / (positions[i] - positions[j]).mag();
    }
  }
  return potential;
}

void Channel::PropagateCoulomb() {
  if (charged_.size() < 2) { return; }

  std::vector<Vector3> positions = positions_;
  accelerations_.assign(GetMultiplicity(), Vector3());

  diagnostics_.initialPotential = CoulombPotential(positions);

  CoulombAccelerations(positions, accelerations_);
  for (MultifragmentationUInt step = 1; step <= kCoulombSteps; ++step) {
    const MultifragmentationFloat dt = CoulombTimeStep(step);
    for (const MultifragmentationUInt i : charged_) {
      velocities_[i] += (0.5 * dt) * accelerations_[i];
      positions[i] += dt * velocities_[i];
    }
    CoulombAccelerations(positions, accelerations_);
    for (const MultifragmentationUInt i : charged_) {
      velocities_[i] += (0.5 * dt) * accelerations_[i];
    }
  }

  diagnostics_.finalPotential = CoulombPotential(positions);
}

void Channel::ScaleCoulombImpulse() {
  MultifragmentationFloat quadratic = 0.;
  MultifragmentationFloat linear = 0.;
  for (const MultifragmentationUInt i : charged_) {
    const Vector3 impulse = velocities_[i] - thermalVelocities_[i];
    quadratic += 0.5 * masses_[i] * impulse.mag2();
    linear += masses_[i] * thermalVelocities_[i].dot(impulse);
  }

  const MultifragmentationFloat coulombEnergy = GetCoulombEnergy();
  if (quadratic <= 0. || coulombEnergy <= 0.) {
    velocities_ = thermalVelocities_;
    return;
  }

  const MultifragmentationFloat lambda =
    (-linear + std::sqrt(linear * linear + 4. * quadratic * coulombEnergy)) / (2. * quadratic);
  diagnostics_.coulombScale = lambda;

  for (const MultifragmentationUInt i : charged_) {
    velocities_[i] = thermalVelocities_[i] + lambda * (velocities_[i] - thermalVelocities_[i]);
  }
}

bool Channel::ScaleToEnergy(MultifragmentationFloat kineticEnergy) {
  MultifragmentationFloat sumMomentum2 = 0.;
  for (MultifragmentationUInt i = 0; i < GetMultiplicity(); ++i) {
    sumMomentum2 += (masses_[i] * velocities_[i]).mag2();
  }
  if (sumMomentum2 <= 0.) { return false; }

  MultifragmentationFloat xi = 1.;
  for (MultifragmentationUInt iteration = 0; iteration < kMaxNewtonIterations; ++iteration) {
    MultifragmentationFloat residual = -kineticEnergy;
    MultifragmentationFloat derivative = 0.;
    for (MultifragmentationUInt i = 0; i < GetMultiplicity(); ++i) {
      const MultifragmentationFloat momentum2 = xi * xi * (masses_[i] * velocities_[i]).mag2();
      const MultifragmentationFloat energy = std::sqrt(momentum2 + masses_[i] * masses_[i]);
      residual += momentum2 / (energy + masses_[i]);
      derivative += momentum2 / (xi * energy);
    }
    const MultifragmentationFloat step = residual / derivative;
    xi -= step;
    if (std::abs(step) < 1.e-14 * xi) { break; }
  }
  if (!(xi > 0.)) { return false; }

  diagnostics_.energyScale = xi;
  for (auto& velocity : velocities_) {
    velocity *= xi;
  }
  return true;
}
