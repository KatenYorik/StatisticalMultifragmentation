#include "StatisticalMultifragmentation/model/Fragment.h"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>

#include "G4IonTable.hh"
#include "G4NucleiProperties.hh"
#include "G4ParticleTable.hh"
#include "G4PhysicalConstants.hh"
#include "G4Pow.hh"

#include "StatisticalMultifragmentation/model/Parameters.h"

using namespace smm;

Fragment::Fragment(AtomicMass atomicMass, ChargeNumber chargeNumber)
  : atomicMass_(atomicMass)
  , chargeNumber_(chargeNumber)
{
  const MultifragmentationInt A = MultifragmentationInt(atomicMass_);
  const MultifragmentationInt Z = MultifragmentationInt(chargeNumber_);

  if (A < 1 || Z > A)
  {
    throw std::invalid_argument("smm::Fragment: unphysical (A, Z) = (" + std::to_string(A) + ", "
                                + std::to_string(Z) + ")");
  }

  groundStateMass_ = G4ParticleTable::GetParticleTable()->GetIonTable()->GetIonMass(Z, A);
  a23_ = G4Pow::GetInstance()->Z23(A);

  knownNuclide_ = A == 1 || (Z > 0 && Z < A);

  inMassTable_ = G4NucleiProperties::IsInStableTable(A, Z);

  massExcess_ = (parameters.GetMassScheme() == MassScheme::Droplet) ? GetDropletMassExcess()
                                                                    : GetTableMassExcess();

  invLevelDensity_ = parameters.GetInvLevelDensity(atomicMass_);
  surfaceEnergy0_ = parameters.GetBeta0() * a23_;
  if (Z >= 1)
  {
    coulombEnergy_ = parameters.GetCoulombChannel() * MultifragmentationFloat(Z)
                     * MultifragmentationFloat(Z) / G4Pow::GetInstance()->Z13(A);
  }

  terms_.constant = massExcess_ - coulombEnergy_;
  if (A >= 4) { terms_.bulk = MultifragmentationFloat(A) / invLevelDensity_; }
  if (A > 4)
  {
    terms_.surface = a23_;
    terms_.surfaceZero = surfaceEnergy0_;
  }
}

MultifragmentationUInt Fragment::GetSpinDegeneracy() const
{
  if (atomicMass_ > AtomicMass(4)) { return 1; }

  const MultifragmentationUInt A = MultifragmentationUInt(atomicMass_);
  const MultifragmentationUInt Z = MultifragmentationUInt(chargeNumber_);
  if (A == 1) { return 2; }
  if (A == 2) { return Z == 1 ? 3 : 0; }
  if (A == 3) { return (Z == 1 || Z == 2) ? 2 : 0; }
  return Z == 2 ? 1 : 0;
}

MultifragmentationFloat Fragment::GetMinSeparationEnergy() const
{
  constexpr MultifragmentationInt kMaxMassForAlpha = 16;

  const MultifragmentationInt A = MultifragmentationInt(atomicMass_);
  const MultifragmentationInt Z = MultifragmentationInt(chargeNumber_);
  const auto* ionTable = G4ParticleTable::GetParticleTable()->GetIonTable();

  const MultifragmentationFloat neutronMass = ionTable->GetIonMass(0, 1);
  const MultifragmentationFloat protonMass = ionTable->GetIonMass(1, 1);

  MultifragmentationFloat minimum = std::numeric_limits<MultifragmentationFloat>::infinity();
  const auto consider = [&](MultifragmentationInt daughterA, MultifragmentationInt daughterZ,
                            MultifragmentationFloat emittedMass) {
    if (daughterA < 1 || daughterZ < 0 || daughterZ > daughterA) { return; }
    if (daughterA > 1 && (daughterZ == 0 || daughterZ == daughterA)) { return; }
    minimum = std::min(minimum, ionTable->GetIonMass(daughterZ, daughterA) + emittedMass - groundStateMass_);
  };

  consider(A - 1, Z, neutronMass);
  consider(A - 1, Z - 1, protonMass);
  consider(A - 2, Z, 2. * neutronMass);
  consider(A - 2, Z - 2, 2. * protonMass);
  if (A > 4 && A <= kMaxMassForAlpha) { consider(A - 4, Z - 2, ionTable->GetIonMass(2, 4)); }
  return minimum;
}

MultifragmentationFloat Fragment::GetTableMassExcess() const
{
  return G4NucleiProperties::GetMassExcess(MultifragmentationInt(atomicMass_),
                                          MultifragmentationInt(chargeNumber_));
}

MultifragmentationFloat Fragment::GetDropletMassExcess() const
{
  if (atomicMass_ <= AtomicMass(4)) { return GetTableMassExcess(); }

  const MultifragmentationFloat A = MultifragmentationFloat(atomicMass_);
  const MultifragmentationFloat Z = MultifragmentationFloat(chargeNumber_);
  const MultifragmentationFloat a13 = G4Pow::GetInstance()->Z13(MultifragmentationInt(atomicMass_));

  const MultifragmentationFloat binding = parameters.GetE0() * A
                                          - parameters.GetBeta0() * a13 * a13
                                          - GetSymmetryEnergy()
                                          - 0.6 * CLHEP::elm_coupling * Z * Z
                                              / (parameters.Getr0() * a13);

  const MultifragmentationFloat nucleons =
    Z * (CLHEP::proton_mass_c2 + CLHEP::electron_mass_c2) + (A - Z) * CLHEP::neutron_mass_c2;

  return nucleons - binding - A * CLHEP::amu_c2;
}

MultifragmentationFloat Fragment::GetSymmetryEnergy() const
{
  const MultifragmentationFloat A = MultifragmentationFloat(atomicMass_);
  if (A < 1.0) { return 0.0; }
  const MultifragmentationFloat asymmetry = 1.0 - 2.0 * MultifragmentationFloat(chargeNumber_) / A;
  return parameters.GetGamma0() * asymmetry * asymmetry * A;
}

MultifragmentationFloat Fragment::GetBulkExcitation(const Temperature& temperature) const
{
  if (atomicMass_ < AtomicMass(4)) { return 0.0; }
  return MultifragmentationFloat(atomicMass_) * temperature.GetValueSqr() / invLevelDensity_;
}

MultifragmentationFloat Fragment::GetSurfaceEnergy(const Temperature& temperature) const
{
  if (atomicMass_ <= AtomicMass(4)) { return surfaceEnergy0_; }

  return a23_ * temperature.GetSurfaceEnergyPerA23();
}

MultifragmentationFloat Fragment::GetExcitationEnergy(const Temperature& temperature) const
{
  return GetBulkExcitation(temperature) + (GetSurfaceEnergy(temperature) - surfaceEnergy0_);
}

MultifragmentationFloat Fragment::GetHeatCapacity(const Temperature& temperature) const
{
  if (atomicMass_ < AtomicMass(4)) { return 0.0; }

  const MultifragmentationFloat bulk =
    2.0 * MultifragmentationFloat(atomicMass_) * temperature.GetValue() / invLevelDensity_;

  if (atomicMass_ == AtomicMass(4)) { return bulk; }

  return bulk + a23_ * temperature.GetSurfaceHeatCapacityPerA23();
}

MultifragmentationFloat Fragment::GetEntropy(const Temperature& temperature) const
{
  if (atomicMass_ < AtomicMass(4)) { return 0.0; }

  MultifragmentationFloat entropy =
    2.0 * temperature.GetValue() * MultifragmentationFloat(atomicMass_) / invLevelDensity_;

  if (atomicMass_ == AtomicMass(4)) { return entropy; }

  entropy += a23_ * temperature.GetSurfaceEntropyPerA23();
  return entropy;
}

MultifragmentationFloat Fragment::GetChannelEnergy(const Temperature& temperature) const
{
  return massExcess_ + GetExcitationEnergy(temperature) - coulombEnergy_;
}

MultifragmentationFloat Fragment::GetInvariantMass(const Temperature& temperature) const
{
  return groundStateMass_ + GetExcitationEnergy(temperature);
}
