#ifndef MULTIFRAGMENTATION_FRAGMENT_H
#define MULTIFRAGMENTATION_FRAGMENT_H

#include <vector>

#include "StatisticalMultifragmentation/model/Temperature.h"
#include "StatisticalMultifragmentation/util/DataTypes.h"

namespace smm {

  struct FragmentTerms {
    MultifragmentationFloat constant = 0.;

    MultifragmentationFloat bulk = 0.;

    MultifragmentationFloat surface = 0.;

    MultifragmentationFloat surfaceZero = 0.;
  };

  class Fragment {
  public:

    Fragment() = default;

    Fragment(AtomicMass atomicMass, ChargeNumber chargeNumber);

    ~Fragment() = default;

    Fragment(const Fragment&) = default;
    Fragment(Fragment&&) = default;
    Fragment& operator=(const Fragment&) = default;
    Fragment& operator=(Fragment&&) = default;

    [[nodiscard]] AtomicMass GetAtomicMass() const { return atomicMass_; }

    [[nodiscard]] ChargeNumber GetChargeNumber() const { return chargeNumber_; }

    [[nodiscard]] bool IsKnownNuclide() const { return knownNuclide_; }

    [[nodiscard]] bool IsInMassTable() const { return inMassTable_; }

    [[nodiscard]] MultifragmentationFloat GetMinSeparationEnergy() const;

    [[nodiscard]] MultifragmentationUInt GetSpinDegeneracy() const;

    [[nodiscard]] MultifragmentationFloat GetGroundStateMass() const { return groundStateMass_; }

    [[nodiscard]] MultifragmentationFloat GetTableMassExcess() const;

    [[nodiscard]] MultifragmentationFloat GetDropletMassExcess() const;

    [[nodiscard]] MultifragmentationFloat GetMassExcess() const { return massExcess_; }

    [[nodiscard]] MultifragmentationFloat GetInvLevelDensity() const { return invLevelDensity_; }

    [[nodiscard]] MultifragmentationFloat GetCoulombEnergy() const { return coulombEnergy_; }

    [[nodiscard]] MultifragmentationFloat GetBulkExcitation(const Temperature& temperature) const;

    [[nodiscard]] MultifragmentationFloat GetSurfaceEnergy(const Temperature& temperature) const;

    [[nodiscard]] MultifragmentationFloat GetExcitationEnergy(const Temperature& temperature) const;

    [[nodiscard]] MultifragmentationFloat GetHeatCapacity(const Temperature& temperature) const;

    [[nodiscard]] MultifragmentationFloat GetEntropy(const Temperature& temperature) const;

    [[nodiscard]] MultifragmentationFloat GetChannelEnergy(const Temperature& temperature) const;

    [[nodiscard]] const FragmentTerms& GetTerms() const { return terms_; }

    [[nodiscard]] MultifragmentationFloat GetInvariantMass(const Temperature& temperature) const;

    [[nodiscard]] MultifragmentationFloat GetSymmetryEnergy() const;

  private:
    AtomicMass atomicMass_{0};
    ChargeNumber chargeNumber_{0};

    MultifragmentationFloat groundStateMass_{0.0};
    MultifragmentationFloat massExcess_{0.0};
    MultifragmentationFloat invLevelDensity_{0.0};
    MultifragmentationFloat coulombEnergy_{0.0};
    MultifragmentationFloat a23_{0.0};
    MultifragmentationFloat surfaceEnergy0_{0.0};
    FragmentTerms terms_;
    bool knownNuclide_{false};
    bool inMassTable_{false};

  };

  using FragmentVector = std::vector<Fragment>;
}

#endif
