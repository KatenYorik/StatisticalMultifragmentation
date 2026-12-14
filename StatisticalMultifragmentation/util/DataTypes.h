#ifndef MULTIFRAGMENTATION_UTILITIES_DATATYPES_H
#define MULTIFRAGMENTATION_UTILITIES_DATATYPES_H

#include <CLHEP/Vector/LorentzVector.h>

#include <memory>
#include <string>

namespace smm {
  using MultifragmentationInt = int32_t;

  using MultifragmentationUInt = uint32_t;

  using MultifragmentationFloat = double;

  using LorentzVector = CLHEP::HepLorentzVector;

  using Vector3 = CLHEP::Hep3Vector;

  using ParticleMomentum = Vector3;

  using MultifragmentationStr = std::string;

  class AtomicMass {
  public:
    using ValueType = MultifragmentationUInt;

    AtomicMass() = default;

    explicit constexpr AtomicMass(ValueType mass) : mass_(mass) {}

    AtomicMass(const AtomicMass& other) = default;

    AtomicMass(AtomicMass&& other) = default;

    AtomicMass& operator=(const AtomicMass& other) = default;

    AtomicMass& operator=(AtomicMass&& other) = default;

    constexpr operator MultifragmentationUInt() const { return mass_; }

    constexpr operator MultifragmentationInt() const { return mass_; }

    constexpr operator MultifragmentationFloat() const { return mass_; }

    bool operator<(const AtomicMass& other) const { return mass_ < other.mass_; }

    bool operator>(const AtomicMass& other) const { return mass_ > other.mass_; }

    bool operator<=(const AtomicMass& other) const { return mass_ <= other.mass_; }

    bool operator>=(const AtomicMass& other) const { return mass_ >= other.mass_; }

    bool operator==(const AtomicMass& other) const { return mass_ == other.mass_; }

    bool operator!=(const AtomicMass& other) const { return mass_ != other.mass_; }

   private:
    ValueType mass_;
  };

  class ChargeNumber {
  public:
    using ValueType = MultifragmentationUInt;

    ChargeNumber() = default;

    explicit constexpr ChargeNumber(ValueType charge) : charge_(charge) {}

    ChargeNumber(const ChargeNumber& other) = default;

    ChargeNumber(ChargeNumber&& other) = default;

    ChargeNumber& operator=(const ChargeNumber& other) = default;

    ChargeNumber& operator=(ChargeNumber&& other) = default;

    constexpr operator MultifragmentationUInt() const { return charge_; }

    constexpr operator MultifragmentationInt() const { return charge_; }

    constexpr operator MultifragmentationFloat() const { return charge_; }

    bool operator<(const ChargeNumber& other) const { return charge_ < other.charge_; }

    bool operator>(const ChargeNumber& other) const { return charge_ > other.charge_; }

    bool operator<=(const ChargeNumber& other) const { return charge_ <= other.charge_; }

    bool operator>=(const ChargeNumber& other) const { return charge_ >= other.charge_; }

    bool operator==(const ChargeNumber& other) const { return charge_ == other.charge_; }

    bool operator!=(const ChargeNumber& other) const { return charge_ != other.charge_; }

  private:
    ValueType charge_;
  };

  struct NucleiData {
    AtomicMass atomicMass;
    ChargeNumber chargeNumber;

    bool operator<(const NucleiData& other) const {
      return atomicMass < other.atomicMass
          || (atomicMass == other.atomicMass && chargeNumber < other.chargeNumber);
    }

    bool operator==(const NucleiData& other) const {
      return atomicMass == other.atomicMass && chargeNumber == other.chargeNumber;
    }

    bool operator!=(const NucleiData& other) const {
      return atomicMass != other.atomicMass || chargeNumber != other.chargeNumber;
    }
  };
}

#endif
