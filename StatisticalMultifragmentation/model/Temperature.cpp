#include <cmath>
#include <limits>
#include <stdexcept>

#include <CLHEP/Units/PhysicalConstants.h>

#include "StatisticalMultifragmentation/model/Temperature.h"

#include "StatisticalMultifragmentation/model/Parameters.h"

using namespace smm;

namespace {
  const MultifragmentationFloat kInfinity = std::numeric_limits<MultifragmentationFloat>::infinity();

  const MultifragmentationFloat kNucleonMass = 0.5 * (CLHEP::proton_mass_c2 + CLHEP::neutron_mass_c2);
}

Temperature::Temperature(const Parameters& parameters, MultifragmentationFloat temperature)
  : value_(temperature)
  , valueSqr_(temperature * temperature)
  , criticalTemp_(parameters.GetCriticalTemp())
  , coldFragmentation_(parameters.IsColdFragmentation()) {
  if (!(temperature >= 0.) || std::isinf(temperature)) {
    throw std::invalid_argument("smm::Temperature: temperature must be finite and non-negative");
  }

  const MultifragmentationFloat beta0 = parameters.GetBeta0();

  MultifragmentationFloat d2BetaDT2 = 0.;
  if (coldFragmentation_) {
    beta_ = beta0;
    dBetaDT_ = 0.;
  } else if (!IsAboveCritical()) {
    const MultifragmentationFloat criticalTempSqr = criticalTemp_ * criticalTemp_;
    const MultifragmentationFloat denominator = criticalTempSqr + valueSqr_;
    const MultifragmentationFloat ratio = (criticalTempSqr - valueSqr_) / denominator;
    const MultifragmentationFloat quarter = std::sqrt(std::sqrt(ratio));
    beta_ = beta0 * ratio * quarter;
    dBetaDT_ = -5. * beta0 * quarter * criticalTempSqr * value_ / (denominator * denominator);
    d2BetaDT2 = -5. * beta0 * quarter * criticalTempSqr
                * (3. * valueSqr_ * valueSqr_ - 5. * valueSqr_ * criticalTempSqr
                   + criticalTempSqr * criticalTempSqr)
                / (denominator * denominator * denominator * (criticalTempSqr - valueSqr_));
  }

  if (IsAboveCritical()) {
    surfaceEnergyPerA23_ = 0.;
    surfaceEntropyPerA23_ = 0.;
  } else if (coldFragmentation_) {
    surfaceEnergyPerA23_ = beta0;
    surfaceEntropyPerA23_ = 0.;
  } else if (parameters.GetSurfaceScheme() == SurfaceScheme::Exact) {
    surfaceEnergyPerA23_ = beta_ - value_ * dBetaDT_;
    surfaceEntropyPerA23_ = -dBetaDT_;
    surfaceHeatCapacityPerA23_ = -value_ * d2BetaDT2;
  } else {
    const MultifragmentationFloat criticalTempSqr = criticalTemp_ * criticalTemp_;
    surfaceEnergyPerA23_ = beta0 * (1. + 2.5 * valueSqr_ / criticalTempSqr);
    surfaceEntropyPerA23_ = 5. * beta0 * value_ / criticalTempSqr;
    surfaceHeatCapacityPerA23_ = 5. * beta0 * value_ / criticalTempSqr;
  }

  thermalWavelength_ = value_ > 0.
                         ? CLHEP::hbarc * std::sqrt(CLHEP::twopi / (kNucleonMass * value_))
                         : kInfinity;
}
