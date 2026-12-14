#include "StatisticalMultifragmentation/channel/ChannelTemperatureSolver.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

#include "G4Exception.hh"

#include "StatisticalMultifragmentation/model/Parameters.h"
#include "StatisticalMultifragmentation/model/Temperature.h"

using namespace smm;

namespace {
  constexpr MultifragmentationFloat kTemperatureTolerance = 1e-12;
  constexpr MultifragmentationUInt kMaxTemperatureIterations = 100;

  constexpr MultifragmentationFloat kMaximumSearchWidth = 1e-7;

  const MultifragmentationFloat kInfinity = std::numeric_limits<MultifragmentationFloat>::infinity();

  std::atomic<bool> threeRootsWarned{false};
  std::atomic<bool> aboveCriticalWarned{false};

  void WarnOnce(std::atomic<bool>& issued, const char* code, const std::string& message) {
    if (issued.exchange(true)) { return; }
    G4Exception("smm::SolveChannelTemperature", code, JustWarning,
                (message + " Further warnings of this kind are suppressed.").c_str());
  }
}

ChannelTemperature smm::SolveChannelTemperature(const Channel& channel, MultifragmentationFloat excitationEnergy,
                                                MultifragmentationFloat initialGuess) {
  if (!std::isfinite(excitationEnergy)) {
    throw std::invalid_argument("smm::SolveChannelTemperature: excitation energy must be finite");
  }

  ChannelTemperature result;
  MultifragmentationFloat heatCapacity = 0.;

  const auto residual = [&](MultifragmentationFloat value) {
    const Temperature temperature(parameters, value);
    ++result.evaluations;
    heatCapacity = channel.GetHeatCapacity(temperature);
    return channel.GetEnergy(temperature) - excitationEnergy;
  };

  MultifragmentationFloat lower = 0.;
  MultifragmentationFloat upper = kInfinity;
  MultifragmentationFloat T = 0.;
  MultifragmentationFloat residualT = 0.;
  bool convex = true;
  const MultifragmentationFloat criticalTemp = parameters.GetCriticalTemp();

  if (!parameters.IsColdFragmentation()) {
    const MultifragmentationFloat criticalResidual = residual(criticalTemp);
    const MultifragmentationFloat criticalHeatCapacity = heatCapacity;
    convex = false;
    upper = criticalTemp;

    if (criticalResidual <= 0.) {
      MultifragmentationFloat left = 0.;
      MultifragmentationFloat right = std::nextafter(criticalTemp, 0.);
      bool found = residual(right) >= 0.;

      if (!found && heatCapacity < 0.) {
        while (right - left > kMaximumSearchWidth * criticalTemp) {
          const MultifragmentationFloat middle = 0.5 * (left + right);
          if (residual(middle) >= 0.) {
            right = middle;
            found = true;
            break;
          }
          (heatCapacity > 0. ? left : right) = middle;
        }
      }

      if (found) {
        upper = right;
        result.region = TemperatureRegion::ThreeRoots;
      } else {
        result.region = TemperatureRegion::AboveCritical;
        lower = criticalTemp;
        upper = kInfinity;
        T = criticalTemp;
        residualT = criticalResidual;
        heatCapacity = criticalHeatCapacity;
        convex = true;
      }
    }
  }

  if (result.region != TemperatureRegion::AboveCritical) {
    if (residual(0.) >= 0.) {
      result.status = ChannelStatus::ChannelClosed;
      return result;
    }
    T = std::max(lower, std::min(initialGuess, upper));
    residualT = residual(T);
  }

  const MultifragmentationFloat tolerance = kTemperatureTolerance * std::abs(excitationEnergy);
  MultifragmentationFloat previousResidual = kInfinity;
  for (MultifragmentationUInt iteration = 0;; ++iteration) {
    if (std::abs(residualT) <= tolerance) { break; }

    if (residualT < 0.) {
      lower = T;
    } else {
      upper = T;
    }
    if (!std::isinf(upper)
        && upper - lower <= 4. * std::numeric_limits<MultifragmentationFloat>::epsilon() * upper) {
      T = 0.5 * (lower + upper);
      break;
    }

    if (iteration == kMaxTemperatureIterations) {
      result.status = ChannelStatus::TemperatureNotFound;
      return result;
    }

    MultifragmentationFloat next = heatCapacity > 0. ? T - residualT / heatCapacity : lower;
    const bool newton = heatCapacity > 0. && next > lower && next < upper
                        && (convex || std::abs(residualT) <= 0.5 * previousResidual);
    if (!newton) {
      next = std::isinf(upper) ? 2. * T + 1. : 0.5 * (lower + upper);
    }

    previousResidual = std::abs(residualT);
    T = next;
    residualT = residual(T);
  }

  result.value = T;

  if (result.region == TemperatureRegion::ThreeRoots) {
    std::ostringstream message;
    message << "E* = " << excitationEnergy << " MeV lies between E*(Tc) and the maximum of E*(T)"
            << " below Tc = " << criticalTemp << " MeV: unstable region, E*(T) = E* may have three"
            << " roots; the smallest one, T = " << T << " MeV, is taken.";
    WarnOnce(threeRootsWarned, "smm_findt_01", message.str());
  } else if (result.region == TemperatureRegion::AboveCritical) {
    std::ostringstream message;
    message << "E* = " << excitationEnergy << " MeV exceeds the maximum of E*(T) below Tc = "
            << criticalTemp << " MeV: the only root T = " << T << " MeV is above the critical"
            << " temperature, where the model is unstable; the root is accepted.";
    WarnOnce(aboveCriticalWarned, "smm_findt_02", message.str());
  }
  return result;
}
