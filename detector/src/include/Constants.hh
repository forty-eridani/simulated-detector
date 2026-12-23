#pragma once

#include <cmath>
#include <numbers>

#include "units/angle.h"
#include "units/length.h"
#include "units/velocity.h"

using namespace units;
using namespace units::literals;

namespace Constants {
constexpr meters<double> kOpticalModuleRadius = 0.4_m;
constexpr meters<double> kOpticalModuleSpacing = 10.0_m;
constexpr radians<double> kAngularResolution =
    1.0_rad * std::numbers::pi / 6.0; // The portion of the circle each PMT gets
constexpr radians<double> kFOV = 1.0_rad * std::numbers::pi / 4.0;
const double kCosineThreshold = std::cos(
    kFOV.raw() / 2.0); // Used to compare against the product of the normalized
                       // dot products to see whether a vector is within the FOV
constexpr int kDetectorsPerAzimuth =
    (2.0 * std::numbers::pi * 1.0_rad) / kAngularResolution;
constexpr int kDetectorsPerElevation =
    ((std::numbers::pi / 2.0) * 1.0_rad) / kAngularResolution;
constexpr int kMaxPrintDetectorPositions = 16;
constexpr meters_per_second<double> kVacuumLightSpeed = 2.99792e8_mps;
constexpr meters_per_second<double> kWaterLightSpeed =
    kVacuumLightSpeed / 1.33; // Refractive index of water
constexpr seconds<double> kTickLength =
    1_ns; // Step length for calculating photon emission and stuff
constexpr auto kPhotonEmissionRate =
    10000 / 1.0_ns; // Can emit 10,000 photos per nanosecond
constexpr seconds<double> kMaxParticleSimulationTime =
    2_us; // The time in which a muon will be simulated starting from the origin
constexpr degrees<double> kCherenkovAngle = 43_deg;
const meters_per_second<double> kParallelComponent = kWaterLightSpeed * cos(kCherenkovAngle);
const meters_per_second<double> kPerpendicularComponent = kWaterLightSpeed * sin(kCherenkovAngle);
constexpr int kMuonPhotonAngleCount = 1000;
}; // namespace Constants
