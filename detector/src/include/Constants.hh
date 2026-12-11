#pragma once

#include <cmath>
#include <numbers>

#include "units/angle.h"
#include "units/length.h"

using namespace units;
using namespace units::literals;

namespace Constants {
constexpr meters<double> kOpticalModuleRadius = 0.4_m;
constexpr meters<double> kOpticalModuleSpacing = 1.0_m;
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
}; // namespace Constants
