#pragma once

#include <cmath>
#include <numbers>

namespace Constants {
constexpr double kOpticalModuleRadius = 0.2;
constexpr double kOpticalModuleSpacing = 1.0;
constexpr double kAngularResolution =
    std::numbers::pi / 6.0; // The portion of the circle each PMT gets
constexpr double kFOV = std::numbers::pi / 4.0;
const double kCosineThreshold = std::cos(
    kFOV / 2.0); // Used to compare against the product of the normalized dot
                 // products to see whether a vector is within the FOV
constexpr int kDetectorsPerAxis = std::numbers::pi / kAngularResolution;
}; // namespace Constants
