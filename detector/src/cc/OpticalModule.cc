#include "OpticalModule.hh"

#include <algorithm>
#include <limits>
#include <vector>

#include "Constants.hh"

static inline int getIndex(size_t totalX, size_t totalY, size_t totalZ, int x,
                           int y, int z) {
  assert(x < totalX);
  assert(y < totalY);
  assert(z < totalZ);

  return x + y * totalX + z * totalX * totalY;
}

// Calculates the time where the particle passes closest to a detector
static inline double 
getDomApproach(ROOT::Math::XYZVector particleDirection,
               ROOT::Math::XYZPoint particleOrigin,
               ROOT::Math::XYZPoint detectorLocation) {
  return (particleDirection.X() * (detectorLocation.X() - particleOrigin.X()) +
          particleDirection.Y() * (detectorLocation.Y() - particleOrigin.Y()) +
          particleDirection.Z() * (detectorLocation.Z() - particleOrigin.Z())) /
         (std::pow(particleDirection.X(), 2.0) +
          std::pow(particleDirection.Y(), 2.0) +
          std::pow(particleDirection.Z(), 2.0));
}

static nanoseconds_t
getSphereIntersection(ROOT::Math::XYZVector particleDirection,
                      ROOT::Math::XYZPoint particleOrigin,
                      ROOT::Math::XYZPoint detectorLocation, double radius) {
  double a = particleDirection.Mag2();
  double b = ROOT::Math::XYZVector(2.0 * (particleOrigin - detectorLocation))
                 .Dot(particleDirection);
  double c = (particleOrigin - detectorLocation).Mag2() - std::pow(radius, 2.0);

  double discriminant = std::pow(b, 2.0) - 4.0 * a * c;

  if (discriminant < 0) {
    return (nanoseconds_t)-1.0;
  }

  double result1 = (-b + std::sqrt(discriminant)) / (2.0 * a);
  double result2 = (-b - std::sqrt(discriminant)) / (2.0 * a);

  if (result1 > 0.0 && result2 > 0.0) {
    return std::min(result1, result2);
  } else if (result1 > 0) {
    return result1;
  } else {
    return result2;
  }
}

static inline ROOT::Math::XYZVector getCenterVector(int pmtIndex,
                                                    OpticalModule module) {
  double azimuth =
      (pmtIndex % Constants::kDetectorsPerAxis) *
          Constants::kAngularResolution +
      Constants::kAngularResolution /
          2.0; // You have to add half of the angular resolution to offset from
               // the bottom left corner to the center of the pmt

  double elevation =
      (int)((double)pmtIndex / (double)Constants::kDetectorsPerAxis) +
      Constants::kAngularResolution / 2.0;

  ROOT::Math::Polar3DVector vec(Constants::kOpticalModuleRadius, azimuth,
                                elevation);

  return ROOT::Math::XYZVector(module.rotation * vec);
}

Detector::Detector(size_t detectorsX, size_t detectorsY, size_t detectorsZ)
    : m_detectorsX{detectorsX}, m_detectorsY{detectorsY},
      m_detectorsZ{detectorsZ} {
  for (int x = 0; x < m_detectorsX; x++) {
    for (int y = 0; y < m_detectorsY; y++) {
      for (int z = 0; z < m_detectorsZ; z++) {
        ROOT::Math::XYZPoint center(
            (double)x * Constants::kOpticalModuleSpacing +
                Constants::kOpticalModuleSpacing / 2.0,
            (double)y * Constants::kOpticalModuleSpacing +
                Constants::kOpticalModuleSpacing / 2.0,
            (double)z * Constants::kOpticalModuleSpacing +
                Constants::kOpticalModuleSpacing / 2.0);

        m_modules.push_back({.position = center,
                             .center = center,
                             .rotation = ROOT::Math::Rotation3D()});
      }
    }
  }

  std::cout << "Detector's Optical Module Positions:" << std::endl;
  int i = 0;
  for (auto &module : m_modules) {
    std::cout << "	Module " << i << " X: " << module.position.X()
              << ", Y: " << module.position.Y()
              << ", Z: " << module.position.Z() << std::endl;
    i++;
  }
}

OpticalModulePlane Detector::getPlane(Axis axis, int planeIndex) {
  std::vector<const OpticalModule *> modules;
  size_t height, width;

  switch (axis) {
  case Axis::Z: {
    modules.reserve(m_detectorsX * m_detectorsY);

    for (int i = 0; i < m_detectorsX * m_detectorsY; i++) {
      int index = getIndex(m_detectorsX, m_detectorsY, m_detectorsZ, i % 3,
                           i / m_detectorsX, planeIndex);
      modules.push_back(&m_modules[i]);
    }

    height = m_detectorsY;
    width = m_detectorsX;
    break;
  }
  case Axis::Y: {
    modules.reserve(m_detectorsX * m_detectorsZ);

    for (int i = 0; i < m_detectorsX * m_detectorsZ; i++) {
      int index = getIndex(m_detectorsX, m_detectorsY, m_detectorsZ,
                           i % m_detectorsX, planeIndex, i / m_detectorsX);
      modules.push_back(&m_modules[i]);
    }

    height = m_detectorsZ;
    width = m_detectorsX;
    break;
  }
  case Axis::X: {
    modules.reserve(m_detectorsY * m_detectorsZ);

    for (int i = 0; i < m_detectorsY * m_detectorsZ; i++) {
      int index = getIndex(m_detectorsX, m_detectorsY, m_detectorsZ, planeIndex,
                           i % m_detectorsY, i / m_detectorsY);
      modules.push_back(&m_modules[i]);
    }

    height = m_detectorsZ;
    width = m_detectorsY;
    break;
  }
  default: {
    std::cerr << "[Error] Did not recognize axis '" << (int)axis << "'."
              << std::endl;
    return {};
  }
  }

  return {
      .width = width,
      .height = height,
      .perpendicular = axis,
      .modules = modules,
  };
}

// Simply gets shortest distance to each detector over time, and chooses the one
// with the lowest time parameter that satisfies the hit condition
std::optional<Hit> Detector::GetHit(const Particle &particle) {
  std::vector<Hit> hits;
  int index = 0;
  for (OpticalModule &module : m_modules) {
    double approachTime =
        getDomApproach(particle.direction, particle.origin, module.position);

    std::cout << "Closest approach of particle to module " << index << " is at "
              << approachTime << "ns." << std::endl;

    if (approachTime < 0)
      continue;

    ROOT::Math::XYZPoint closestIntersection =
        approachTime * particle.direction + particle.origin;
    double distance = std::sqrt((closestIntersection - module.position).Mag2());

	std::cout << "Closest distance to center is " << distance << "m." << std::endl;
	std::cout << "Approach location " << closestIntersection << std::endl;

    if (distance < Constants::kOpticalModuleRadius) {
      nanoseconds_t travelTime = getSphereIntersection(
          particle.direction, particle.origin, module.position,
          Constants::kOpticalModuleRadius);

      ROOT::Math::XYZPoint domIntersection =
          travelTime * particle.direction + particle.origin;

      ROOT::Math::XYZVector sphereLocation =
          module.rotation.Inverse() * (domIntersection - module.center);

      int pmtIndex =
          (int)(sphereLocation.Phi() / Constants::kAngularResolution) +
          (int)(sphereLocation.Theta() / Constants::kAngularResolution) *
              Constants::kDetectorsPerAxis;

      ROOT::Math::XYZVector centerVector = getCenterVector(pmtIndex, module);

      if (centerVector.Dot(particle.direction) /
              (centerVector.R() * -particle.direction.R()) >=
          Constants::kCosineThreshold) {
        hits.push_back({
            .time = particle.originTime + travelTime,
            .tot_ns = 10,
            .opticalModulesIndex = index,
            .pmtIndex = pmtIndex,
        });
      }
    }

    index++;
  }

  if (hits.size() == 0)
    return std::nullopt;

  return *std::min_element(hits.begin(), hits.end(),
                           [](const Hit &left, const Hit &right) -> bool {
                             return left.time < right.time;
                           });
}
