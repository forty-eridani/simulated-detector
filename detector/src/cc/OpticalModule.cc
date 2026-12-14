#include "OpticalModule.hh"

#include <algorithm>
#include <limits>
#include <vector>
#include <ctime>

#include "Math/GenVector/AxisAngle.h"
#include "Math/VectorUtil.h"

#include "units/area.h"
#include "units/length.h"
#include "units/volume.h"

#include "Constants.hh"

static inline int getIndex(size_t totalX, size_t totalY, size_t totalZ, int x,
                           int y, int z) {
  assert(x < totalX);
  assert(y < totalY);
  assert(z < totalZ);

  return x + y * totalX + z * totalX * totalY;
}

// Calculates the time where the particle passes closest to a detector
static inline double getDomApproach(ROOT::Math::XYZVector particleDirection,
                                    ROOT::Math::XYZPoint particleOrigin,
                                    ROOT::Math::XYZPoint detectorLocation) {
  return (particleDirection.X() * (detectorLocation.X() - particleOrigin.X()) +
          particleDirection.Y() * (detectorLocation.Y() - particleOrigin.Y()) +
          particleDirection.Z() * (detectorLocation.Z() - particleOrigin.Z())) /
         (std::pow(particleDirection.X(), 2.0) +
          std::pow(particleDirection.Y(), 2.0) +
          std::pow(particleDirection.Z(), 2.0));
}

static seconds<double>
getSphereIntersection(ROOT::Math::XYZVector particleDirection,
                      ROOT::Math::XYZPoint particleOrigin,
                      ROOT::Math::XYZPoint detectorLocation,
                      meters<double> radius) {
  auto a = particleDirection.Mag2() * pow<2>(1.0_mps);
  auto b = ROOT::Math::XYZVector((particleOrigin - detectorLocation) * 2.0)
               .Dot(particleDirection) *
           1.0_m * 1.0_mps;
  auto c =
      pow<2>((particleOrigin - detectorLocation).R() * 1.0_m) - pow<2>(radius);

  auto test = (particleOrigin - detectorLocation);

  auto discriminant = pow<2>(b) - 4.0 * a * c;

  if (discriminant.raw() < 0) {
    return -1.0_s;
  }

  seconds<double> result1 = (-b + sqrt(discriminant)) / (2.0 * a);
  seconds<double> result2 = (-b - sqrt(discriminant)) / (2.0 * a);

  if (result1.raw() > 0.0 && result2.raw() > 0.0) {
    return std::min(result1, result2);
  } else if (result1.raw() > 0) {
    return result1;
  } else {
    return result2;
  }
}

static inline int getPMTIndex(ROOT::Math::XYZPoint domIntersection,
                              OpticalModule module) {
  ROOT::Math::XYZVector domVector =
      module.rotation.Inverse() * (domIntersection - module.position);

  double azimuth = ROOT::Math::VectorUtil::Phi_0_2pi(domVector.Phi());
  double elevation = ROOT::Math::VectorUtil::Phi_0_2pi(domVector.Theta());

  int j = azimuth / Constants::kAngularResolution.raw();
  int i = elevation / Constants::kAngularResolution.raw();

  return i * Constants::kDetectorsPerAzimuth + j;
}

// Returns a unit vector vector perpendicular to the provided vector
static ROOT::Math::XYZVector
generatePerpendicular(ROOT::Math::XYZVector vector) {
  ROOT::Math::XYZVector unit = vector.Unit();

  if (unit.X() == 0) {
    return ROOT::Math::XYZVector(1.0, 0.0, 0.0);
  } else if (unit.Y() == 0) {
    return ROOT::Math::XYZVector(0.0, 1.0, 0.0);
  } else if (unit.Z() == 0) {
    return ROOT::Math::XYZVector(0.0, 0.0, 1.0);
  }

  double x = 1.0;
  double y = 1.0;
  double z = (-unit.X() * x - unit.Y() * y) / unit.Z();

  return ROOT::Math::XYZVector(x, y, z).Unit();
}

static inline ROOT::Math::XYZVector getCenterVector(int pmtIndex,
                                                    OpticalModule module) {
  int j = pmtIndex % Constants::kDetectorsPerAzimuth;
  int i = (pmtIndex / Constants::kDetectorsPerAzimuth);

  auto azimuth =
      j * Constants::kAngularResolution + (Constants::kAngularResolution / 2.0);

  auto polar =
      i * Constants::kAngularResolution + (Constants::kAngularResolution / 2.0);

  return ROOT::Math::XYZVector(ROOT::Math::Polar3DVector(
      Constants::kOpticalModuleRadius.raw(), polar.raw(), azimuth.raw()));
}

Detector::Detector(size_t detectorsX, size_t detectorsY, size_t detectorsZ)
    : m_detectorsX{detectorsX}, m_detectorsY{detectorsY},
      m_detectorsZ{detectorsZ} {

  std::cout << "Detector's Optical Module Positions:" << std::endl;

  int i = 0;
  for (int x = 0; x < m_detectorsX; x++) {
    for (int y = 0; y < m_detectorsY; y++) {
      for (int z = 0; z < m_detectorsZ; z++) {
        ROOT::Math::XYZPoint center(
            (double)x * Constants::kOpticalModuleSpacing.raw() +
                Constants::kOpticalModuleSpacing.raw() / 2.0,
            (double)y * Constants::kOpticalModuleSpacing.raw() +
                Constants::kOpticalModuleSpacing.raw() / 2.0,
            (double)z * Constants::kOpticalModuleSpacing.raw() +
                Constants::kOpticalModuleSpacing.raw() / 2.0);

        if (i < Constants::kMaxPrintDetectorPositions) {
          std::cout << "    Module " << i << " Center: " << center << std::endl;
        }
        i += 1;

        m_modules.push_back(
            (OpticalModule){.position = center,
                            .center = center,
                            .rotation = ROOT::Math::Rotation3D()});
      }
    }
  }

  if (i >= Constants::kMaxPrintDetectorPositions) {
    std::cout << "    ... (" << (i - Constants::kMaxPrintDetectorPositions) + 1
              << " detector positions not shown)" << std::endl;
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

    if (approachTime < 0)
      continue;

    ROOT::Math::XYZPoint closestIntersection =
        approachTime * particle.direction + particle.origin;
    auto distance =
        sqrt((closestIntersection - module.position).Mag2() * 1.0_m2);

    if (distance < Constants::kOpticalModuleRadius) {
      seconds<double> travelTime = getSphereIntersection(
          particle.direction, particle.origin, module.position,
          Constants::kOpticalModuleRadius);

      ROOT::Math::XYZPoint domIntersection =
          travelTime.raw() * particle.direction + particle.origin;

      int pmtIndex = getPMTIndex(domIntersection, module);

      ROOT::Math::XYZVector centerVector = getCenterVector(pmtIndex, module);

      if (centerVector.Dot(-particle.direction) /
              (centerVector.R() * particle.direction.R()) >=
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

std::vector<Hit> Detector::Run(double noiseRate,
                               const std::vector<Particle> &hits,
                               seconds<double> duration) {
  for (Particle particle : hits) {
    for (seconds<double> t = particle.originTime + Constants::kTickLength;
         t - particle.originTime <=
         particle.originTime + Constants::kMaxParticleSimulationTime;
         t += Constants::kTickLength) {

      for (double i = 0.0;
           i < (Constants::kPhotonEmissionRate / Constants::kTickLength).raw();
           i++) {
      }
    }
  }
}

ROOT::Math::XYZVector getPhotonVector(ROOT::Math::XYZVector muonTrack,
                                      radians<double> angle) {

  ROOT::Math::XYZVector zUnit =
      muonTrack.Unit(); // Rotation3d will place the direction of the muon in
                        // the positive z axis

  ROOT::Math::XYVector xUnit2d(1.0, 0.0);
}
