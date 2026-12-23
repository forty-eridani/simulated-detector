#include "OpticalModule.hh"

#include <algorithm>
#include <ctime>
#include <limits>
#include <vector>

#include "Math/GenVector/AxisAngle.h"
#include "Math/VectorUtil.h"
#include "ROOT/TThreadExecutor.hxx"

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
      m_detectorsZ{detectorsZ}, m_randomGenerator{m_randomDevice()} {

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

ROOT::Math::XYZVector Detector::getPhotonVector(ROOT::Math::XYZVector muonTrack,
                                                radians<double> angle) {

  auto z = Constants::kParallelComponent;
  auto y = Constants::kPerpendicularComponent * sin(angle);
  auto x = Constants::kPerpendicularComponent * cos(angle);

  ROOT::Math::XYZVector rawRotationVector(x.raw(), y.raw(), z.raw());

  ROOT::Math::XYZVector zUnit = muonTrack.Unit();
  ROOT::Math::XYZVector yUnit = generatePerpendicular(zUnit);
  ROOT::Math::XYZVector xUnit = zUnit.Cross(yUnit).Unit();

  ROOT::Math::Rotation3D particleTransform(xUnit, yUnit, zUnit);

  return particleTransform * rawRotationVector;
}

std::vector<Hit> Detector::Run(double noiseRate,
                               const std::vector<Particle> &hits,
                               seconds<double> duration) {
  std::vector<Hit> omHits;
  for (Particle particle : hits) {
    std::vector<std::pair<radians<double>, ROOT::Math::XYZVector>> angleMap(
        Constants::kMuonPhotonAngleCount);

    for (int i = 0; i < Constants::kMuonPhotonAngleCount; i++) {
      radians<double> theta = (double)i * (2.0_rad * std::numbers::pi) /
                              Constants::kMuonPhotonAngleCount;
      angleMap[i] = std::pair<radians<double>, ROOT::Math::XYZVector>(
          theta, getPhotonVector(particle.direction, theta));
    }

    ROOT::TThreadExecutor pool;
    auto photons = pool.Map(
        [=, this]() -> Particle {
          seconds<double> time = generateRandom<seconds<double>>(
              particle.originTime, particle.endTime);
          radians<double> angle = generateRandom<radians<double>>(
              0.0_rad, 2.0_rad * std::numbers::pi);

          auto photonVector = std::lower_bound(
              angleMap.begin(), angleMap.end(), angle,
              [](const std::pair<radians<double>, ROOT::Math::XYZVector> &a,
                 const radians<double> &b) -> bool { return a.first < b; });

          if (photonVector == angleMap.end()) {
            photonVector = std::next(angleMap.begin(), angleMap.size() - 1);
          }

          return {
              .direction = (*photonVector).second,
              .origin = particle.origin + time.raw() * particle.direction,
              .originTime = time,
              .endTime = time + 1_s, // Doesn't matter for photons, we assume
                                     // they exist forever
          };
        },
        Constants::kPhotonEmissionRate *(particle.endTime -
                                         particle.originTime));

    std::cout << "Calculating " << photons.size() << " photons." << std::endl;

    pool.Foreach(
        [&, this](const Particle &photon) -> void {
          if (!intersectsDetectorSpace(photon)) {
            return;
          }

		  std::optional<Hit> hit = GetHit(photon);

          if (hit) {
            m_particleGenLock.lock();

            omHits.push_back(hit.value());

            m_particleGenLock.unlock();
          }
        },
        photons);
  }

  return omHits;
}

bool Detector::intersectsDetectorSpace(const Particle &particle) const {
  seconds<double> xEnterance1 =
      (-particle.origin.X() * 1.0_m) / (particle.direction.X() * 1.0_mps);

  seconds<double> xEnterance2 =
      (m_detectorsX * Constants::kOpticalModuleSpacing -
       (particle.origin.X() * 1.0_m)) /
      (particle.direction.X() * 1.0_mps);

  seconds<double> xEnterance = std::min(xEnterance1, xEnterance2);
  seconds<double> xExit = std::max(xEnterance1, xEnterance2);

  seconds<double> yEnterance1 =
      (-particle.origin.Y() * 1.0_m) / (particle.direction.Y() * 1.0_mps);

  seconds<double> yEnterance2 =
      (m_detectorsY * Constants::kOpticalModuleSpacing -
       (particle.origin.Y() * 1.0_m)) /
      (particle.direction.Y() * 1.0_mps);

  seconds<double> yEnterence = std::min(yEnterance1, yEnterance2);
  seconds<double> yExit = std::max(yEnterance1, yEnterance2);

  seconds<double> zEnterance1 =
      (-particle.origin.Z() * 1.0_m) / (particle.direction.Z() * 1.0_mps);

  seconds<double> zEnterance2 =
      (m_detectorsZ * Constants::kOpticalModuleSpacing -
       (particle.origin.Z() * 1.0_m)) /
      (particle.direction.Z() * 1.0_mps);

  seconds<double> zEnterance = std::min(zEnterance1, zEnterance2);
  seconds<double> zExit = std::max(zEnterance1, zEnterance2);

  seconds<double> enterance = std::max({xEnterance, yEnterence, zEnterance});

  seconds<double> exit = std::min({xExit, yExit, zExit});

  return exit >= enterance && exit >= 0_s;
}

template <typename Unit> Unit Detector::generateRandom(Unit min, Unit max) {
  std::uniform_real_distribution<double> dist((double)min, (double)max);

  return dist(m_randomGenerator) * Unit(1.0);
}
