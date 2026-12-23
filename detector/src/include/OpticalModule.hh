#pragma once

#include <cstdint>
#include <optional>
#include <random>
#include <vector>

#include "Math/GenVector/Cartesian3D.h"
#include "Math/Point3D.h"
#include "Math/Rotation3D.h"
#include "Math/Vector3D.h"

#include "units/angle.h"
#include "units/time.h"
#include "units/velocity.h"

using namespace units;
using namespace units::literals;

enum class Axis {
  X = 1,
  Y,
  Z,
};

typedef struct {
  ROOT::Math::XYZPoint position; // Absolute position
  ROOT::Math::XYZPoint center;   // Center of region that the PMT occupies. Used
                                 // for calculating random position
  ROOT::Math::Rotation3D rotation;
} OpticalModule;

typedef struct {
  seconds<double> time;
  uint8_t tot_ns;

  int opticalModulesIndex; // X, Y, then Z
  int pmtIndex;            // First order is azimuth, then elevation
} Hit;

typedef struct {
  ROOT::Math::XYZVector
      direction; // Each component in vector represents velocity in m/s

  ROOT::Math::XYZPoint origin;
  seconds<double> originTime;
  seconds<double> endTime;
} Particle;

typedef struct {
  size_t width;
  size_t height;
  Axis perpendicular; // The axis perpendicular to the plane
  std::vector<const OpticalModule *> modules;
} OpticalModulePlane;

class Detector {
public:
  Detector(size_t detectorsX, size_t detectorsY, size_t detectorsZ);

  // Runs the simulation with the parameters provided.
  // 'noiseRate` is the rate of noise per PMT in khz
  // `hits` is the information of a muon. This simulation only simulates muons
  std::vector<Hit> Run(double noiseRate, const std::vector<Particle> &hits,
                       seconds<double> duration);

  // Only use this function for testing. The particle is assumed to be a photon,
  // not a muon like in the `Run()` method
  std::optional<Hit> GetHit(const Particle &particle);

private:
  OpticalModulePlane getPlane(Axis axis, int index);

  // Returns a vector at 43deg up from the track with an azimuth of angle
  static ROOT::Math::XYZVector getPhotonVector(ROOT::Math::XYZVector muonTrack,
                                               radians<double> angle);
  
  bool intersectsDetectorSpace(const Particle& particle) const;

  template<typename Unit>
  Unit generateRandom(Unit min, Unit max);

  size_t m_detectorsX;
  size_t m_detectorsY;
  size_t m_detectorsZ;

  std::vector<OpticalModule> m_modules;
  seconds<double> duration;

  static constexpr auto m_angleCmpFunc =
      [](const std::pair<radians<double>, ROOT::Math::XYZVector> &first,
         const std::pair<radians<double>, ROOT::Math::XYZVector> &second)
      -> bool { return first.first < second.first; };

  std::random_device m_randomDevice;
  std::minstd_rand m_randomGenerator;

  std::mutex m_particleGenLock;
};
