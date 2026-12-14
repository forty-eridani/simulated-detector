#include <chrono>

#include "OpticalModule.hh"

#include "Math/GenVector/AxisAngle.h"
#include "Math/Vector3D.h"

bool TestSingleParticleInteraction() {

  Detector detector(1, 1, 1);

  Particle particle = {
      .direction = ROOT::Math::XYZVector(0.0, 0.05, 0.4),
      .origin = ROOT::Math::XYZPoint(0.5, 0.4, -2.0),
      .originTime = 0_s,
  };

  auto start = std::chrono::steady_clock::now();

  std::optional<Hit> hit = detector.GetHit(particle);

  auto end = std::chrono::steady_clock::now();

  std::cout << "Found hit in " << end - start << "." << std::endl;

  if (!hit) {
    return false;
  }

  return true;
}

bool TestParticleMultiDetector() {
  Detector detector = Detector(10, 10, 10);

  Particle particle = {
      .direction = ROOT::Math::XYZVector(0.0, 0.05, 0.4),
      .origin = ROOT::Math::XYZPoint(0.5, 0.4, -2.0),
      .originTime = 0_s,
  };

  auto start = std::chrono::steady_clock::now();

  std::optional<Hit> hit = detector.GetHit(particle);

  auto end = std::chrono::steady_clock::now();

  if (!hit) {
    return false;
  }

  std::cout << "Found hit in " << end - start << "." << std::endl;

  std::cout << "Hit Time on Multi Hit Detector Test: " << hit->time
            << std::endl;

  return true;
}

int main() { 
	std::cout << TestParticleMultiDetector() << std::endl; 

	ROOT::Math::XYZVector vec(0.0, 1.0, 0.0);
	ROOT::Math::AxisAngle axis(ROOT::Math::XYZVector(1.0, 1.0, 0.0), 0.0);

	std::cout << "Transformed vector " << axis * vec << std::endl;
}
