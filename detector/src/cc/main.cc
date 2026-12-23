#include <chrono>

#include "OpticalModule.hh"

#include "Math/GenVector/AxisAngle.h"
#include "Math/Vector3D.h"

#include "Constants.hh"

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

bool TestMuon() {
  Detector detector = Detector(10, 10, 10);

  Particle particle = {
      .direction = ROOT::Math::XYZVector(0.0, 0.05, 0.4),
      .origin = ROOT::Math::XYZPoint(0.5, 0.4, -2.0),
      .originTime = 0_s,
      .endTime = 1_us,
  };

  auto start = std::chrono::steady_clock::now();

  std::vector<Hit> hits = detector.Run(0.0, {particle}, 1_s);

  auto end = std::chrono::steady_clock::now();

  if (hits.empty()) {
    return false;
  }

  std::cout << "Took " << end - start << " to calculate all hits." << std::endl;
  std::cout << "Hits calculated " << hits.size()
            << std::endl;

  return true;

}

void RunTest() {
	Detector detector(1, 1, 1);

	ROOT::Math::XYZVector direction(-1, 0, 0);
	direction = direction * (Constants::kVacuumLightSpeed.raw() / direction.R());

	std::vector<Particle> particles = {{
		.direction = direction,
		.origin = ROOT::Math::XYZPoint(0, 0, 0),
		.originTime = 0_s,
		.endTime = 2_us,
	}};

	auto start = std::chrono::system_clock::now();

	auto hits = detector.Run(1.0, particles, 10_s);

	auto end = std::chrono::system_clock::now();

	std::cout << "Generated " << hits.size() << " hits in " << end - start << std::endl;
}

int main() { 
	std::cout << TestMuon() << std::endl; 
}
