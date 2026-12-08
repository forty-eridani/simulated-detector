#include "OpticalModule.hh"

bool TestSingleParticleInteraction() {

	Detector detector(1, 1, 1);

	Particle particle = {
		.direction = ROOT::Math::XYZVector(0.0, 1.0, 0.0),
		.origin = ROOT::Math::XYZPoint(0.5, -2.0, 0.5),
		.originTime = 0,
	};

	std::optional<Hit> hit = detector.GetHit(particle);

	if (!hit) {
		return false;
	}

	return true;
}

int main() {
	std::cout << TestSingleParticleInteraction() << std::endl;
}
