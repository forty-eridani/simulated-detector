#include "OpticalModule.hh"

bool TestSingleParticleInteraction() {

	Detector detector(1, 1, 1);

	Particle particle = {
		.direction = ROOT::Math::XYZVector(0.0, 0.0, -0.4),
		.origin = ROOT::Math::XYZPoint(0.5, 0.4, 2.0),
		.originTime = 0_s,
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
