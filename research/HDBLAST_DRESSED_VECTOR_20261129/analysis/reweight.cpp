// Evaluate alternate spin-averaged matrix elements on accepted events in the undressed pulse.
#include "dressed.hpp"
#include "angular.hpp"

#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>

int main(int argc, char** argv) {
    if (argc != 4) throw std::invalid_argument("Usage: reweight TABLE EVENT_TAPE OUTPUT");
    hd29_dressed::Table table(argv[1]);
    std::ifstream events(argv[2], std::ios::binary);
    std::ofstream output(argv[3], std::ios::binary);
    if (!events || !output) throw std::runtime_error("Could not open a tape");
    std::array<double, 7> event{};
    while (events.read(reinterpret_cast<char*>(event.data()), sizeof(event))) {
        const auto channel = event[1];
        const auto x = event[2];
        const auto z = event[6];
        if (!(channel == 0 || channel == 1 || channel == 2) || !(std::abs(z) <= 1.0))
            throw std::runtime_error("Unrecognized event");
        std::array<double, 2> ratios{1., 1.};
        if (channel == 0) {
            // energy_product cancels in the ratio. All invariants below are in units of m.
            const double s = x*x*vector_collision::mass2;
            const vector_collision::Angular original(s, 1.);
            const double born = original.kernel(z, false) / original.factor;
            for (int scheme = 0; scheme < 2; ++scheme) {
                ratios[scheme] = table.at(s, scheme).kernel(z) / born;
                if (!std::isfinite(ratios[scheme]) || ratios[scheme] < 0.)
                    throw std::runtime_error("Invalid cross-section ratio");
            }
        }
        output.write(reinterpret_cast<const char*>(ratios.data()), sizeof(ratios));
    }
    if (!events.eof() || events.gcount() || !output) throw std::runtime_error("Incomplete tape");
}
