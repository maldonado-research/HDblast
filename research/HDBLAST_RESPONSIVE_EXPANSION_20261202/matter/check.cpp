#include "source.hpp"

#include <iomanip>
#include <iostream>

int main() {
    std::cout << std::setprecision(17);
    double phi, pi, y, a, h, e, action, q, prob;
    while (std::cin >> phi >> pi >> y >> a >> h >> e >> action >> q >> prob) {
        const auto z=neutral::evaluate({phi,pi,y},a,h,e,action,q);
        std::cout << z.R << ' ' << z.dpi << ' ' << z.dY << ' ' << z.energy << ' '
                  << z.pressure << ' ' << z.c << ' ' << z.d << ' ' << z.target << ' '
                  << z.accept << ' ' << neutral::direction(z.c,z.d,z.target,prob) << '\n';
    }
    return std::cin.eof() ? 0 : 1;
}
