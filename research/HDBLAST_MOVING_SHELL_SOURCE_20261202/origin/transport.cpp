// Propagate three independent sets of Maxwell data on one measured metric.
// Outflow uses second-order upwind differences. Physical characteristics are
// imposed at their inflow boundaries at each of the four Runge-Kutta stages.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using std::array;
using std::vector;
struct Wave {
    double i = 0., o = 0., u = 0.;
};
using Node = array<Wave, 9>; // initial, outer, wall, each with three polarizations
using Field = vector<Node>;
using Coeff = array<double, 7>;

vector<double> read_data(const char *path) {
    std::ifstream f(path, std::ios::ate | std::ios::binary);
    if (!f)
        throw std::runtime_error("Could not read input packet");
    const auto bytes = f.tellg();
    if (bytes < 0 || static_cast<size_t>(bytes) % sizeof(double))
        throw std::runtime_error("Invalid packet size");
    vector<double> out(static_cast<size_t>(bytes) / sizeof(double));
    f.seekg(0);
    f.read(reinterpret_cast<char *>(out.data()), bytes);
    if (!f)
        throw std::runtime_error("Incomplete input");
    return out;
}

class Transport {
    const vector<double> data;
    const int nx, width, nt;
    const double dx;
    int row = 0;
    Field y, stage, d, acc;
    const double *sample(int k) const { return data.data() + k * width; }
    double interp(int index, double f) const {
        const auto s = sample(row);
        return s[index] + f * (s[width + index] - s[index]);
    }
    void inflow(Field &v, double f) const {
        for (int j = 0; j < 9; ++j) {
            v.back()[j].i = j / 3 == 1 ? interp(1 + j % 3, f) : 0.;
            v.front()[j].o = j / 3 == 2 ? interp(4 + j % 3, f) : 0.;
        }
    }
    void rhs(Field &v, double f) {
        inflow(v, f);
        for (int x = 0; x < nx; ++x) {
            Coeff c{};
            for (int k = 0; k < 7; ++k)
                c[k] = interp(7 + 7 * x + k, f);
            for (int j = 0; j < 9; ++j) {
                const auto &q = v[x][j];
                double di = 0., dout = 0.;
                if (x < nx - 2)
                    di = (-3 * q.i + 4 * v[x + 1][j].i - v[x + 2][j].i) / (2 * dx);
                else if (x == nx - 2)
                    di = (v[x + 1][j].i - q.i) / dx;
                if (x > 1)
                    dout = (3 * q.o - 4 * v[x - 1][j].o + v[x - 2][j].o) / (2 * dx);
                else if (x == 1)
                    dout = (q.o - v[x - 1][j].o) / dx;
                d[x][j] = {c[0] * di + c[1] * q.i + c[2] * q.o + c[5] * q.u,
                           -c[0] * dout + c[3] * q.i + c[4] * q.o + c[5] * q.u, c[6] * (q.i + q.o)};
            }
        }
    }
    void step(double h, double f, double width_fraction) {
        stage = y;
        constexpr array<double, 4> times = {0., .5, .5, 1.}, weights = {1., 2., 2., 1.};
        for (int k = 0; k < 4; ++k) {
            rhs(stage, f + times[k] * width_fraction);
            for (int x = 0; x < nx; ++x)
                for (int j = 0; j < 9; ++j) {
                    auto &a = acc[x][j];
                    const auto &b = d[x][j];
                    const auto &q = y[x][j];
                    double w = weights[k];
                    if (k == 0)
                        a = {};
                    a.i += w * b.i;
                    a.o += w * b.o;
                    a.u += w * b.u;
                    if (k < 3) {
                        double s = h * times[k + 1];
                        stage[x][j] = {q.i + s * b.i, q.o + s * b.o, q.u + s * b.u};
                    } else
                        y[x][j] = {q.i + h * a.i / 6., q.o + h * a.o / 6., q.u + h * a.u / 6.};
                }
        }
        inflow(y, f + width_fraction);
    }

  public:
    Transport(const char *packet, const char *initial, int nodes, double depth)
        : data(read_data(packet)), nx(nodes), width(7 + 7 * nodes), nt(data.size() / width),
          dx(depth / (nx - 1)), y(nx), stage(nx), d(nx), acc(nx) {
        const auto seed = read_data(initial);
        if (nx < 4 || nt < 2 || data.size() != size_t(nt * width) || seed.size() != size_t(nx * 9) ||
            !(dx > 0))
            throw std::runtime_error("Invalid inputs");
        for (int x = 0; x < nx; ++x)
            for (int j = 0; j < 3; ++j) {
                const auto z = &seed[(x * 3 + j) * 3];
                y[x][j] = {z[0], z[1], z[2]};
            }
    }
    void run(const char *output) {
        std::ofstream out(output, std::ios::binary);
        auto emit = [&]() {
            for (const auto &q : y.front())
                out.write(reinterpret_cast<const char *>(&q.i), sizeof(double));
        };
        inflow(y, 0.);
        emit();
        for (row = 0; row < nt - 1; ++row) {
            const double dt = sample(row + 1)[0] - sample(row)[0];
            if (!(dt > 0.))
                throw std::runtime_error("Time must increase");
            double nmax = 0.;
            for (int x = 0; x < nx; ++x)
                nmax = std::max({nmax, sample(row)[7 + 7 * x], sample(row + 1)[7 + 7 * x]});
            const int steps = std::max(1, int(std::ceil(dt * nmax / (.5 * dx))));
            for (int k = 0; k < steps; ++k)
                step(dt / steps, k / double(steps), 1. / steps);
            emit();
        }
        if (!out)
            throw std::runtime_error("Could not write result");
    }
};

int main(int argc, char **argv) {
    if (argc != 6)
        throw std::runtime_error("packet initial output nodes depth");
    Transport solver(argv[1], argv[2], std::stoi(argv[4]), std::stod(argv[5]));
    solver.run(argv[3]);
}
