// Comoving momentum method for a two-body source with occupation feedback.
// Build with c++ -std=c++17 -O3 pairs.cpp -o pairs
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using Vec = std::vector<double>;

constexpr double beta = 1.4773856488888, C = .000663201231, g = 5.1e-7;
const double L = (1 - std::sqrt(.9996)) / 4, R = .5 - L, W = R - L;
const double K0 = 160 * beta / (20 * std::acos(-1.) * g);
const double root = std::sqrt(.6);
const std::array<double, 3> xq = {(1 - root) / 2, .5, (1 + root) / 2};
const std::array<double, 3> wq = {5. / 18, 4. / 9, 5. / 18};
void require(bool b) {
  if (!b)
    throw std::runtime_error("failed consistency check");
}

struct Pairs {
  // Stored populations are nodal comoving numbers. Integrate seven
  // additional fluxes to test balance independently at each output.
  Vec k, inv, wr, capacity;
  int N, B, D, V, A, Z, Jpos, Jneg;
  double P;
  bool fixed;
  int limited;
  Pairs(int m, double parent, bool fixed_energy, double end, int cap)
      : P(parent), fixed(fixed_energy), limited(cap) {
    auto linear = [&](double from, double to, int n) {
      for (int i = 0; i < n; ++i)
        k.push_back(from + (to - from) * i / n);
    };
    auto logmesh = [&](double from, double to, int n) {
      for (int i = 0; i < n; ++i)
        k.push_back(from * std::exp(std::log(to / from) * i / n));
    };
    // Resolve the advancing soft edge and the recoiling hard partner.
    const double edge = std::exp(end) * R;
    linear(L, 1.012 * L, 12 * m);
    logmesh(1.012 * L, 1.15 * L, 20 * m);
    logmesh(1.15 * L, .25, 80 * m);
    for (int i = 0; i < 60 * m; ++i)
      k.push_back(.5 - .25 * std::exp(std::log(.001 / .25) * i / (60 * m)));
    linear(.499, edge, int(std::ceil((edge - .499) / .00002)) * m);
    k.push_back(edge);
    N = int(k.size());
    B = 2 * N;
    D = B + 1;
    V = B + 2;
    A = B + 3;
    Z = B + 4;
    Jpos = B + 5;
    Jneg = B + 6;
    capacity.resize(N);
    for (int j = 0; j < N; ++j) {
      inv.push_back(1 / k[j]);
      if (j + 1 == N)
        break;
      double d = k[j + 1] - k[j];
      require(d > 0);
      wr.push_back(1 / d);
      for (int q = 0; q < 3; ++q) {
        double z = k[j] + d * xq[q], mass = wq[q] * d * z * z / (40 * beta);
        capacity[j] += mass * (1 - xq[q]);
        capacity[j + 1] += mass * xq[q];
      }
    }
    for (double &c : capacity)
      c = 1 / c;
  }

  void rhs(double t, const Vec &u, Vec &v) const {
    if (t == 0) {
      std::fill(v.begin(), v.end(), 0.);
      return;
    }
    double a = std::exp(t), sum = a / 2, left = L * a, end = R * a;
    double moment = 0, count = 0;
    std::fill(v.begin(), v.end(), 0.);
    for (int j = 0; j < N; ++j) {
      const double n = u[j] + u[N + j];
      count += n;
      moment += n * inv[j];
    }
    double zp = K0 * std::sqrt(a) * moment;
    int i = std::max(
        0, int(std::upper_bound(k.begin(), k.end(), left) - k.begin()) - 1);
    int j = std::min(
        N - 2, int(std::lower_bound(k.begin(), k.end(), end) - k.begin()) - 1);
    double pos = 0, neg = 0;
    // Saturate the response ceiling in the sensitivity test.
    double cap = 2 * std::expm1(t / 2) / (20 * g * std::acos(-1.));
    // Project both complementary daughters from one event. At fixed
    // time G times the angular density and each hat is degree <=4
    // on every intersection of the two grids when the cap is off.
    // Below saturation the cap adds one degree. Split at its kink.
    while (left < end && i + 1 < N && j >= 0) {
      double right = std::min({k[i + 1], sum - k[j], end});
      if (limited && left < 1 / cap)
        right = std::min(right, 1 / cap);
      if (right > left) {
        double h0 = capacity[i] * u[i] / 4, h1 = capacity[i + 1] * u[i + 1] / 4;
        double l0 = capacity[j] * u[N + j] / 12,
               l1 = capacity[j + 1] * u[N + j + 1] / 12;
        double area = 0, mh = 0, ml = 0;
        for (int q = 0; q < 3; ++q) {
          double p = left + xq[q] * (right - left);
          double s = (p - k[i]) * wr[i], r = (sum - p - k[j]) * wr[j];
          double h = h0 + (h1 - h0) * s, l = l0 + (l1 - l0) * r;
          double w = wq[q] * (right - left) * 2 * (end - p) / (W * W * a * a);
          if (limited == 1)
            h *= std::min(1., p * cap);
          if (limited == 2)
            w *= std::min(1., p * cap);
          double forward = P > 0 ? w * (1 - l) * (1 + h) : w;
          double reverse = P > 0 ? w * (1 / P - 1) * l * h : 0;
          double mass = forward - reverse;
          pos += forward;
          neg += reverse;
          area += mass;
          mh += s * mass;
          ml += r * mass;
        }
        v[i] += area - mh;
        v[i + 1] += mh;
        v[N + j] += area - ml;
        v[N + j + 1] += ml;
      }
      bool hi = right >= k[i + 1], lo = right >= sum - k[j];
      if (hi)
        ++i;
      if (lo)
        --j;
      left = right;
    }
    require(pos > neg && std::abs(left - end) < 1.e-14);
    double bare = 4 * C * t / a;
    double rate = fixed ? bare / (pos - neg) : bare;
    for (int r = 0; r < N; ++r) {
      double loss = zp * inv[r];
      v[r] = rate * v[r] - loss * u[r];
      v[N + r] = rate * v[N + r] - loss * u[N + r];
    }
    v[B] = zp * count;
    v[D] = zp * moment;
    v[Z] = zp;
    v[V] = sum * rate * (pos - neg);
    v[A] = 2 * rate * (pos - neg);
    v[Jpos] = rate * pos;
    v[Jneg] = rate * neg;
  }

  void solve(int m, int steps, double end) const {
    Vec y(Jneg + 1), v(y), z(y), tmp(y);
    double last = 0;
    int total = 0;
    for (int out = 1; out <= std::lround(end * 1.e5); ++out) {
      double stop = out / 1.e5;
      int n = steps / 100;
      double dt = (stop - last) / n;
      for (int step = 0; step < n; ++step) {
        double time = last + dt * step;
        z = y;
        tmp = y;
        for (int stage = 0; stage < 4; ++stage) {
          double d = (stage < 2 ? .5 : 1) * dt;
          rhs(time + (stage == 0 ? 0 : stage == 3 ? dt : dt / 2), tmp, v);
          double b = dt / ((stage == 0 || stage == 3) ? 6 : 3);
          for (int i = 0; i < int(y.size()); ++i) {
            z[i] += b * v[i];
            tmp[i] = y[i] + d * v[i];
          }
        }
        y.swap(z);
      }
      last = stop;
      total += n;
      double count = 0, energy = 0, peak = 0, lepton = 0;
      for (int i = 0; i < N; ++i) {
        double nt = y[i] + y[N + i];
        count += nt;
        energy += k[i] * nt;
        peak = std::max(peak, y[i] * capacity[i] / 4);
        lepton = std::max(lepton, y[N + i] * capacity[i] / 12);
        require(y[i] >= -1.e-24 && y[N + i] >= -1.e-24);
      }
      require(std::abs((energy + y[B]) / y[V] - 1) < 1e-10);
      require(std::abs((count + y[D]) / y[A] - 1) < 1e-10);
      require(std::abs(2 * (y[Jpos] - y[Jneg]) / y[A] - 1) < 1e-10);
      require(lepton < 1);
      if (fixed || (P == 0 && limited != 2))
        require(std::abs(y[V] / (C * stop * stop) - 1) < 1e-10);
      std::cout << m << ',' << total << ',' << P << ',' << fixed << ',' << stop
                << ',' << y[Z] << ',' << y[B] << ',' << count << ',' << y[V]
                << ',' << y[D] << ',' << y[Jpos] << ',' << y[Jneg] << ','
                << peak << ',' << lepton << std::endl;
    }
  }
};
int main(int argc, char **argv) {
  if (argc != 7)
    throw std::runtime_error("Usage: pairs mesh steps P fixed end limited");
  const int m = std::stoi(argv[1]), steps = std::stoi(argv[2]);
  const double P = std::stod(argv[3]), end = std::stod(argv[5]);
  bool fixed = std::stoi(argv[4]) == 1;
  require(m > 0 && steps > 0 && P >= 0 && P <= 1 && steps % 100 == 0 &&
          (end == .001 || end == .002));
  std::cout << std::setprecision(13);
  Pairs(m, P, fixed, end, std::stoi(argv[6])).solve(m, steps, end);
}
