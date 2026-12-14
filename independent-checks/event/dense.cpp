// Stand-alone network benchmark. Usage: dense INPUT_DIR dx_m nominal_cfl
// [duration_s] Node pressure and segment-centred mass flow, dual-volume
// conservation at compressor nodes. Classical RK4. All time-series knots lie on
// the integration grid. No characteristic equations. Outputs pressure (Pa) at
// node 2 within windows of compression schedule changes.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using V = vector<double>;
struct Curve {
  vector<double> t, v;
  double at(double u) const {
    auto k = lower_bound(t.begin(), t.end(), u) - t.begin();
    if (k == 0)
      return v.front();
    if (k == long(t.size()))
      return v.back();
    return v[k - 1] + (v[k] - v[k - 1]) * (u - t[k - 1]) / (t[k] - t[k - 1]);
  }
};
string dir;
vector<vector<string>> rows(string fn) {
  ifstream f(dir + "/" + fn);
  if (!f)
    throw runtime_error(fn);
  string l, w;
  getline(f, l);
  vector<vector<string>> res;
  while (getline(f, l)) {
    istringstream is(l);
    res.emplace_back();
    while (getline(is, w, ','))
      res.back().push_back(w);
  }
  return res;
}
int main(int argc, char **argv) {
  if (argc < 4)
    throw runtime_error(
        "usage: dense INPUT_DIR dx_m nominal_cfl [duration_s]");
  dir = argv[1];
  double dx = stod(argv[2]), alpha = stod(argv[3]);
  int tend = (argc > 4 ? stoi(argv[4]) : 86400);
  if (dx <= 0 || alpha <= 0 || tend < 0 || tend > 86400 || tend % 60)
    throw runtime_error("bad spacing or duration");
  double R = 0, T = 0, W = 0;
  string l;
  ifstream cfg(dir + "/fluid.cfg");
  while (getline(cfg, l)) {
    if (l.find("universal_gas_constant_j_mol_k=") == 0)
      R = stod(l.substr(l.find("=") + 1));
    if (l.find("temperature_k=") == 0)
      T = stod(l.substr(l.find("=") + 1));
    if (l.find("molar_mass_kg_mol=") == 0)
      W = stod(l.substr(l.find("=") + 1));
  }
  if (R * T * W <= 0)
    throw runtime_error("invalid thermal conditions");
  double c2 = R * T / W, c = sqrt(c2);
  int steps = ceil(60 * c / dx / alpha);
  double dt = 60. / steps;
  cerr << "dx=" << dx << " dt=" << dt << " c=" << c << " CFL=" << c * dt / dx
       << endl;
  Curve bcm[9], ratio[4];
  for (auto a : rows("boundaries.csv")) {
    int v = stoi(a[1]);
    bcm[v].t.push_back(stod(a[0]));
    bcm[v].v.push_back(stod(a[2]));
  }
  for (auto a : rows("compressor_ratios.csv")) {
    int v = stoi(a[1]);
    ratio[v].t.push_back(stod(a[0]));
    ratio[v].v.push_back(stod(a[2]));
  }
  int link[9] = {0};
  for (auto a : rows("compressors.csv")) {
    int k = stoi(a[0]), u = stoi(a[1]), v = stoi(a[2]);
    if (v != 5 + k)
      throw runtime_error("bad compressor");
    link[v] = u;
  }
  double start[9] = {0}, Vhalf[9] = {0};
  for (auto a : rows("nodes.csv"))
    start[stoi(a[0])] = stod(a[2]);
  struct Pipe {
    int in, out, offset, n;
    double gamma, A;
  };
  vector<Pipe> P;
  // state first four elements 0..3 are junction volumes times p for
  // vertices 2..5 interior variables use (p, m) pairs in separate arrays.
  V y(4, 0.);
  for (auto a : rows("pipes.csv")) {
    int u = stoi(a[1]), v = stoi(a[2]), n = lround(stod(a[3]) / dx),
        o = y.size();
    double d = stod(a[4]), f = stod(a[5]), A = M_PI * d * d / 4, m = stod(a[6]);
    if (n < 2 || abs(n * dx - stod(a[3])) > 1e-7)
      throw runtime_error("unaligned lengths");
    P.push_back(Pipe{u, v, o, n, c2 * f / (2 * d * A), A});
    Vhalf[u] += A * dx / 2;
    Vhalf[v] += A * dx / 2;
    for (int j = 1; j < n; j++)
      y.push_back(sqrt((1. - double(j) / n) * start[u] * start[u] +
                       double(j) / n * start[v] * start[v]));
    for (int j = 0; j < n; j++)
      y.push_back(m);
  }
  for (int j = 2; j <= 5; j++)
    y[j - 2] = Vhalf[j] * start[j];
  for (int j = 6; j <= 8; j++)
    if (link[j] > 1)
      y[link[j] - 2] += Vhalf[j] * start[j];
  auto pressure = [&](double t, const V &s, double *p) {
    p[1] = bcm[1].at(t);
    double volume[9] = {0}, r[9];
    for (int j = 2; j <= 5; j++)
      volume[j] = Vhalf[j];
    for (int j = 6; j <= 8; j++) {
      r[j] = ratio[j - 5].at(t);
      volume[link[j]] += Vhalf[j] * r[j];
    }
    for (int j = 2; j <= 5; j++)
      p[j] = s[j - 2] / volume[j];
    for (int j = 6; j <= 8; j++)
      p[j] = r[j] * p[link[j]];
  };
  auto rhs = [&](double t, const V &s, V &d) {
    double p[9], net[9] = {0};
    pressure(t, s, p);
    for (auto e : P) {
      auto m = s.data() + e.offset + e.n - 1;
      auto dm = d.data() + e.offset + e.n - 1;
      auto h = s.data() + e.offset;
      auto dh = d.data() + e.offset;
      net[e.in] -= m[0];
      net[e.out] += m[e.n - 1];
      double coeff = c2 / (e.A * dx);
      for (int j = 0; j < e.n - 1; j++)
        dh[j] = coeff * (m[j] - m[j + 1]);
      auto grad = [&](double a, double b, double q) {
        return e.A / dx * (a - b) - 2 * e.gamma * q * abs(q) / (a + b);
      };
      dm[0] = grad(p[e.in], h[0], m[0]);
      dm[e.n - 1] = grad(h[e.n - 2], p[e.out], m[e.n - 1]);
      for (int j = 1; j < e.n - 1; j++)
        dm[j] = grad(h[j - 1], h[j], m[j]);
    }
    for (int j = 6; j <= 8; j++)
      net[link[j]] += net[j] - bcm[j].at(t);
    for (int j = 2; j <= 5; j++)
      d[j - 2] = c2 * (net[j] - bcm[j].at(t));
  };
  cout.precision(17);
  cout << "time_s,node_id,pressure_pa\n";
  V a = y, b = y, r = y;
  int sz = y.size();
  for (int i = 0; i <= steps * (tend / 60); i++) {
    double t = 60. * i / steps;
    if ((t>=20700 && t<=26200)||(t>=63700 && t<=69600)) {
      double p[9];
      pressure(t, y, p);
      for (int j = 2; j <= 2; j++) {
        if (!(p[j] > 0 && p[j] < 1.e7))
          throw runtime_error("bad pressure");
        cout << t << ',' << j << ',' << p[j] << '\n';
      }
    }
    if (i == steps * (tend / 60))
      break;
    rhs(t, y, b);
    for (int j = 0; j < sz; j++) {
      a[j] = y[j] + dt * .5 * b[j];
      r[j] = b[j];
    }
    rhs(t + .5 * dt, a, b);
    for (int j = 0; j < sz; j++) {
      a[j] = y[j] + dt * .5 * b[j];
      r[j] += 2 * b[j];
    }
    rhs(t + .5 * dt, a, b);
    for (int j = 0; j < sz; j++) {
      a[j] = y[j] + dt * b[j];
      r[j] += 2 * b[j];
    }
    rhs(t + dt, a, b);
    for (int j = 0; j < sz; j++)
      y[j] += dt * (r[j] + b[j]) / 6;
  }
}
