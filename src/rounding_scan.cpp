#include <cfenv>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double A = 1.4;
constexpr double B = 0.3;

struct Mat2 {
  double a00, a01, a10, a11;
};

struct InputRow {
  std::string row_id;
  int period = 0;
  double x0 = 0.0;
  double y0 = 0.0;
};

struct RefineMeta {
  bool used_fallback = false;
  int primary_iters = 0;
  int fallback_iters = 0;
  double initial_residual = 0.0;
  double final_residual = 0.0;
};

void henon(double x, double y, double& xn, double& yn) {
  xn = 1.0 - A * x * x + y;
  yn = B * x;
}

void henon_inv(double xp, double yp, double& x, double& y) {
  x = yp / B;
  y = xp - 1.0 + A * x * x;
}

Mat2 dh(double x) {
  return {-2.0 * A * x, 1.0, B, 0.0};
}

std::vector<std::string> split_tab(const std::string& line) {
  std::vector<std::string> parts;
  std::stringstream ss(line);
  std::string item;
  while (std::getline(ss, item, '\t')) {
    if (!item.empty() && item.back() == '\r') {
      item.pop_back();
    }
    parts.push_back(item);
  }
  return parts;
}

int find_column(const std::vector<std::string>& header, const std::vector<std::string>& names) {
  for (std::size_t i = 0; i < header.size(); ++i) {
    for (const auto& name : names) {
      if (header[i] == name) {
        return static_cast<int>(i);
      }
    }
  }
  return -1;
}

std::vector<InputRow> load_rows(const std::string& path) {
  std::ifstream in(path);
  if (!in.is_open()) {
    throw std::runtime_error("Cannot open input file: " + path);
  }

  std::string header_line;
  if (!std::getline(in, header_line)) {
    throw std::runtime_error("Input file is empty: " + path);
  }
  const auto header = split_tab(header_line);
  const int row_id_col = find_column(header, {"row_id", "id"});
  const int period_col = find_column(header, {"period"});
  const int x0_col = find_column(header, {"x0"});
  const int y0_col = find_column(header, {"y0"});
  if (row_id_col < 0 || period_col < 0 || x0_col < 0 || y0_col < 0) {
    throw std::runtime_error("Input header must contain row_id, period, x0, y0");
  }

  std::vector<InputRow> rows;
  std::string line;
  int line_no = 1;
  while (std::getline(in, line)) {
    ++line_no;
    if (line.empty()) {
      continue;
    }
    const auto parts = split_tab(line);
    const int needed = std::max({row_id_col, period_col, x0_col, y0_col}) + 1;
    if (static_cast<int>(parts.size()) < needed) {
      throw std::runtime_error("Malformed row at line " + std::to_string(line_no));
    }
    InputRow row;
    row.row_id = parts[static_cast<std::size_t>(row_id_col)];
    row.period = std::stoi(parts[static_cast<std::size_t>(period_col)]);
    row.x0 = std::stod(parts[static_cast<std::size_t>(x0_col)]);
    row.y0 = std::stod(parts[static_cast<std::size_t>(y0_col)]);
    rows.push_back(row);
  }
  return rows;
}

double residual(const std::vector<double>& xs, const std::vector<double>& ys) {
  const int p = static_cast<int>(xs.size());
  double max_res = 0.0;
  for (int i = 0; i < p; ++i) {
    const int j = (i + 1) % p;
    double hx = 0.0;
    double hy = 0.0;
    henon(xs[static_cast<std::size_t>(i)], ys[static_cast<std::size_t>(i)], hx, hy);
    max_res = std::max(max_res, std::abs(hx - xs[static_cast<std::size_t>(j)]));
    max_res = std::max(max_res, std::abs(hy - ys[static_cast<std::size_t>(j)]));
  }
  return max_res;
}

double newton_step(int p, std::vector<double>& xs, std::vector<double>& ys) {
  const int n = 2 * p;
  double max_res = 0.0;
  std::vector<double> fv(static_cast<std::size_t>(n), 0.0);

  for (int i = 0; i < p; ++i) {
    const int j = (i + 1) % p;
    double hx = 0.0;
    double hy = 0.0;
    henon(xs[static_cast<std::size_t>(i)], ys[static_cast<std::size_t>(i)], hx, hy);
    fv[static_cast<std::size_t>(2 * i)] = hx - xs[static_cast<std::size_t>(j)];
    fv[static_cast<std::size_t>(2 * i + 1)] = hy - ys[static_cast<std::size_t>(j)];
    max_res = std::max(max_res, std::abs(fv[static_cast<std::size_t>(2 * i)]));
    max_res = std::max(max_res, std::abs(fv[static_cast<std::size_t>(2 * i + 1)]));
  }
  if (max_res < 1e-15) {
    return max_res;
  }

  std::vector<double> aug(static_cast<std::size_t>(n) * static_cast<std::size_t>(n + 1), 0.0);
  for (int i = 0; i < p; ++i) {
    Mat2 m = dh(xs[static_cast<std::size_t>(i)]);
    const int r = 2 * i;
    aug[static_cast<std::size_t>(r) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(2 * i)] = m.a00;
    aug[static_cast<std::size_t>(r) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(2 * i + 1)] = m.a01;
    aug[static_cast<std::size_t>(r + 1) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(2 * i)] = m.a10;
    aug[static_cast<std::size_t>(r + 1) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(2 * i + 1)] = m.a11;
    const int j = (i + 1) % p;
    aug[static_cast<std::size_t>(r) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(2 * j)] += -1.0;
    aug[static_cast<std::size_t>(r + 1) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(2 * j + 1)] += -1.0;
    aug[static_cast<std::size_t>(r) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(n)] =
        -fv[static_cast<std::size_t>(r)];
    aug[static_cast<std::size_t>(r + 1) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(n)] =
        -fv[static_cast<std::size_t>(r + 1)];
  }

  for (int col = 0; col < n; ++col) {
    int best = col;
    double bestv = std::abs(aug[static_cast<std::size_t>(col) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(col)]);
    for (int r = col + 1; r < n; ++r) {
      double v = std::abs(aug[static_cast<std::size_t>(r) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(col)]);
      if (v > bestv) {
        best = r;
        bestv = v;
      }
    }
    if (bestv < 1e-200) {
      return 1e30;
    }
    if (best != col) {
      for (int c = 0; c <= n; ++c) {
        std::swap(aug[static_cast<std::size_t>(col) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(c)],
                  aug[static_cast<std::size_t>(best) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(c)]);
      }
    }
    const double piv = aug[static_cast<std::size_t>(col) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(col)];
    for (int r = col + 1; r < n; ++r) {
      const double factor = aug[static_cast<std::size_t>(r) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(col)] / piv;
      for (int c = col; c <= n; ++c) {
        aug[static_cast<std::size_t>(r) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(c)] -=
            factor * aug[static_cast<std::size_t>(col) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(c)];
      }
    }
  }

  std::vector<double> delta(static_cast<std::size_t>(n), 0.0);
  for (int r = n - 1; r >= 0; --r) {
    double s = aug[static_cast<std::size_t>(r) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(n)];
    for (int c = r + 1; c < n; ++c) {
      s -= aug[static_cast<std::size_t>(r) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(c)] * delta[static_cast<std::size_t>(c)];
    }
    delta[static_cast<std::size_t>(r)] = s / aug[static_cast<std::size_t>(r) * static_cast<std::size_t>(n + 1) + static_cast<std::size_t>(r)];
  }

  const double damp = (max_res > 0.1) ? 0.5 : 1.0;
  for (int i = 0; i < p; ++i) {
    xs[static_cast<std::size_t>(i)] += damp * delta[static_cast<std::size_t>(2 * i)];
    ys[static_cast<std::size_t>(i)] += damp * delta[static_cast<std::size_t>(2 * i + 1)];
  }
  return max_res;
}

void initialize_bidir(double x0, double y0, int p, std::vector<double>& xs, std::vector<double>& ys) {
  xs.assign(static_cast<std::size_t>(p), 0.0);
  ys.assign(static_cast<std::size_t>(p), 0.0);
  const int fwd = p / 2;
  const int bwd = p - fwd - 1;
  xs[0] = x0;
  ys[0] = y0;
  for (int i = 1; i <= fwd; ++i) {
    henon(xs[static_cast<std::size_t>(i - 1)], ys[static_cast<std::size_t>(i - 1)],
          xs[static_cast<std::size_t>(i)], ys[static_cast<std::size_t>(i)]);
  }
  double bx = x0;
  double by = y0;
  for (int i = 0; i < bwd; ++i) {
    double px = 0.0;
    double py = 0.0;
    henon_inv(bx, by, px, py);
    xs[static_cast<std::size_t>(p - 1 - i)] = px;
    ys[static_cast<std::size_t>(p - 1 - i)] = py;
    bx = px;
    by = py;
  }
}

void initialize_forward(double x0, double y0, int p, std::vector<double>& xs, std::vector<double>& ys) {
  xs.assign(static_cast<std::size_t>(p), 0.0);
  ys.assign(static_cast<std::size_t>(p), 0.0);
  xs[0] = x0;
  ys[0] = y0;
  for (int i = 1; i < p; ++i) {
    henon(xs[static_cast<std::size_t>(i - 1)], ys[static_cast<std::size_t>(i - 1)],
          xs[static_cast<std::size_t>(i)], ys[static_cast<std::size_t>(i)]);
  }
}

bool run_newton(std::vector<double>& xs, std::vector<double>& ys, int p, int& iterations, double& final_residual) {
  iterations = 0;
  for (int iter = 0; iter < 60; ++iter) {
    const double step_res = newton_step(p, xs, ys);
    iterations = iter + 1;
    if (step_res < 1e-15) {
      break;
    }
    if (step_res > 1e10) {
      final_residual = residual(xs, ys);
      return false;
    }
  }
  final_residual = residual(xs, ys);
  return final_residual < 1e-12;
}

bool refine_orbit(double x0, double y0, int p, std::vector<double>& xs, std::vector<double>& ys, RefineMeta& meta) {
  initialize_bidir(x0, y0, p, xs, ys);
  meta.initial_residual = residual(xs, ys);
  if (run_newton(xs, ys, p, meta.primary_iters, meta.final_residual)) {
    return true;
  }
  meta.used_fallback = true;
  initialize_forward(x0, y0, p, xs, ys);
  if (run_newton(xs, ys, p, meta.fallback_iters, meta.final_residual)) {
    return true;
  }
  return false;
}

const char* rounding_name() {
  switch (fegetround()) {
    case FE_TONEAREST:
      return "FE_TONEAREST";
    case FE_UPWARD:
      return "FE_UPWARD";
    case FE_DOWNWARD:
      return "FE_DOWNWARD";
    case FE_TOWARDZERO:
      return "FE_TOWARDZERO";
    default:
      return "FE_UNKNOWN";
  }
}

int parse_mode(const std::string& mode) {
  if (mode == "nearest") {
    return FE_TONEAREST;
  }
  if (mode == "upward") {
    return FE_UPWARD;
  }
  if (mode == "downward") {
    return FE_DOWNWARD;
  }
  if (mode == "towardzero") {
    return FE_TOWARDZERO;
  }
  throw std::runtime_error("Unknown rounding mode: " + mode);
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 5 || std::string(argv[1]) != "--mode") {
    std::cerr << "Usage: rounding_scan --mode <nearest|upward|downward|towardzero> <input.tsv> <output.tsv>\n";
    return 1;
  }

  try {
    const int mode = parse_mode(argv[2]);
    if (fesetround(mode) != 0) {
      throw std::runtime_error("fesetround failed");
    }
    const auto rows = load_rows(argv[3]);
    std::ofstream out(argv[4]);
    if (!out.is_open()) {
      throw std::runtime_error(std::string("Cannot open output file: ") + argv[4]);
    }

    out << "row_id\tperiod\tseed_x0\tseed_y0\tround_mode\tstatus\tmethod\tprimary_iters\tfallback_iters\tinitial_residual\tfinal_residual\n";
    out << std::setprecision(17);

    int ok = 0;
    int fail = 0;
    for (const auto& row : rows) {
      std::vector<double> xs;
      std::vector<double> ys;
      RefineMeta meta;
      const bool refined = refine_orbit(row.x0, row.y0, row.period, xs, ys, meta);
      if (refined) {
        ++ok;
      } else {
        ++fail;
      }
      out << row.row_id << '\t'
          << row.period << '\t'
          << row.x0 << '\t'
          << row.y0 << '\t'
          << rounding_name() << '\t'
          << (refined ? "OK" : "NT_FAIL") << '\t'
          << (meta.used_fallback ? "forward_fallback" : "bidir") << '\t'
          << meta.primary_iters << '\t'
          << meta.fallback_iters << '\t'
          << meta.initial_residual << '\t'
          << meta.final_residual << '\n';
    }

    std::cerr << "round_mode=" << rounding_name() << "\n";
    std::cerr << "processed=" << rows.size() << "\n";
    std::cerr << "ok=" << ok << "\n";
    std::cerr << "nt_fail=" << fail << "\n";
    return 0;
  } catch (const std::exception& ex) {
    std::cerr << "ERROR: " << ex.what() << '\n';
    return 1;
  }
}
