#include <capd/capdlib.h>

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using capd::interval;

namespace {

constexpr double A = 1.4;
constexpr double B = 0.3;
const interval IA(1.4);
const interval IB(0.3);
constexpr double BOX_RADII[] = {1e-10, 1e-9, 1e-8, 1e-7, 1e-6};

struct Mat2 {
  double a00, a01, a10, a11;
};

struct IMat2 {
  interval a00, a01, a10, a11;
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

struct CertResult {
  std::string certify_status = "NOT_RUN";
  std::string fail_reason;
  double radius = 0.0;
  interval trace = interval(0.0);
  double trace_width = 0.0;
  interval lam_u_abs = interval(0.0);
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

IMat2 dh_iv(const interval& x) {
  return {interval(-2.0) * IA * x, interval(1.0), IB, interval(0.0)};
}

IMat2 matmul(const IMat2& a, const IMat2& b) {
  return {a.a00 * b.a00 + a.a01 * b.a10, a.a00 * b.a01 + a.a01 * b.a11,
          a.a10 * b.a00 + a.a11 * b.a10, a.a10 * b.a01 + a.a11 * b.a11};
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

bool multishooting_krawczyk(const std::vector<double>& xs,
                            const std::vector<double>& ys,
                            int p,
                            double box_radius,
                            std::vector<interval>& ix_out,
                            std::vector<interval>& iy_out) {
  ix_out.resize(static_cast<std::size_t>(p));
  iy_out.resize(static_cast<std::size_t>(p));
  const int n = 2 * p;

  capd::DVector fv(n);
  capd::DMatrix df_d(n, n);
  df_d.clear();
  for (int i = 0; i < p; ++i) {
    const int j = (i + 1) % p;
    const double hx = 1.0 - A * xs[static_cast<std::size_t>(i)] * xs[static_cast<std::size_t>(i)] +
                      ys[static_cast<std::size_t>(i)];
    const double hy = B * xs[static_cast<std::size_t>(i)];
    const int r = 2 * i;
    const int c = 2 * i;
    df_d[r][c] = -2.0 * A * xs[static_cast<std::size_t>(i)];
    df_d[r][c + 1] = 1.0;
    df_d[r + 1][c] = B;
    df_d[r + 1][c + 1] = 0.0;
    const int cj = 2 * j;
    df_d[r][cj] += -1.0;
    df_d[r + 1][cj + 1] += -1.0;
    fv[r] = hx - xs[static_cast<std::size_t>(j)];
    fv[r + 1] = hy - ys[static_cast<std::size_t>(j)];
  }

  capd::DMatrix cmat(n, n);
  try {
    cmat = capd::matrixAlgorithms::gaussInverseMatrix(df_d);
  } catch (...) {
    return false;
  }

  capd::DVector corr = cmat * fv;
  std::vector<double> yx(static_cast<std::size_t>(p));
  std::vector<double> yy(static_cast<std::size_t>(p));
  for (int i = 0; i < p; ++i) {
    yx[static_cast<std::size_t>(i)] = xs[static_cast<std::size_t>(i)] - corr[2 * i];
    yy[static_cast<std::size_t>(i)] = ys[static_cast<std::size_t>(i)] - corr[2 * i + 1];
  }

  capd::IVector yv(n), xv(n);
  for (int i = 0; i < p; ++i) {
    yv[2 * i] = interval(yx[static_cast<std::size_t>(i)]);
    yv[2 * i + 1] = interval(yy[static_cast<std::size_t>(i)]);
    xv[2 * i] = interval(yx[static_cast<std::size_t>(i)] - box_radius, yx[static_cast<std::size_t>(i)] + box_radius);
    xv[2 * i + 1] = interval(yy[static_cast<std::size_t>(i)] - box_radius, yy[static_cast<std::size_t>(i)] + box_radius);
  }

  capd::IMatrix df_iv(n, n);
  df_iv.clear();
  for (int i = 0; i < p; ++i) {
    IMat2 m = dh_iv(xv[2 * i]);
    const int r = 2 * i;
    const int c = 2 * i;
    df_iv[r][c] = m.a00;
    df_iv[r][c + 1] = m.a01;
    df_iv[r + 1][c] = m.a10;
    df_iv[r + 1][c + 1] = m.a11;
    const int j = (i + 1) % p;
    const int cj = 2 * j;
    df_iv[r][cj] = df_iv[r][cj] + interval(-1.0);
    df_iv[r + 1][cj + 1] = df_iv[r + 1][cj + 1] + interval(-1.0);
  }

  capd::IMatrix c_iv(n, n);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      c_iv[i][j] = interval(cmat[i][j]);
    }
  }

  capd::IMatrix cdf = c_iv * df_iv;
  capd::IMatrix tmat(n, n);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      tmat[i][j] = ((i == j) ? interval(1.0) : interval(0.0)) - cdf[i][j];
    }
  }

  capd::IVector kval = yv + tmat * (xv - yv);
  for (int i = 0; i < n; ++i) {
    if (kval[i].leftBound() <= xv[i].leftBound() || kval[i].rightBound() >= xv[i].rightBound()) {
      return false;
    }
  }

  for (int i = 0; i < p; ++i) {
    ix_out[static_cast<std::size_t>(i)] = kval[2 * i];
    iy_out[static_cast<std::size_t>(i)] = kval[2 * i + 1];
  }
  return true;
}

CertResult certify_ok_row(const std::vector<double>& xs, const std::vector<double>& ys, int p) {
  CertResult result;
  std::vector<interval> ix;
  std::vector<interval> iy;
  for (double radius : BOX_RADII) {
    if (!multishooting_krawczyk(xs, ys, p, radius, ix, iy)) {
      continue;
    }

    IMat2 jac = {interval(1.0), interval(0.0), interval(0.0), interval(1.0)};
    for (int k = 0; k < p; ++k) {
      jac = matmul(dh_iv(ix[static_cast<std::size_t>(k)]), jac);
    }
    const interval trace = jac.a00 + jac.a11;
    const double trace_width = trace.rightBound() - trace.leftBound();
    const interval exact_det = power(interval(-B), p);
    const interval disc = trace * trace - interval(4.0) * exact_det;
    if (disc.leftBound() <= 0.0) {
      result.certify_status = "CERT_FAIL";
      result.fail_reason = "disc<=0";
      result.radius = radius;
      result.trace = trace;
      result.trace_width = trace_width;
      return result;
    }

    const interval sqrt_disc = sqrt(disc);
    const interval lam1 = capd::abs((trace + sqrt_disc) / interval(2.0));
    const interval lam2 = capd::abs((trace - sqrt_disc) / interval(2.0));
    interval lam_u_abs;
    if (lam1.leftBound() >= lam2.rightBound()) {
      lam_u_abs = lam1;
    } else if (lam2.leftBound() >= lam1.rightBound()) {
      lam_u_abs = lam2;
    } else {
      const interval abs_tr = capd::abs(trace);
      lam_u_abs = (abs_tr + sqrt_disc) / interval(2.0);
    }

    result.radius = radius;
    result.trace = trace;
    result.trace_width = trace_width;
    result.lam_u_abs = lam_u_abs;
    if (lam_u_abs.leftBound() > 1.0) {
      result.certify_status = "CERTIFIED";
      result.fail_reason.clear();
    } else {
      result.certify_status = "CERT_FAIL";
      result.fail_reason = "|lam_u|_lb<=1";
    }
    return result;
  }

  result.certify_status = "KR_FAIL";
  result.fail_reason = "no radius yielded Krawczyk inclusion";
  return result;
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

}  // namespace

int main(int argc, char** argv) {
  bool reset_before_row = false;
  bool reset_after_certify = false;
  std::vector<std::string> positional;
  for (int i = 1; i < argc; ++i) {
    std::string arg = argv[i];
    if (arg == "--reset-nearest-before-row") {
      reset_before_row = true;
    } else if (arg == "--reset-nearest-after-certify") {
      reset_after_certify = true;
    } else {
      positional.push_back(arg);
    }
  }
  if (positional.size() != 2) {
    std::cerr << "Usage: monolithic_probe [--reset-nearest-before-row] [--reset-nearest-after-certify] <input.tsv> <output.tsv>\n";
    return 1;
  }

  try {
    const auto rows = load_rows(positional[0]);
    std::ofstream out(positional[1]);
    if (!out.is_open()) {
      throw std::runtime_error("Cannot open output file: " + positional[1]);
    }
    out << "row_id\tperiod\tseed_x0\tseed_y0\tround_before_row\trefine_status\trefine_method\tprimary_iters\tfallback_iters\tinitial_residual\tfinal_residual\tround_after_refine\tcertify_status\tkrawczyk_radius\tfail_reason\ttrace_lo\ttrace_hi\ttrace_width\tlam_u_lo\tlam_u_hi\tround_after_certify\n";
    out << std::setprecision(17);

    std::cerr << "initial_round_mode=" << rounding_name() << "\n";

    for (const auto& row : rows) {
      if (reset_before_row && fesetround(FE_TONEAREST) != 0) {
        throw std::runtime_error("fesetround(FE_TONEAREST) failed before row");
      }
      const std::string round_before = rounding_name();

      std::vector<double> xs;
      std::vector<double> ys;
      RefineMeta meta;
      const bool refine_ok = refine_orbit(row.x0, row.y0, row.period, xs, ys, meta);
      const std::string round_after_refine = rounding_name();

      CertResult cert;
      if (!refine_ok) {
        cert.certify_status = "NT_FAIL";
        cert.fail_reason = "refine failed";
      } else {
        cert = certify_ok_row(xs, ys, row.period);
      }
      const std::string round_after_certify = rounding_name();
      if (reset_after_certify && fesetround(FE_TONEAREST) != 0) {
        throw std::runtime_error("fesetround(FE_TONEAREST) failed after certify");
      }

      out << row.row_id << '\t'
          << row.period << '\t'
          << row.x0 << '\t'
          << row.y0 << '\t'
          << round_before << '\t'
          << (refine_ok ? "OK" : "NT_FAIL") << '\t'
          << (meta.used_fallback ? "forward_fallback" : "bidir") << '\t'
          << meta.primary_iters << '\t'
          << meta.fallback_iters << '\t'
          << meta.initial_residual << '\t'
          << meta.final_residual << '\t'
          << round_after_refine << '\t'
          << cert.certify_status << '\t';
      if (cert.radius > 0.0) {
        out << cert.radius;
      }
      out << '\t' << cert.fail_reason << '\t';
      if (cert.certify_status == "CERTIFIED" || cert.certify_status == "CERT_FAIL") {
        out << cert.trace.leftBound() << '\t'
            << cert.trace.rightBound() << '\t'
            << cert.trace_width << '\t'
            << cert.lam_u_abs.leftBound() << '\t'
            << cert.lam_u_abs.rightBound();
      } else {
        out << "\t\t\t\t";
      }
      out << '\t' << round_after_certify << '\n';
    }

    std::cerr << "final_round_mode=" << rounding_name() << "\n";
    std::cerr << "processed=" << rows.size() << "\n";
    return 0;
  } catch (const std::exception& ex) {
    std::cerr << "ERROR: " << ex.what() << '\n';
    return 1;
  }
}
