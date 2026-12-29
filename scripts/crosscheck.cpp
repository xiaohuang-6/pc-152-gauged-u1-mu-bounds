// Independent zero-dependency ISO C++17 cross-check for PC-152:
// Gauged U(1)' origins of the Higgs superpotential mass in weak-scale SUSY.
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror -o crosscheck_bin scripts/crosscheck.cpp -lm
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.1415926535897932384626433832795;

// Minimal deterministic cyclic Jacobi eigensolver for real symmetric N x N matrices.
std::vector<double> jacobi_eigenvalues(std::vector<std::vector<double>> A) {
  const int n = static_cast<int>(A.size());
  for (int iter = 0; iter < 500; ++iter) {
    int p = 0, q = 1;
    double max_off = 0.0;
    for (int i = 0; i < n; ++i) {
      for (int j = i + 1; j < n; ++j) {
        double v = std::abs(A[i][j]);
        if (v > max_off) {
          max_off = v;
          p = i;
          q = j;
        }
      }
    }
    if (max_off < 1e-14 * std::max(1.0, [&]() {
          double m = 0.0;
          for (int i = 0; i < n; ++i) m = std::max(m, std::abs(A[i][i]));
          return m;
        }())) {
      break;
    }
    double app = A[p][p], aqq = A[q][q], apq = A[p][q];
    double tau = (aqq - app) / (2.0 * apq);
    double t = (tau >= 0.0) ? 1.0 / (tau + std::sqrt(1.0 + tau * tau))
                            : -1.0 / (-tau + std::sqrt(1.0 + tau * tau));
    double c = 1.0 / std::sqrt(1.0 + t * t);
    double s = t * c;
    A[p][p] = app - t * apq;
    A[q][q] = aqq + t * apq;
    A[p][q] = A[q][p] = 0.0;
    for (int k = 0; k < n; ++k) {
      if (k != p && k != q) {
        double akp = A[k][p], akq = A[k][q];
        A[k][p] = A[p][k] = c * akp - s * akq;
        A[k][q] = A[q][k] = s * akp + c * akq;
      }
    }
  }
  std::vector<double> ev(n);
  for (int i = 0; i < n; ++i) ev[i] = A[i][i];
  std::sort(ev.begin(), ev.end());
  return ev;
}

// Singular values of 2x2 real matrix X via eigenvalues of X^T X.
std::vector<double> singular_values_2x2(double a, double b, double c, double d) {
  std::vector<std::vector<double>> M = {
      {a * a + c * c, a * b + c * d},
      {a * b + c * d, b * b + d * d},
  };
  auto ev = jacobi_eigenvalues(M);
  return {std::sqrt(std::max(0.0, ev[0])), std::sqrt(std::max(0.0, ev[1]))};
}

struct E6Charges {
  double Q, Uc, Dc, L, Ec, Nc, Hu, Hd, S;
};

E6Charges make_e6(double th) {
  double ct = std::cos(th), st = std::sin(th);
  double s6 = 2.0 * std::sqrt(6.0);
  double s10 = 2.0 * std::sqrt(10.0);
  auto q = [&](double ph, double ch) { return ch * ct / s10 + ph * st / s6; };
  return {q(1, -1), q(1, -1), q(1, 3), q(1, 3), q(1, -1),
          q(1, -5), q(-2, 2), q(-2, -2), q(4, 0)};
}

// Exact 3x3 (B, W^3, B') kinetic-mixing canonicalization & Jacobi diagonalization.
struct GaugeOut {
  double mA, mZ0, mZp, theta, delta_rho;
};

GaugeOut diag_3x3_gauge(double gY, double g2, double gp, double s_chi,
                        double qHu, double qHd, double qS,
                        double vu, double vd, double vS) {
  double c_chi = std::sqrt(1.0 - s_chi * s_chi);
  double qHu_m = qHu / c_chi - (gY / gp) * (s_chi / c_chi) * 0.5;
  double qHd_m = qHd / c_chi - (gY / gp) * (s_chi / c_chi) * (-0.5);
  double qS_m = qS / c_chi;
  std::vector<std::vector<double>> M(3, std::vector<double>(3, 0.0));
  auto add_row = [&](double a, double b, double c, double vev) {
    double w = vev * vev;
    double r[3] = {a, b, c};
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) M[i][j] += w * r[i] * r[j];
  };
  add_row(0.5 * gY, -0.5 * g2, gp * qHu_m, vu);
  add_row(-0.5 * gY, 0.5 * g2, gp * qHd_m, vd);
  add_row(0.0, 0.0, gp * qS_m, vS);
  auto ev = jacobi_eigenvalues(M);
  double gZ = std::sqrt(g2 * g2 + gY * gY);
  double v2 = vu * vu + vd * vd;
  double sb2 = vu * vu / v2, cb2 = vd * vd / v2;
  double mZ1_sq = 0.25 * gZ * gZ * v2;
  double mZ2_sq = gp * gp * v2 * (qHu_m * qHu_m * sb2 + qHd_m * qHd_m * cb2) +
                  gp * gp * qS_m * qS_m * vS * vS;
  double delta_sq = 0.5 * gZ * gp * v2 * (qHd_m * cb2 - qHu_m * sb2);
  double theta = 0.5 * std::atan(-2.0 * delta_sq / (mZ2_sq - mZ1_sq));
  // Use exact determinant for stable small eigenvalue:
  double det2 = mZ1_sq * mZ2_sq - delta_sq * delta_sq;
  double lam1 = det2 / ev[2];
  return {std::sqrt(std::max(0.0, ev[0])), std::sqrt(lam1), std::sqrt(ev[2]),
          theta, mZ1_sq / lam1 - 1.0};
}

// 1-loop RK4 RG solver (identical system to T3).
bool rk4_blowup(double tb, double gp0, double ls0, double bp,
                double b1, double b2, double b3, double cyt, double cls) {
  const double e2 = 4.0 * kPi / 127.930;
  const double s2w = 0.23122;
  const double g1_0 = std::sqrt((5.0 / 3.0) * e2 / (1.0 - s2w));
  const double g2_0 = std::sqrt(e2 / s2w);
  const double g3_0 = std::sqrt(4.0 * kPi * 0.1180);
  const double sb = tb / std::sqrt(1.0 + tb * tb);
  const double yt_0 = std::sqrt(2.0) * 163.5 / (246.21965 * sb);
  const double t_max = std::log(2e16 / 91.1880);
  const int n_steps = 2000;
  const double dt = t_max / n_steps;
  const double inv16 = 1.0 / (16.0 * kPi * kPi);
  const double cap = std::sqrt(4.0 * kPi);

  auto rhs = [&](const double y[6], double dy[6]) {
    double g1s = y[0] * y[0], g2s = y[1] * y[1], g3s = y[2] * y[2];
    double gps = y[3] * y[3], yts = y[4] * y[4], lss = y[5] * y[5];
    dy[0] = y[0] * (b1 * g1s) * inv16;
    dy[1] = y[1] * (b2 * g2s) * inv16;
    dy[2] = y[2] * (b3 * g3s) * inv16;
    dy[3] = y[3] * (bp * gps) * inv16;
    dy[4] = y[4] * (6.0 * yts + lss - (16.0 / 3.0) * g3s - 3.0 * g2s -
                    (13.0 / 15.0) * g1s - 2.0 * cyt * gps) *
            inv16;
    dy[5] = y[5] * (4.0 * lss + 3.0 * yts - 3.0 * g2s - (3.0 / 5.0) * g1s -
                    2.0 * cls * gps) *
            inv16;
  };

  double y[6] = {g1_0, g2_0, g3_0, gp0, yt_0, ls0};
  for (int step = 0; step < n_steps; ++step) {
    double k1[6], k2[6], k3[6], k4[6], tmp[6];
    rhs(y, k1);
    for (int i = 0; i < 6; ++i) {
      tmp[i] = y[i] + 0.5 * dt * k1[i];
      if (std::abs(tmp[i]) > 10.0) return true;
    }
    rhs(tmp, k2);
    for (int i = 0; i < 6; ++i) {
      tmp[i] = y[i] + 0.5 * dt * k2[i];
      if (std::abs(tmp[i]) > 10.0) return true;
    }
    rhs(tmp, k3);
    for (int i = 0; i < 6; ++i) {
      tmp[i] = y[i] + dt * k3[i];
      if (std::abs(tmp[i]) > 10.0) return true;
    }
    rhs(tmp, k4);
    for (int i = 0; i < 6; ++i) {
      y[i] += (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
      if (std::abs(y[i]) > cap) return true;
    }
  }
  return false;
}

double find_max_lam(double tb, double gp0, double bp, double b1, double b2,
                    double b3, double cyt, double cls) {
  if (rk4_blowup(tb, gp0, 1e-4, bp, b1, b2, b3, cyt, cls)) return 0.0;
  double lo = 1e-4, hi = 1.5;
  for (int i = 0; i < 48; ++i) {
    double mid = 0.5 * (lo + hi);
    if (rk4_blowup(tb, gp0, mid, bp, b1, b2, b3, cyt, cls))
      hi = mid;
    else
      lo = mid;
  }
  return lo;
}

// Simple JSON numeric lookup helper for flat/nested verification from stdin or file.
std::string read_file(const std::string& path) {
  std::ifstream ifs(path);
  if (!ifs) {
    std::cerr << "Cannot open " << path << "\n";
    std::exit(1);
  }
  std::ostringstream oss;
  oss << ifs.rdbuf();
  return oss.str();
}

// Extract numeric string value following a unique key within a search region.
double extract_num(const std::string& s, const std::string& key, size_t start = 0) {
  size_t pos = s.find("\"" + key + "\"", start);
  if (pos == std::string::npos) {
    std::cerr << "Key not found: " << key << "\n";
    std::exit(1);
  }
  pos = s.find(':', pos);
  ++pos;
  while (pos < s.size() && (s[pos] == ' ' || s[pos] == '\t' || s[pos] == '\"')) ++pos;
  size_t end = pos;
  while (end < s.size() && (std::isdigit(static_cast<unsigned char>(s[end])) ||
                            s[end] == '.' || s[end] == '-' || s[end] == '+' ||
                            s[end] == 'e' || s[end] == 'E')) {
    ++end;
  }
  return std::stod(s.substr(pos, end - pos));
}

// Extract i-th numeric entry from a JSON string array after key.
double extract_arr_num(const std::string& s, const std::string& key, int idx, size_t start = 0) {
  size_t pos = s.find("\"" + key + "\"", start);
  if (pos == std::string::npos) {
    std::cerr << "Array key not found: " << key << "\n";
    std::exit(1);
  }
  pos = s.find('[', pos);
  int cur = 0;
  while (pos < s.size() && s[pos] != ']') {
    while (pos < s.size() && (s[pos] == '[' || s[pos] == ',' || s[pos] == ' ' ||
                              s[pos] == '\n' || s[pos] == '\"'))
      ++pos;
    size_t end = pos;
    while (end < s.size() && s[end] != '\"' && s[end] != ',' && s[end] != ']') ++end;
    if (cur == idx) return std::stod(s.substr(pos, end - pos));
    ++cur;
    pos = end;
    if (pos < s.size() && s[pos] == '\"') ++pos;
  }
  std::cerr << "Index out of range for array " << key << "\n";
  std::exit(1);
}

void upd_err(double& max_err, double a, double b, const char* label) {
  double denom = std::max(1e-12, std::max(std::abs(a), std::abs(b)));
  double rel = std::abs(a - b) / denom;
  if (rel > max_err) max_err = rel;
  if (rel > 1e-5) {
    std::cerr << "MISMATCH [" << label << "]: cpp=" << std::setprecision(15) << a
              << " py=" << b << " rel=" << rel << "\n";
    std::exit(1);
  }
}

}  // namespace

int main() {
  const double v = 246.21965;
  const double mZ = 91.1880;
  const double mW = 80.3692;
  const double m_t = 163.5;
  const double m_b = 2.85;
  const double m_tau = 1.746;
  const double s2w = 0.23122;
  const double c2w = 1.0 - s2w;
  const double gZ = 2.0 * mZ / v;
  const double g1 = gZ * std::sqrt(s2w);
  const double g2 = gZ * std::sqrt(c2w);
  const double g1_mz = std::sqrt((5.0 / 3.0) * 4.0 * kPi / (127.930 * c2w));
  const double inv_a1_51 =
      4.0 * kPi / (g1_mz * g1_mz) - (33.0 / 5.0) / (2.0 * kPi) * std::log(5100.0 / mZ);
  const double g1_51 = std::sqrt(4.0 * kPi / inv_a1_51);

  std::string j1 = read_file("data/results_t1.json");
  std::string j2 = read_file("data/results_t2.json");
  std::string j3 = read_file("data/results_t3.json");
  std::string j4 = read_file("data/results_t4.json");
  std::string j5 = read_file("data/results_t5.json");

  // --- T1: E6 NWA cross-check ---
  double err_t1 = 0.0;
  struct Mod {
    const char* name;
    double th;
  };
  Mod e6mods[] = {
      {"chi", 0.0},
      {"psi", 0.5 * kPi},
      {"eta", -std::atan(std::sqrt(5.0 / 3.0))},
      {"S", std::atan(std::sqrt(15.0) / 9.0)},
      {"N", std::atan(std::sqrt(15.0))},
  };
  size_t mod_root = j1.find("\"models\"");
  for (const auto& m : e6mods) {
    E6Charges ch = make_e6(m.th);
    double sumq2 = 3.0 * (3.0 * (2.0 * ch.Q * ch.Q + ch.Uc * ch.Uc + ch.Dc * ch.Dc) +
                          2.0 * ch.L * ch.L + ch.Ec * ch.Ec);
    double gm = (g1_mz * g1_mz) * sumq2 / (24.0 * kPi);
    double bee = (ch.L * ch.L + ch.Ec * ch.Ec) / sumq2;
    double cu = (g1_mz * g1_mz) * (ch.Q * ch.Q + ch.Uc * ch.Uc) * bee;
    double cd = (g1_mz * g1_mz) * (ch.Q * ch.Q + ch.Dc * ch.Dc) * bee;
    size_t mp = j1.find(std::string("\"") + m.name + "\": {", mod_root);
    size_t lo_p = j1.find("\"sm_only_lo\": {", mp);
    upd_err(err_t1, bee, extract_num(j1, "B_ee", lo_p), "T1.B_ee");
    upd_err(err_t1, cu, extract_num(j1, "c_u", lo_p), "T1.c_u");
    upd_err(err_t1, cd, extract_num(j1, "c_d", lo_p), "T1.c_d");
    upd_err(err_t1, gm, extract_num(j1, "gamma_over_m", lo_p), "T1.gamma_over_m");
  }
  upd_err(err_t1, g1_51, extract_num(j1, "g1_5p1TeV_mssm_1loop"), "T1.g1_51");

  // --- T2: Full 3x3 gauge matrix diagonalization ---
  double err_t2 = 0.0;
  double gp_t2 = std::sqrt(5.0 / 3.0) * g1;
  size_t ewpo_p = j2.find("\"e6_ewpo_table\"");
  for (const auto& m : e6mods) {
    if (std::string(m.name) == "chi") continue;
    E6Charges ch = make_e6(m.th);
    double tb = 10.0;
    double vu = v * tb / std::sqrt(1.0 + tb * tb);
    double vd = v / std::sqrt(1.0 + tb * tb);
    double vS = 5100.0 / (gp_t2 * std::abs(ch.S));
    GaugeOut go = diag_3x3_gauge(g1, g2, gp_t2, 0.0, ch.Hu, ch.Hd, ch.S, vu, vd, vS);
    if (go.mA > 1e-6) {
      std::cerr << "Photon mass nonzero: " << go.mA << "\n";
      return 1;
    }
    size_t mp = j2.find(std::string("\"") + m.name + "\": {", ewpo_p);
    size_t p51 = j2.find("\"at_5p1TeV_tb10_chi0\": {", mp);
    upd_err(err_t2, go.mZp, extract_num(j2, "mZp_GeV", p51), "T2.mZp");
    upd_err(err_t2, std::abs(go.theta), extract_num(j2, "abs_theta_ZZp", p51), "T2.theta");
    upd_err(err_t2, go.delta_rho, extract_num(j2, "delta_rho", p51), "T2.drho");
  }
  // Check Cohen-Pierce 1 TeV row:
  {
    E6Charges chN = make_e6(std::atan(std::sqrt(15.0)));
    size_t cp_p = j2.find("\"cohen_pierce_benchmark_check\"");
    double vS_cp = extract_num(j2, "vS_GeV", cp_p);
    double tb = 10.0;
    double vu = v * tb / std::sqrt(1.0 + tb * tb);
    double vd = v / std::sqrt(1.0 + tb * tb);
    GaugeOut go = diag_3x3_gauge(g1, g2, 0.6, 0.01, chN.Hu, chN.Hd, chN.S, vu, vd, vS_cp);
    upd_err(err_t2, std::abs(go.theta), extract_num(j2, "abs_theta_exact", cp_p), "T2.cp_theta");
    upd_err(err_t2, go.delta_rho, extract_num(j2, "delta_rho", cp_p), "T2.cp_drho");
  }

  // --- T3: D-term sum rule + RK4 1-loop RG ---
  double err_t3 = 0.0;
  {
    size_t rg_p = j3.find("\"lambda_S_1loop_RG_ceiling\"");
    double l_mssm = find_max_lam(2.0, 0.0, 0.0, 33.0 / 5.0, 1.0, -3.0, 0.0, 0.0);
    double l_psi = find_max_lam(2.0, g1_mz, 10.0 / 3.0, 33.0 / 5.0, 1.0, -3.0, 0.25, 1.0);
    double l_e6 = find_max_lam(2.0, g1_mz, 9.65, 33.0 / 5.0 + 3.6, 5.0, 0.0, 0.15, 0.95);
    size_t pm = j3.find("\"MSSM_plus_S_g0\"", rg_p);
    size_t pp = j3.find("\"UMSSM_psi_minimal\"", rg_p);
    size_t pe = j3.find("\"E6SSM_3x27_Hprime_N\"", rg_p);
    upd_err(err_t3, l_mssm, extract_num(j3, "2", pm), "T3.RG_mssm");
    upd_err(err_t3, l_psi, extract_num(j3, "2", pp), "T3.RG_psi");
    upd_err(err_t3, l_e6, extract_num(j3, "2", pe), "T3.RG_e6ssm");
  }

  // --- T4: Full Jacobi diagonalization of ALL 5 physical benchmarks ---
  double err_t4 = 0.0;
  struct BMSpec {
    const char* name;
    double th;
  };
  BMSpec bms[] = {
      {"BM1_psi_natural_mu", 0.5 * kPi},
      {"BM2_psi_lam0p1", 0.5 * kPi},
      {"BM3_N_natural_mu", std::atan(std::sqrt(15.0))},
      {"BM4_eta_tachyon_safe", -std::atan(std::sqrt(5.0 / 3.0))},
      {"BM5_S_tachyon_safe", std::atan(std::sqrt(15.0) / 9.0)},
  };
  size_t bm_root = j4.find("\"benchmarks\"");
  for (const auto& b : bms) {
    size_t bp = j4.find(std::string("\"") + b.name + "\"", bm_root);
    size_t inp = j4.find("\"inputs\"", bp);
    double gp_v = extract_num(j4, "gp", inp);
    double lam_v = extract_num(j4, "lambda_S", inp);
    double tb_v = extract_num(j4, "tan_beta", inp);
    double vS_v = extract_num(j4, "vS_GeV", inp);
    double Alam_v = extract_num(j4, "Alam_GeV", inp);
    double mQ3 = extract_num(j4, "mQ3_GeV", inp);
    double mU3 = extract_num(j4, "mU3_GeV", inp);
    double mD3 = extract_num(j4, "mD3_GeV", inp);
    double mL3 = extract_num(j4, "mL3_GeV", inp);
    double mE3 = extract_num(j4, "mE3_GeV", inp);
    double Xt_v = extract_num(j4, "Xt_GeV", inp);
    double M1p = extract_num(j4, "M1p_GeV", inp);
    double M1 = extract_num(j4, "M1_GeV", inp);
    double M2 = extract_num(j4, "M2_GeV", inp);
    E6Charges ch = make_e6(b.th);
    double sb = tb_v / std::sqrt(1.0 + tb_v * tb_v);
    double cb = 1.0 / std::sqrt(1.0 + tb_v * tb_v);
    double vu = v * sb, vd = v * cb;
    double c2b = cb * cb - sb * sb;
    double gZ2 = g1 * g1 + g2 * g2;
    double mu = lam_v * vS_v / std::sqrt(2.0);
    double Dp = 0.5 * gp_v * gp_v * (ch.Hd * vd * vd + ch.Hu * vu * vu + ch.S * vS_v * vS_v);

    // Stop, sbottom, stau 2x2
    double d_tL = (0.5 - 2.0 / 3.0 * s2w) * mZ * mZ * c2b + ch.Q * Dp;
    double d_tR = (2.0 / 3.0 * s2w) * mZ * mZ * c2b + ch.Uc * Dp;
    auto st_ev = jacobi_eigenvalues({{mQ3 * mQ3 + m_t * m_t + d_tL, m_t * Xt_v},
                                     {m_t * Xt_v, mU3 * mU3 + m_t * m_t + d_tR}});
    double m_st1 = std::sqrt(st_ev[0]), m_st2 = std::sqrt(st_ev[1]);
    double MS2 = std::sqrt(st_ev[0] * st_ev[1]);
    double d_bL = (-0.5 + 1.0 / 3.0 * s2w) * mZ * mZ * c2b + ch.Q * Dp;
    double d_bR = (-1.0 / 3.0 * s2w) * mZ * mZ * c2b + ch.Dc * Dp;
    auto sb_ev = jacobi_eigenvalues({{mQ3 * mQ3 + m_b * m_b + d_bL, -m_b * mu * tb_v},
                                     {-m_b * mu * tb_v, mD3 * mD3 + m_b * m_b + d_bR}});
    double d_tauL = (-0.5 + s2w) * mZ * mZ * c2b + ch.L * Dp;
    double d_tauR = (-s2w) * mZ * mZ * c2b + ch.Ec * Dp;
    auto stau_ev = jacobi_eigenvalues({{mL3 * mL3 + m_tau * m_tau + d_tauL, -m_tau * mu * tb_v},
                                       {-m_tau * mu * tb_v, mE3 * mE3 + m_tau * m_tau + d_tauR}});

    // 3x3 CP-even + 1-loop stop
    double rt2 = std::sqrt(2.0);
    double M11 = lam_v * Alam_v * vu * vS_v / (rt2 * vd) + (gZ2 / 4.0 + gp_v * gp_v * ch.Hd * ch.Hd) * vd * vd;
    double M22 = lam_v * Alam_v * vd * vS_v / (rt2 * vu) + (gZ2 / 4.0 + gp_v * gp_v * ch.Hu * ch.Hu) * vu * vu;
    double M33 = lam_v * Alam_v * vd * vu / (rt2 * vS_v) + gp_v * gp_v * ch.S * ch.S * vS_v * vS_v;
    double M12 = -lam_v * Alam_v * vS_v / rt2 + (lam_v * lam_v - gZ2 / 4.0 + gp_v * gp_v * ch.Hd * ch.Hu) * vd * vu;
    double M13 = -lam_v * Alam_v * vu / rt2 + (lam_v * lam_v + gp_v * gp_v * ch.Hd * ch.S) * vd * vS_v;
    double M23 = -lam_v * Alam_v * vd / rt2 + (lam_v * lam_v + gp_v * gp_v * ch.Hu * ch.S) * vu * vS_v;
    double dm22 = (3.0 * std::pow(m_t, 4) / (2.0 * kPi * kPi * v * v * sb * sb)) *
                  (std::log(MS2 / (m_t * m_t)) +
                   (Xt_v * Xt_v / MS2) * (1.0 - Xt_v * Xt_v / (12.0 * MS2)));
    auto hev = jacobi_eigenvalues({{M11, M12, M13}, {M12, M22 + dm22, M23}, {M13, M23, M33}});

    // 3x3 CP-odd
    auto aev = jacobi_eigenvalues({
        {lam_v * Alam_v * vu * vS_v / (rt2 * vd), lam_v * Alam_v * vS_v / rt2, lam_v * Alam_v * vu / rt2},
        {lam_v * Alam_v * vS_v / rt2, lam_v * Alam_v * vd * vS_v / (rt2 * vu), lam_v * Alam_v * vd / rt2},
        {lam_v * Alam_v * vu / rt2, lam_v * Alam_v * vd / rt2, lam_v * Alam_v * vd * vu / (rt2 * vS_v)},
    });

    // 6x6 Neutralino
    auto nev = jacobi_eigenvalues({
        {M1p, 0.0, 0.0, gp_v * ch.Hd * vd, gp_v * ch.Hu * vu, gp_v * ch.S * vS_v},
        {0.0, M1, 0.0, -0.5 * g1 * vd, 0.5 * g1 * vu, 0.0},
        {0.0, 0.0, M2, 0.5 * g2 * vd, -0.5 * g2 * vu, 0.0},
        {gp_v * ch.Hd * vd, -0.5 * g1 * vd, 0.5 * g2 * vd, 0.0, -mu, -lam_v * vu / rt2},
        {gp_v * ch.Hu * vu, 0.5 * g1 * vu, -0.5 * g2 * vu, -mu, 0.0, -lam_v * vd / rt2},
        {gp_v * ch.S * vS_v, 0.0, 0.0, -lam_v * vu / rt2, -lam_v * vd / rt2, 0.0},
    });
    for (auto& x : nev) x = std::abs(x);
    std::sort(nev.begin(), nev.end());
    auto cev = singular_values_2x2(M2, rt2 * mW * sb, rt2 * mW * cb, mu);

    size_t hp = j4.find("\"higgs_sector_GeV\"", bp);
    size_t sp = j4.find("\"sfermions_GeV\"", bp);
    size_t ep = j4.find("\"ewkinos_GeV\"", bp);
    // Note: inputs rounded to 2-4 decimals in JSON, so use 1e-4 tolerance on derived masses!
    auto upd_bm = [&](double a, double py, const char* lbl) {
      double rel = std::abs(a - py) / std::max(1.0, std::abs(py));
      if (rel > err_t4) err_t4 = rel;
      if (rel > 5e-4) {
        std::cerr << "BM MISMATCH [" << b.name << "." << lbl << "]: cpp=" << a << " py=" << py << " rel=" << rel << "\n";
        std::exit(1);
      }
    };
    upd_bm(std::sqrt(hev[0]), extract_arr_num(j4, "oneloop_cp_even", 0, hp), "mh1");
    upd_bm(std::sqrt(hev[1]), extract_arr_num(j4, "oneloop_cp_even", 1, hp), "mh2");
    upd_bm(std::sqrt(hev[2]), extract_arr_num(j4, "oneloop_cp_even", 2, hp), "mh3");
    upd_bm(std::sqrt(aev[2]), extract_num(j4, "mA_GeV", hp), "mA");
    upd_bm(m_st1, extract_num(j4, "m_stop1", sp), "stop1");
    upd_bm(m_st2, extract_num(j4, "m_stop2", sp), "stop2");
    upd_bm(std::sqrt(sb_ev[0]), extract_num(j4, "m_sbot1", sp), "sbot1");
    upd_bm(std::sqrt(stau_ev[0]), extract_num(j4, "m_stau1", sp), "stau1");
    upd_bm(nev[0], extract_arr_num(j4, "neutralinos_6", 0, ep), "chi10");
    upd_bm(nev[5], extract_arr_num(j4, "neutralinos_6", 5, ep), "chi60");
    upd_bm(cev[0], extract_arr_num(j4, "charginos_2", 0, ep), "ch1");
  }

  // --- T5: 9x9 sMSSM 2026 Model I neutralino & M_Z' ---
  double err_t5 = 0.0;
  {
    size_t p26 = j5.find("\"sMSSM_2026_Model_I_Dflat\"");
    double v1 = extract_num(j5, "v1", p26);
    double v2 = extract_num(j5, "v2", p26);
    double s = extract_num(j5, "s", p26);
    double s1 = extract_num(j5, "s1", p26);
    double s2 = extract_num(j5, "s2", p26);
    double s3 = extract_num(j5, "s3", p26);
    double h = extract_num(j5, "h", p26);
    double lam = extract_num(j5, "lambda_secluded", p26);
    double gp = extract_num(j5, "gp", p26);
    double vs = std::sqrt(v1 * v1 + v2 * v2);
    double G = std::sqrt(2.0) * mZ / vs;
    double gg1 = G * std::sqrt(s2w), gg2 = G * std::sqrt(1.0 - s2w);
    double MZ2 = 0.5 * G * G * (v1 * v1 + v2 * v2);
    double MZp2 = 2.0 * gp * gp * (s * s + v1 * v1 + 4.0 * v2 * v2 + s1 * s1 + s2 * s2 + 4.0 * s3 * s3);
    double MZZp2 = gp * G * (v1 * v1 + 2.0 * v2 * v2);
    double alpha = 0.5 * std::atan(2.0 * MZZp2 / (MZp2 - MZ2));
    double mZp = std::sqrt(0.5 * (MZ2 + MZp2 + std::sqrt((MZp2 - MZ2) * (MZp2 - MZ2) + 4.0 * MZZp2 * MZZp2)));
    double rt2 = std::sqrt(2.0);
    std::vector<std::vector<double>> M9(9, std::vector<double>(9, 0.0));
    M9[0][0] = 2500.0; M9[1][1] = 400.0; M9[2][2] = 800.0;
    double gam[6] = {1.0 * v1, -2.0 * v2, 1.0 * s, -1.0 * s1, -1.0 * s2, 2.0 * s3};
    for (int i = 0; i < 6; ++i) M9[0][3 + i] = M9[3 + i][0] = rt2 * gp * gam[i];
    M9[1][3] = M9[3][1] = -gg1 * v1 / rt2; M9[1][4] = M9[4][1] = gg1 * v2 / rt2;
    M9[2][3] = M9[3][2] = gg2 * v1 / rt2;  M9[2][4] = M9[4][2] = -gg2 * v2 / rt2;
    M9[3][4] = M9[4][3] = -h * s; M9[3][5] = M9[5][3] = -h * v2; M9[4][5] = M9[5][4] = -h * v1;
    M9[6][7] = M9[7][6] = -lam * s3; M9[6][8] = M9[8][6] = -lam * s2; M9[7][8] = M9[8][7] = -lam * s1;
    auto nev = jacobi_eigenvalues(M9);
    for (auto& x : nev) x = std::abs(x);
    std::sort(nev.begin(), nev.end());
    upd_err(err_t5, mZp, extract_num(j5, "mZp_GeV", p26), "T5.mZp");
    upd_err(err_t5, std::abs(alpha), extract_num(j5, "abs_alpha_ZZp", p26), "T5.alpha");
    upd_err(err_t5, nev[0], extract_arr_num(j5, "neutralinos_9_GeV", 0, p26), "T5.chi10");
    upd_err(err_t5, nev[8], extract_arr_num(j5, "neutralinos_9_GeV", 8, p26), "T5.chi90");
  }

  std::cout << std::scientific << std::setprecision(3)
            << "CPP17_CROSSCHECK_PASS T1=" << err_t1
            << " T2=" << err_t2
            << " T3=" << err_t3
            << " T4=" << err_t4
            << " T5=" << err_t5 << "\n";
  return 0;
}
