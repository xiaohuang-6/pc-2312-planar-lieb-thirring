// Independent zero-dependency ISO C++17 cross-check for PC-2312.
// Compiles cleanly with: g++ -std=c++17 -O2 -Wall -Wextra -Werror
// Verifies:
//  (1) T1 analytic bounds (Baur Prop 2.1, Read-Schulz 2/sqrt(3)*L_cl, Lieb BS UB via
//      composite 64-pt Gauss-Legendre quadrature for E_1(a))
//  (2) T2 independent long-double RK4 + bisection shooting for the 2D radial
//      Gagliardo-Nirenberg ground state -Delta Q + Q = Q^s (s = 1 + 2/gamma),
//      Pohozaev & Nehari residuals, Townes soliton (gamma=1), and crossover gamma_{c,2}
//  (3) T4 exact Sturm-sequence symmetric tridiagonal eigensolver verifying radial
//      multi-bound-state eigenvalues and Lieb-Thirring quotients exported in
//      data/radial_candidates_t4.json.

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr long double PI_L = 3.141592653589793238462643383279502884L;
constexpr long double EULER_GAMMA_L = 0.577215664901532860606512090082402431L;

// 16-point Gauss-Legendre nodes/weights on [-1, 1] (computed directly via Newton on P_16).
void gauss_legendre_16(std::vector<long double>& x, std::vector<long double>& w) {
    const int n = 16;
    x.assign(n, 0.0L);
    w.assign(n, 0.0L);
    const int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        long double z = std::cos(PI_L * (i + 0.75L) / (n + 0.5L));
        long double pp = 0.0L;
        for (int it = 0; it < 40; ++it) {
            long double p1 = 1.0L, p2 = 0.0L;
            for (int j = 1; j <= n; ++j) {
                long double p3 = p2;
                p2 = p1;
                p1 = ((2.0L * j - 1.0L) * z * p2 - (j - 1.0L) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0L);
            long double z1 = z;
            z = z1 - p1 / pp;
            if (std::fabsl(z - z1) < 1e-18L) break;
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        long double wt = 2.0L / ((1.0L - z * z) * pp * pp);
        w[i] = wt;
        w[n - 1 - i] = wt;
    }
}

// Compute E_1(a) = int_a^inf exp(-t)/t dt via composite Gauss-Legendre on log-scaled panels.
long double expint_E1(long double a, const std::vector<long double>& glx, const std::vector<long double>& glw) {
    long double la = std::log(a);
    long double b = std::max(a + 65.0L, 65.0L);
    long double lb = std::log(b);
    const int panels = 64;
    long double h = (lb - la) / panels;
    long double acc = 0.0L;
    for (int p = 0; p < panels; ++p) {
        long double u0 = la + p * h;
        long double u1 = u0 + h;
        long double mid = 0.5L * (u0 + u1);
        long double half = 0.5L * (u1 - u0);
        for (size_t k = 0; k < glx.size(); ++k) {
            long double u = mid + half * glx[k];
            long double t = std::exp(u);
            acc += half * glw[k] * std::exp(-t); // dt/t = du!
        }
    }
    return acc;
}

long double baur_prop21(long double g) {
    return std::pow(1.0L + g, 1.0L + g) * (1.0L + 2.0L * g) /
           (4.0L * PI_L * std::pow(g, 1.0L + g)) *
           std::exp(-1.0L - 2.0L * g * (1.0L + EULER_GAMMA_L));
}

long double lieb_ub_at(long double g, long double a, const std::vector<long double>& glx, const std::vector<long double>& glw) {
    long double cf = std::exp(-a) - a * expint_E1(a, glx, glw);
    return std::tgammal(1.0L + g) * std::pow(a, -g) / (4.0L * PI_L * g * (1.0L + g) * cf);
}

// Taylor series start for Q'' + Q'/r - Q + Q^s = 0
void taylor_start(long double alpha, long double s, long double r0, long double& q, long double& qp) {
    const int ord = 14;
    std::vector<long double> c(ord + 1, 0.0L), p(ord + 1, 0.0L);
    c[0] = alpha;
    p[0] = std::pow(alpha, s);
    for (int k = 1; k <= ord; ++k) {
        c[k] = (c[k - 1] - p[k - 1]) / (4.0L * k * k);
        long double acc = 0.0L;
        for (int j = 1; j <= k; ++j) {
            acc += (j * (s + 1.0L) - k) * c[j] * p[k - j];
        }
        p[k] = acc / (k * c[0]);
    }
    long double r2 = r0 * r0;
    long double rk = 1.0L;
    q = 0.0L;
    qp = 0.0L;
    for (int k = 0; k <= ord; ++k) {
        q += c[k] * rk;
        if (k >= 1) qp += 2.0L * k * c[k] * (rk / r0);
        rk *= r2;
    }
}

struct SolitonResult {
    long double Q0 = 0.0L;
    long double M = 0.0L;
    long double T = 0.0L;
    long double U = 0.0L;
    long double L1 = 0.0L;
    long double Lcl = 0.0L;
    long double pohozaev_res = 0.0L;
    long double nehari_res = 0.0L;
};

int shoot_rk4(long double alpha, long double s, long double r_end, int n_steps) {
    long double r0 = 0.005L;
    long double q = 0.0L, qp = 0.0L;
    taylor_start(alpha, s, r0, q, qp);
    long double h = (r_end - r0) / n_steps;
    long double hh = 0.5L * h;
    long double r = r0;
    for (int i = 0; i < n_steps; ++i) {
        if (q <= 0.0L) return -1;
        if (qp > 0.0L && r > r0) return +1;
        auto rhs = [&](long double rr, long double qq, long double qpp, long double& dq, long double& dp) {
            dq = qpp;
            dp = -qpp / rr + qq - (qq > 0.0L ? std::pow(qq, s) : 0.0L);
        };
        long double k1q, k1p, k2q, k2p, k3q, k3p, k4q, k4p;
        rhs(r, q, qp, k1q, k1p);
        rhs(r + hh, q + hh * k1q, qp + hh * k1p, k2q, k2p);
        rhs(r + hh, q + hh * k2q, qp + hh * k2p, k3q, k3p);
        rhs(r + h, q + h * k3q, qp + h * k3p, k4q, k4p);
        q += (h / 6.0L) * (k1q + 2.0L * k2q + 2.0L * k3q + k4q);
        qp += (h / 6.0L) * (k1p + 2.0L * k2p + 2.0L * k3p + k4p);
        r += h;
    }
    return 0;
}

SolitonResult solve_soliton(long double g) {
    long double s = 1.0L + 2.0L / g;
    long double r_end = 18.0L;
    int n_steps = 3600;
    long double lo = 1.0L + 1e-6L, hi = 3.5L;
    while (shoot_rk4(hi, s, r_end, n_steps) != -1) hi = 1.0L + (hi - 1.0L) * 1.5L;
    while (shoot_rk4(lo, s, r_end, n_steps) != +1) lo = 1.0L + (lo - 1.0L) * 0.5L;
    for (int it = 0; it < 64; ++it) {
        long double mid = 0.5L * (lo + hi);
        if (mid == lo || mid == hi) break;
        if (shoot_rk4(mid, s, r_end, n_steps) == -1) hi = mid;
        else lo = mid;
    }
    long double alpha = lo; // stays positive longest
    long double r0 = 0.005L;
    long double q = 0.0L, qp = 0.0L;
    taylor_start(alpha, s, r0, q, qp);
    long double r_stop = 15.0L;
    int ns = 3000;
    long double h = (r_stop - r0) / ns;
    long double hh = 0.5L * h;
    long double m0 = 0.0L, t0 = 0.0L, u0 = 0.0L;
    for (int j = 0; j < 16; ++j) {
        long double rj = r0 * (j + 0.5L) / 16.0L;
        long double qj = 0.0L, qpj = 0.0L;
        taylor_start(alpha, s, rj, qj, qpj);
        long double dr = r0 / 16.0L;
        m0 += dr * rj * qj * qj;
        t0 += dr * rj * qpj * qpj;
        u0 += dr * rj * std::pow(qj, s + 1.0L);
    }
    long double r = r0, ms = 0.0L, ts = 0.0L, us = 0.0L;
    for (int i = 0; i < ns; ++i) {
        long double w = (i == 0) ? 1.0L : ((i % 2 == 1) ? 4.0L : 2.0L);
        if (q > 0.0L && qp <= 0.0L) {
            ms += w * r * q * q;
            ts += w * r * qp * qp;
            us += w * r * std::pow(q, s + 1.0L);
        }
        auto rhs = [&](long double rr, long double qq, long double qpp, long double& dq, long double& dp) {
            dq = qpp;
            dp = -qpp / rr + qq - (qq > 0.0L ? std::pow(qq, s) : 0.0L);
        };
        long double k1q, k1p, k2q, k2p, k3q, k3p, k4q, k4p;
        rhs(r, q, qp, k1q, k1p);
        rhs(r + hh, q + hh * k1q, qp + hh * k1p, k2q, k2p);
        rhs(r + hh, q + hh * k2q, qp + hh * k2p, k3q, k3p);
        rhs(r + h, q + h * k3q, qp + h * k3p, k4q, k4p);
        q += (h / 6.0L) * (k1q + 2.0L * k2q + 2.0L * k3q + k4q);
        qp += (h / 6.0L) * (k1p + 2.0L * k2p + 2.0L * k3p + k4p);
        r += h;
    }
    if (q > 0.0L && qp <= 0.0L) {
        ms += r * q * q;
        ts += r * qp * qp;
        us += r * std::pow(q, s + 1.0L);
    }
    SolitonResult res;
    res.Q0 = alpha;
    res.M = 2.0L * PI_L * (m0 + ms * h / 3.0L);
    res.T = 2.0L * PI_L * (t0 + ts * h / 3.0L);
    res.U = 2.0L * PI_L * (u0 + us * h / 3.0L);
    res.L1 = g / ((g + 1.0L) * res.M);
    res.Lcl = 1.0L / (4.0L * PI_L * (g + 1.0L));
    res.pohozaev_res = std::fabsl(res.T / res.M - 1.0L / g);
    res.nehari_res = std::fabsl((res.T + res.M) / res.U - 1.0L);
    return res;
}

// Count eigenvalues of symmetric tridiagonal matrix (d, off) strictly less than lambda via Sturm sequence.
int sturm_count_lt(const std::vector<double>& d, const std::vector<double>& off, double lam) {
    int cnt = 0;
    double q = d[0] - lam;
    if (q < 0.0) ++cnt;
    for (size_t i = 1; i < d.size(); ++i) {
        if (std::fabs(q) < 1e-30) q = -1e-30;
        q = (d[i] - lam) - (off[i - 1] * off[i - 1]) / q;
        if (q < 0.0) ++cnt;
    }
    return cnt;
}

// Find all negative eigenvalues of symmetric tridiagonal matrix (d, off) via Sturm bisection.
std::vector<double> sturm_negative_evals(const std::vector<double>& d, const std::vector<double>& off) {
    int n_neg = sturm_count_lt(d, off, 0.0);
    std::vector<double> out;
    if (n_neg <= 0) return out;
    // Gershgorin lower bound
    double emin = d[0] - (off.empty() ? 0.0 : std::fabs(off[0]));
    for (size_t i = 1; i < d.size(); ++i) {
        double rad = std::fabs(off[i - 1]) + (i + 1 < d.size() ? std::fabs(off[i]) : 0.0);
        emin = std::min(emin, d[i] - rad);
    }
    emin -= 1.0;
    for (int k = 0; k < n_neg; ++k) {
        double lo = emin, hi = 0.0;
        for (int it = 0; it < 80; ++it) {
            double mid = 0.5 * (lo + hi);
            if (sturm_count_lt(d, off, mid) <= k) lo = mid;
            else hi = mid;
        }
        out.push_back(0.5 * (lo + hi));
    }
    return out;
}

// Minimal JSON helper for reading flat fields from radial_candidates_t4.json.
std::string read_file(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs) throw std::runtime_error("Cannot open " + path);
    std::ostringstream oss;
    oss << ifs.rdbuf();
    return oss.str();
}

std::string extract_string(const std::string& s, const std::string& key, size_t start_pos) {
    std::string pat = "\"" + key + "\": \"";
    size_t pos = s.find(pat, start_pos);
    if (pos == std::string::npos) throw std::runtime_error("Missing string key: " + key);
    pos += pat.size();
    size_t end = s.find('"', pos);
    if (end == std::string::npos) throw std::runtime_error("Unterminated string key: " + key);
    return s.substr(pos, end - pos);
}

double extract_number(const std::string& s, const std::string& key, size_t start_pos) {
    std::string pat = "\"" + key + "\":";
    size_t pos = s.find(pat, start_pos);
    if (pos == std::string::npos) throw std::runtime_error("Missing key: " + key);
    pos += pat.size();
    while (pos < s.size() && (s[pos] == ' ' || s[pos] == '\n' || s[pos] == '\t')) ++pos;
    size_t end = pos;
    while (end < s.size() && (std::isdigit(static_cast<unsigned char>(s[end])) || s[end] == '.' || s[end] == '-' || s[end] == '+' || s[end] == 'e' || s[end] == 'E')) ++end;
    return std::stod(s.substr(pos, end - pos));
}

std::vector<double> extract_array(const std::string& s, const std::string& key, size_t start_pos) {
    std::string pat = "\"" + key + "\":";
    size_t pos = s.find(pat, start_pos);
    if (pos == std::string::npos) throw std::runtime_error("Missing array key: " + key);
    size_t lb = s.find('[', pos);
    size_t rb = s.find(']', lb);
    std::string inner = s.substr(lb + 1, rb - lb - 1);
    std::vector<double> out;
    std::istringstream iss(inner);
    std::string tok;
    while (std::getline(iss, tok, ',')) {
        if (!tok.empty()) out.push_back(std::stod(tok));
    }
    return out;
}

} // namespace

int main(int argc, char** argv) {
    try {
        std::string root = (argc >= 2) ? argv[1] : ".";
        std::vector<long double> glx, glw;
        gauss_legendre_16(glx, glw);

        std::cout << std::setprecision(15);

        // (1) T1 checks
        std::string t1_txt = read_file(root + "/data/results_t1.json");
        size_t pos1 = t1_txt.find("\"gamma\": \"1.0\"");
        if (pos1 == std::string::npos) throw std::runtime_error("gamma 1.0 missing in T1");
        long double a1_ref = std::stold(extract_string(t1_txt, "lieb_a_opt", pos1));
        long double lub1_ref = std::stold(extract_string(t1_txt, "lieb_ub", pos1));
        long double b21_ref = std::stold(extract_string(t1_txt, "baur_prop21_lb", pos1));

        long double lub1_cpp = lieb_ub_at(1.0L, a1_ref, glx, glw);
        long double b21_cpp = baur_prop21(1.0L);
        long double rs_cpp = (2.0L / std::sqrt(3.0L)) / (8.0L * PI_L);
        long double hlw_rs_ref = std::stold(extract_string(t1_txt, "hlw_read_schulz_L_half_2_ub", 0));
        long double hlw_rs_cpp = (4.0L / std::sqrt(3.0L)) / (6.0L * PI_L);
        auto R_oai_ld = [](long double g) -> long double {
            if (g >= 1.5L) return 1.0L;
            return 2.0L * std::pow((g - 0.5L) / (g + 0.5L), g - 0.5L);
        };
        long double oai075_ref = std::stold(extract_string(t1_txt, "oai_slicing_L_075_2_ub", 0));
        long double oai090_ref = std::stold(extract_string(t1_txt, "oai_slicing_L_090_2_ub", 0));
        long double oai115_ref = std::stold(extract_string(t1_txt, "oai_slicing_L_115_2_ub", 0));
        long double oai075_cpp = (R_oai_ld(0.75L) * R_oai_ld(1.25L)) / (4.0L * PI_L * 1.75L);
        long double oai090_cpp = (R_oai_ld(0.90L) * R_oai_ld(1.40L)) / (4.0L * PI_L * 1.90L);
        long double oai115_cpp = R_oai_ld(1.15L) / (4.0L * PI_L * 2.15L);
        long double lw150_cpp = 1.0L / (4.0L * PI_L * 2.50L);
        long double t1_err = std::max({std::fabsl(lub1_cpp - lub1_ref) / lub1_ref,
                                       std::fabsl(b21_cpp - b21_ref) / b21_ref,
                                       std::fabsl(hlw_rs_cpp - hlw_rs_ref) / hlw_rs_ref,
                                       std::fabsl(oai075_cpp - oai075_ref) / oai075_ref,
                                       std::fabsl(oai090_cpp - oai090_ref) / oai090_ref,
                                       std::fabsl(oai115_cpp - oai115_ref) / oai115_ref});
        std::cout << "CPP_T1_REL_ERR=" << t1_err << " RS_UB=" << rs_cpp << " HLW_RS_UB=" << hlw_rs_cpp
                  << " OAI075_R=" << (R_oai_ld(0.75L) * R_oai_ld(1.25L))
                  << " OAI090_R=" << (R_oai_ld(0.90L) * R_oai_ld(1.40L))
                  << " OAI115_R=" << R_oai_ld(1.15L)
                  << " LW150_UB=" << lw150_cpp << "\n";
        if (t1_err > 1e-12L) return 2;

        // (2) T2 independent long-double RK4 shooting
        std::vector<long double> test_gammas = {0.25L, 0.5L, 0.75L, 0.9L, 1.0L, 1.1L, 1.165L, 1.2L};
        long double max_poh = 0.0L, max_neh = 0.0L;
        long double L1_townes = 0.0L, M_townes = 0.0L, Q0_townes = 0.0L;
        for (long double g : test_gammas) {
            SolitonResult sr = solve_soliton(g);
            max_poh = std::max(max_poh, sr.pohozaev_res);
            max_neh = std::max(max_neh, sr.nehari_res);
            if (std::fabsl(g - 1.0L) < 1e-12L) {
                L1_townes = sr.L1;
                M_townes = sr.M;
                Q0_townes = sr.Q0;
            }
        }
        // Bisect crossover gamma_{c,2} independently in C++17
        long double glo = 1.15L, ghi = 1.18L;
        for (int it = 0; it < 36; ++it) {
            long double gmid = 0.5L * (glo + ghi);
            SolitonResult sr = solve_soliton(gmid);
            if (sr.L1 > sr.Lcl) glo = gmid;
            else ghi = gmid;
        }
        long double gc_cpp = 0.5L * (glo + ghi);
        std::cout << "CPP_T2_TOWNES_Q0=" << Q0_townes << " M=" << M_townes
                  << " L1=" << L1_townes << " L1_OVER_LCL=" << (L1_townes * 8.0L * PI_L)
                  << " GAMMA_C2=" << gc_cpp
                  << " MAX_POH=" << max_poh << " MAX_NEH=" << max_neh << "\n";
        if (max_poh > 1e-5L || max_neh > 1e-5L) return 3;

        // (3) T4 Sturm-sequence verification of radial multi-bound-state candidates
        std::string cand_txt = read_file(root + "/data/radial_candidates_t4.json");
        double max_t4_err = 0.0;
        for (const char* tag_c : {"g0.50", "g1.00", "g1.15", "g1.20"}) {
            const std::string tag(tag_c);
            size_t pos = cand_txt.find("\"" + tag + "\"");
            if (pos == std::string::npos) continue;
            double g = extract_number(cand_txt, "gamma", pos);
            double R = extract_number(cand_txt, "R", pos);
            int N = static_cast<int>(extract_number(cand_txt, "N", pos));
            double py_q = extract_number(cand_txt, "python_Q_coarse", pos);
            double L1 = extract_number(cand_txt, "L1_2d", pos);
            std::vector<double> V = extract_array(cand_txt, "V_vals", pos);
            if (static_cast<int>(V.size()) != N) throw std::runtime_error("V size mismatch");
            double dr = R / N;
            std::vector<double> r(N), diag0(N, 0.0), off(N - 1, 0.0);
            for (int i = 0; i < N; ++i) r[i] = (i + 0.5) * dr;
            for (int i = 0; i < N - 1; ++i) {
                double rh = (i + 1) * dr;
                double c = rh / (dr * dr);
                diag0[i] += c / r[i];
                diag0[i + 1] += c / r[i + 1];
                off[i] = -c / std::sqrt(r[i] * r[i + 1]);
            }
            diag0[N - 1] += (R / (dr * dr)) / r[N - 1];

            double int_V = 0.0;
            for (int i = 0; i < N; ++i) int_V += std::pow(V[i], g + 1.0) * (2.0 * static_cast<double>(PI_L) * r[i] * dr);
            double num = 0.0;
            int n_states = 0;
            for (int m = 0; m <= 3; ++m) {
                int mult = (m == 0) ? 1 : 2;
                std::vector<double> d(N);
                for (int i = 0; i < N; ++i) d[i] = diag0[i] + (m > 0 ? (m * m) / (r[i] * r[i]) : 0.0) - V[i];
                auto evals = sturm_negative_evals(d, off);
                for (double ev : evals) {
                    if (ev < -1e-12) {
                        num += mult * std::pow(-ev, g);
                        n_states += mult;
                    }
                }
            }
            double cpp_q = num / int_V;
            double rel_err = std::fabs(cpp_q - py_q) / std::max(1e-15, py_q);
            max_t4_err = std::max(max_t4_err, rel_err);
            std::cout << "CPP_T4_" << tag << " N_STATES=" << n_states
                      << " Q=" << cpp_q << " RATIO_L1=" << (cpp_q / L1)
                      << " REL_ERR=" << rel_err << "\n";
        }
        std::cout << "CPP_T4_MAX_REL_ERR=" << max_t4_err << "\n";
        if (max_t4_err > 1e-9) return 4;

        std::cout << "CPP_CROSSCHECK=PASS\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "CPP_CROSSCHECK_FAIL: " << e.what() << "\n";
        return 1;
    }
}
