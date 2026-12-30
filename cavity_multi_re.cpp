#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
int main(int argc, char** argv) {
    const double Re = (argc > 1) ? std::atof(argv[1]) : 100.0;
    const int steps = (argc > 2) ? std::atoi(argv[2]) : 25000;
    const int N = 129;
    const double U0 = (Re >= 1000.0) ? 0.08 : 0.1;
    const double Pr = 0.71;
    const double nu = U0 * (N - 1) / Re;
    const double alpha = nu / Pr;
    const double tau_f = 3.0 * nu + 0.5;
    const double tau_g = 3.0 * alpha + 0.5;
    const double omega_f = 1.0 / tau_f;
    const double omega_g = 1.0 / tau_g;
const int ex[9] = {0, 1, 0, -1, 0, 1, -1, -1, 1};
    const int ey[9] = {0, 0, 1, 0, -1, 1, 1, -1, -1};
    const int opp[9] = {0, 3, 4, 1, 2, 7, 8, 5, 6};
    const double w[9] = {4.0/9, 1.0/9, 1.0/9, 1.0/9, 1.0/9,
                         1.0/36, 1.0/36, 1.0/36, 1.0/36};

    auto idx = [N](int i, int j, int q) { return (j * N + i) * 9 + q; };
    std::vector<double> f(N * N * 9, 0.0), fnew(N * N * 9, 0.0);
    std::vector<double> g(N * N * 9, 0.0), gnew(N * N * 9, 0.0);
    std::vector<double> ux(N * N, 0.0), uy(N * N, 0.0), T(N * N, 0.0);
 for (int j = 0; j < N; ++j) {
        double Tinit = static_cast<double>(j) / (N - 1);
        for (int i = 0; i < N; ++i) {
            for (int q = 0; q < 9; ++q) {
                f[idx(i, j, q)] = w[q];
                g[idx(i, j, q)] = w[q] * Tinit;
            }
        }
    }
 for (int s = 0; s < steps; ++s) {
        for (int j = 0; j < N; ++j) {
            for (int i = 0; i < N; ++i) {
                double rho = 0.0, u = 0.0, v = 0.0, temp = 0.0;
                for (int q = 0; q < 9; ++q) {
                    double fq = f[idx(i, j, q)];
                    rho += fq;
                    u += fq * ex[q];
                    v += fq * ey[q];
                    temp += g[idx(i, j, q)];
                }
                u /= rho;
                v /= rho;
                if (j == N - 1) { u = U0; v = 0.0; temp = 1.0; }
                if (j == 0) { u = 0.0; v = 0.0; temp = 0.0; }
                if (i == 0 || i == N - 1) { u = 0.0; v = 0.0; }
                ux[j * N + i] = u;
                uy[j * N + i] = v;
                T[j * N + i] = temp;
   double uu = u * u + v * v;
                for (int q = 0; q < 9; ++q) {
                    double eu = ex[q] * u + ey[q] * v;
                    double feq = w[q] * rho * (1.0 + 3.0 * eu + 4.5 * eu * eu - 1.5 * uu);
                    double geq = w[q] * temp * (1.0 + 3.0 * eu + 4.5 * eu * eu - 1.5 * uu);
                    fnew[idx(i, j, q)] = f[idx(i, j, q)] - omega_f * (f[idx(i, j, q)] - feq);
                    gnew[idx(i, j, q)] = g[idx(i, j, q)] - omega_g * (g[idx(i, j, q)] - geq);
                }
            }
        }
for (int j = 0; j < N; ++j) {
            for (int i = 0; i < N; ++i) {
                for (int q = 0; q < 9; ++q) {
                    int ni = i + ex[q], nj = j + ey[q];
                    if (ni >= 0 && ni < N && nj >= 0 && nj < N) {
                        f[idx(ni, nj, q)] = fnew[idx(i, j, q)];
                        g[idx(ni, nj, q)] = gnew[idx(i, j, q)];
                    } else {
                        double corr = (nj == N) ? 6.0 * w[q] * ex[q] * U0 : 0.0;
                        f[idx(i, j, opp[q])] = fnew[idx(i, j, q)] - corr;
                        if (nj == N) {
                            g[idx(i, j, opp[q])] = -gnew[idx(i, j, q)] + 2.0 * w[q] * 1.0;
                        } else if (nj < 0) {
                            g[idx(i, j, opp[q])] = -gnew[idx(i, j, q)];
                        } else {
                            g[idx(i, j, opp[q])] = gnew[idx(i, j, q)];
                        }
                    }
                }
            }
        }
    }
  std::string tag = std::to_string(static_cast<int>(Re));
    std::ofstream out("fields_Re" + tag + ".csv");
    for (int j = 0; j < N; ++j) {
        for (int i = 0; i < N; ++i) {
            int k = j * N + i;
            out << ux[k] / U0 << "," << uy[k] / U0 << "," << T[k] << "\n";
        }
    }
    std::cout << "Finished Re=" << tag << " tau_f=" << tau_f
              << " tau_g=" << tau_g << "\n";
    return 0;
}
