// C interface to scattnlay; see scattnlay_c.h for the conventions
#include "scattnlay_c.h"

#include <cmath>
#include <complex>
#include <exception>
#include <stdexcept>
#include <string>
#include <vector>

#include "nmie-basic.hpp"
#include "nmie-nearfield.hpp"

namespace {

using cd = std::complex<double>;
using Mie = nmie::MultiLayerMie<double>;

thread_local std::string g_error;

struct ArgError : std::invalid_argument {
  using std::invalid_argument::invalid_argument;
};

struct BufferError : std::length_error {
  using std::length_error::length_error;
};

// Runs f and converts exceptions into error codes and the thread-local message
template <class F>
int guarded(F&& f) {
  g_error.clear();
  try {
    f();
    return SCATTNLAY_OK;
  } catch (const ArgError& e) {
    g_error = e.what();
    return SCATTNLAY_E_ARGUMENT;
  } catch (const BufferError& e) {
    g_error = e.what();
    return SCATTNLAY_E_BUFFER;
  } catch (const std::invalid_argument& e) {
    g_error = e.what();
    return SCATTNLAY_E_ARGUMENT;
  } catch (const std::exception& e) {
    g_error = e.what();
    return SCATTNLAY_E_COMPUTE;
  } catch (...) {
    g_error = "unknown exception";
    return SCATTNLAY_E_INTERNAL;
  }
}

void need(bool ok, const char* msg) {
  if (!ok) throw ArgError(msg);
}

// Configures a solver from the common arguments
void setup(Mie& mie, int L, const double* x, const double* m, int pec_layer, int nmax) {
  need(L >= 1 && x && m, "need L >= 1 and non-NULL x and m");
  need(pec_layer >= -1 && pec_layer < L, "pec_layer must be -1 or a layer index");
  std::vector<double> xs(x, x + L);
  std::vector<cd> ms(static_cast<std::size_t>(L));
  for (int l = 0; l < L; ++l) {
    need(xs[l] > 0.0 && (l == 0 || xs[l] >= xs[l - 1]), "size parameters must be positive and non-decreasing");
    ms[l] = cd(m[2 * l], m[2 * l + 1]);
  }
  mie.SetLayersSize(xs);
  mie.SetLayersIndex(ms);
  mie.SetPECLayer(pec_layer);
  mie.SetMaxTerms(nmax);
}

void write_q(Mie& mie, double* q) {
  q[SCATTNLAY_QEXT] = mie.GetQext();
  q[SCATTNLAY_QSCA] = mie.GetQsca();
  q[SCATTNLAY_QABS] = mie.GetQabs();
  q[SCATTNLAY_QBK] = mie.GetQbk();
  q[SCATTNLAY_QPR] = mie.GetQpr();
  q[SCATTNLAY_G] = mie.GetAsymmetryFactor();
  q[SCATTNLAY_ALBEDO] = mie.GetAlbedo();
}

}  // namespace

extern "C" {

#ifdef SCATTNLAY_VERSION
const char* SCATTNLAY_CALL scattnlay_version(void) { return SCATTNLAY_VERSION; }
#else
const char* SCATTNLAY_CALL scattnlay_version(void) { return VERSION; }
#endif

const char* SCATTNLAY_CALL scattnlay_last_error(void) { return g_error.c_str(); }

void SCATTNLAY_CALL scattnlay_set_num_threads(int n) { nmie::setNumThreads(n); }

int SCATTNLAY_CALL scattnlay_mie(int L, const double* x, const double* m, int pec_layer, int nmax, int n_theta, const double* theta,
                                 double* q, double* S1, double* S2, int* terms) {
  return guarded([&] {
    need(q && n_theta >= 0 && (n_theta == 0 || (theta && S1 && S2)), "invalid q, theta, S1 or S2");
    Mie mie;
    setup(mie, L, x, m, pec_layer, nmax);
    mie.SetAngles(std::vector<double>(theta, theta + n_theta));
    mie.RunMieCalculation();
    write_q(mie, q);
    if (n_theta > 0) {
      const auto s1 = mie.GetS1();
      const auto s2 = mie.GetS2();
      for (int i = 0; i < n_theta; ++i) {
        S1[2 * i] = s1[i].real();
        S1[2 * i + 1] = s1[i].imag();
        S2[2 * i] = s2[i].real();
        S2[2 * i + 1] = s2[i].imag();
      }
    }
    if (terms) *terms = mie.GetMaxTerms();
  });
}

int SCATTNLAY_CALL scattnlay_coefficients(int L, const double* x, const double* m, int pec_layer, int nmax, int capacity, double* an,
                                          double* bn, int* terms) {
  return guarded([&] {
    need(terms && capacity >= 0, "terms must not be NULL");
    Mie mie;
    setup(mie, L, x, m, pec_layer, nmax);
    mie.calcScattCoeffs();
    const auto a = mie.GetAn();
    const auto b = mie.GetBn();
    *terms = static_cast<int>(a.size());
    if (capacity < *terms || !an || !bn) throw BufferError("buffer too small: need " + std::to_string(*terms) + " coefficients");
    for (int n = 0; n < *terms; ++n) {
      an[2 * n] = a[n].real();
      an[2 * n + 1] = a[n].imag();
      bn[2 * n] = b[n].real();
      bn[2 * n + 1] = b[n].imag();
    }
  });
}

int SCATTNLAY_CALL scattnlay_field(int L, const double* x, const double* m, int pec_layer, int nmax, int mode_n, int mode_type,
                                   int n_points, const double* xp, const double* yp, const double* zp, double* E, double* H,
                                   int* terms) {
  return guarded([&] {
    need(n_points >= 1 && xp && yp && zp && E, "need n_points >= 1 and non-NULL xp, yp, zp and E");
    need(mode_n == -1 || mode_n >= 1, "mode_n must be -1 or >= 1");
    need(mode_type >= -1 && mode_type <= 1, "mode_type must be SCATTNLAY_MODE_ALL, _ELECTRIC or _MAGNETIC");
    Mie mie;
    setup(mie, L, x, m, pec_layer, nmax);
    mie.SetModeNmaxAndType(mode_n, mode_type);
    mie.SetFieldCoords({std::vector<double>(xp, xp + n_points), std::vector<double>(yp, yp + n_points),
                        std::vector<double>(zp, zp + n_points)});
    mie.RunFieldCalculation();
    const auto e = mie.GetFieldE();
    const auto h = mie.GetFieldH();
    for (int i = 0; i < n_points; ++i)
      for (int c = 0; c < 3; ++c) {
        E[6 * i + 2 * c] = e[i][c].real();
        E[6 * i + 2 * c + 1] = e[i][c].imag();
        if (H) {
          H[6 * i + 2 * c] = h[i][c].real();
          H[6 * i + 2 * c + 1] = h[i][c].imag();
        }
      }
    if (terms) *terms = mie.GetMaxTerms();
  });
}

int SCATTNLAY_CALL scattnlay_spectrum(int n_lambda, const double* lambda, int L, const double* r, const double* n_layers, double n_host,
                                      int pec_layer, double* out) {
  return guarded([&] {
    need(n_lambda >= 1 && lambda && L >= 1 && r && n_layers && out && n_host > 0.0, "invalid spectrum arguments");
    std::vector<std::string> errors(static_cast<std::size_t>(n_lambda));
    // Signed loop index for OpenMP 2.0 (MSVC)
#pragma omp parallel for schedule(dynamic)
    for (int il = 0; il < n_lambda; ++il) {
      try {
        need(lambda[il] > 0.0, "wavelengths must be positive");
        const double k = 2.0 * nmie::PI_ * n_host / lambda[il];
        std::vector<double> x(static_cast<std::size_t>(L)), m(2 * static_cast<std::size_t>(L));
        for (int l = 0; l < L; ++l) {
          x[l] = k * r[l];
          m[2 * l] = n_layers[2 * (il * L + l)] / n_host;
          m[2 * l + 1] = n_layers[2 * (il * L + l) + 1] / n_host;
        }
        Mie mie;
        setup(mie, L, x.data(), m.data(), pec_layer, -1);
        mie.RunMieCalculation();
        write_q(mie, out + SCATTNLAY_NQ * il);
      } catch (const std::exception& e) {
        errors[il] = e.what();
      }
    }
    for (int il = 0; il < n_lambda; ++il)
      if (!errors[il].empty()) throw std::runtime_error("lambda[" + std::to_string(il) + "]: " + errors[il]);
  });
}

}  // extern "C"
