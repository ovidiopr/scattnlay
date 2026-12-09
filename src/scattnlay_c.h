/* C interface to scattnlay (multilayered sphere): int error codes, caller-allocated arrays, complex as interleaved re/im */
#ifndef SCATTNLAY_C_H
#define SCATTNLAY_C_H

#if defined(_WIN32)
#define SCATTNLAY_CALL __cdecl
#if defined(SCATTNLAY_CAPI_EXPORTS)
#define SCATTNLAY_API __declspec(dllexport)
#else
#define SCATTNLAY_API __declspec(dllimport)
#endif
#else
#define SCATTNLAY_CALL
#define SCATTNLAY_API __attribute__((visibility("default")))
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* Error codes returned by all int functions */
enum {
  SCATTNLAY_OK = 0,
  SCATTNLAY_E_ARGUMENT = -1, /* invalid argument or NULL pointer */
  SCATTNLAY_E_BUFFER = -2,   /* output buffer too small */
  SCATTNLAY_E_COMPUTE = -4,  /* numerical failure inside the solver */
  SCATTNLAY_E_INTERNAL = -5  /* unexpected exception */
};

/* Indices of the efficiencies written by scattnlay_mie and scattnlay_spectrum */
enum {
  SCATTNLAY_QEXT = 0, SCATTNLAY_QSCA, SCATTNLAY_QABS, SCATTNLAY_QBK, SCATTNLAY_QPR, SCATTNLAY_G, SCATTNLAY_ALBEDO,
  SCATTNLAY_NQ
};

/* Multipole selection for scattnlay_field (mode_type) */
enum { SCATTNLAY_MODE_ALL = -1, SCATTNLAY_MODE_ELECTRIC = 0, SCATTNLAY_MODE_MAGNETIC = 1 };

/* Layers run from the core outwards: x[L] = k r_l with k = 2 pi n_host / lambda, m[2L] relative indices (re/im) */
/* pec_layer is the 0-based index of a perfectly conducting layer (-1 = none) */
/* nmax = -1 chooses the number of multipoles automatically; terms (may be NULL) receives the number used */
/* Incident plane wave with |E0| = 1, propagating along +z and polarized along x */

/* Library version (the CMake project version), e.g. "2.5" */
SCATTNLAY_API const char* SCATTNLAY_CALL scattnlay_version(void);
/* Message of the last error in the calling thread (empty if none) */
SCATTNLAY_API const char* SCATTNLAY_CALL scattnlay_last_error(void);
/* Number of OpenMP threads used by scattnlay_spectrum and the field functions (no effect without OpenMP) */
SCATTNLAY_API void SCATTNLAY_CALL scattnlay_set_num_threads(int n);

/* Far field: q[SCATTNLAY_NQ] efficiencies; S1, S2 (2*n_theta doubles, may be NULL if n_theta = 0) at theta in radians */
SCATTNLAY_API int SCATTNLAY_CALL scattnlay_mie(int L, const double* x, const double* m, int pec_layer, int nmax, int n_theta,
                                               const double* theta, double* q, double* S1, double* S2, int* terms);

/* Coefficients a_n, b_n for n = 1..terms (2*capacity doubles each); SCATTNLAY_E_BUFFER with terms set if too small */
SCATTNLAY_API int SCATTNLAY_CALL scattnlay_coefficients(int L, const double* x, const double* m, int pec_layer, int nmax,
                                                        int capacity, double* an, double* bn, int* terms);

/* Near field at points k*(xp, yp, zp): E, H get 6 doubles per point (Cartesian, re/im); H (units E0/Z0) may be NULL */
/* mode_n (-1 = all) and mode_type (SCATTNLAY_MODE_*) restrict the field to one multipole */
SCATTNLAY_API int SCATTNLAY_CALL scattnlay_field(int L, const double* x, const double* m, int pec_layer, int nmax, int mode_n,
                                                 int mode_type, int n_points, const double* xp, const double* yp, const double* zp,
                                                 double* E, double* H, int* terms);

/* Spectrum: r[L] outer radii (unit of lambda), n_layers[2*L*n_lambda] absolute indices (re/im, wavelength-major) */
/* n_host is the real host index; out[SCATTNLAY_NQ*n_lambda] is row-major; wavelengths run in parallel (OpenMP) */
SCATTNLAY_API int SCATTNLAY_CALL scattnlay_spectrum(int n_lambda, const double* lambda, int L, const double* r,
                                                    const double* n_layers, double n_host, int pec_layer, double* out);

#ifdef __cplusplus
}
#endif

#endif /* SCATTNLAY_C_H */
