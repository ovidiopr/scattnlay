/* Pure C test of the scattnlay C API against scattnlay 2.4 (PyPI): far field, amplitudes, near field, coefficients, spectrum */
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "scattnlay_c.h"

typedef struct {
  const char* name;
  int L;
  double x[2], m[4];
  int terms;
  double q[7], S1[8], S2[8], pts[12], E[24], H[24];
} Case;

static const Case cases[3] = {
  {"sphere", 1, {5, 0}, {1.5, 0.02, 0, 0}, 41,
   {3.717510792771705, 3.2461958734506258, 0.47131491932107927, 1.0677348588822035, 1.2783558616217934, 0.75138871042835453, 0.87321760565228224},
   {23.23444245482316, 2.4164242642822336, -3.1816081312108695, -1.0267005409947003, 1.6885947941965818, 0.52268939064128916, -2.48267362263539, 0.71391494695393587},
   {23.23444245482316, 2.4164242642822336, -3.3680109680092514, -1.6627816682688494, 1.7805134983557396, -0.12983543389327046, 2.48267362263539, -0.71391494695393587},
   {0, 0, 7, 3, 0, 0, 0, 2.5, 0, 0.29999999999999999, -0.20000000000000001, 0.5},
   {-2.1567271903034873, -1.6788946670033837, 0, 0, 0, 0, -0.044845049106343161, 0.85798833933300345, 0, 0, 0.023786628566837081, 0.20793026059684294, -0.55065194043352128, 0.91235973698181394, 1.4060879914198135e-17, -3.8755531427937565e-19, -6.7535483762123101e-18, 1.2110400282238978e-17, -1.1089383532604529, 0.17077661594731067, -0.0010680377865388557, 0.002237957670702409, -0.052199840746940673, 0.02001595686585847},
   {0, 0, -0.0059047974204758614, -0.00424790006308042, 0, 0, 0, 0, -0.0004357346022956687, 0.0040826475776064922, 0, 0, 3.5149674069703197e-20, -4.0207930940597559e-21, -0.00059020189174896227, 0.0038486019645908756, 0.00034390659198347824, 0.00082667484819951671, -2.9700751223069553e-06, 5.9589878856965042e-06, -0.004793131241521047, -0.001035846326482901, 0.00012847067833953655, 6.3788537194494515e-05}},
  {"coreshell", 2, {1, 2}, {1.5, 0.10000000000000001, 2, 0.01}, 33,
   {4.1814517841420473, 3.9067123689923653, 0.27473941514968203, 1.5368272773398011, 2.2151263689297949, 0.50331973011860476, 0.93429568739938174},
   {4.1814517841420473, -2.5295650212622176, 1.4944533042132353, -0.24001909169775237, -0.050947540660269297, 0.6066645822720016, 0.25163827812305495, -1.2138803294901295},
   {4.1814517841420473, -2.5295650212622176, 2.0141935612326893, 0.34916010852191404, 0.57333755252301355, 1.5776130623410123, -0.25163827812305495, 1.2138803294901295},
   {0, 0, 2.8000000000000003, 1.2000000000000002, 0, 0, 0, 1, 0, 0.12, -0.080000000000000016, 0.20000000000000001},
   {-0.93637617074949464, -1.6456202423958506, 0, 0, 0, 0, 0.32357413958445513, 0.48369620817144665, 0, 0, 0.29360939713036344, 0.73702081319336377, 1.1005607016370975, 1.3039059335349439, -3.4953039380966822e-17, -3.109648436911108e-17, 1.3740762335365895e-17, 4.9710854754148995e-17, 0.21850568662851549, 1.0494347525266305, 0.0064812920068234303, 0.0059011033110151212, 0.039405723659975314, 0.15304707511194293},
   {0, 0, -0.0026361457494506464, -0.0042732435937084734, 0, 0, 0, 0, 0.0019337464520674868, 0.0027627772838064273, 0, 0, -7.1435046756676973e-20, -1.6631616593738115e-20, -0.00058683562216549801, 0.0030643892555606818, -0.0024414563536824807, 0.0042364169437490136, 1.6143922856731935e-05, 1.8755456001108041e-06, -0.003648806638298363, 0.0051610489348113044, 0.00030500736929921777, -0.0004637910439196397}},
  {"metal", 1, {0.80000000000000004, 0}, {0.050000000000000003, 4, 0, 0}, 28,
   {2.6889820985426423, 2.639639297562554, 0.049342800980088253, 4.248524681796872, 2.8396653291085352, -0.057084780752064884, 0.98165000763417842},
   {0.43023713576682282, -0.62082983821137294, 0.42740227128424058, -0.64778595082243051, 0.42463311469345399, -0.67151331404033299, 0.41927937665667031, -0.70990756679858946},
   {0.43023713576682282, -0.62082983821137294, 0.2169601218350688, -0.23773674619478624, 0.0042872887247722476, 0.11042254593701965, -0.41927937665667031, 0.70990756679858946},
   {0, 0, 2.8000000000000003, 1.2000000000000002, 0, 0, 0, 1, 0, 0.12, -0.080000000000000016, 0.20000000000000001},
   {-1.1350537962973888, 0.17268416844587917, 0, 0, 0, 0, 1.9156123379605052, 1.1124901782432539, 0, 0, -0.026714596635590036, -0.010381621894081232, 0.18742720536627921, 0.0036242855372826586, 1.493167461785679e-16, 9.6298563130123436e-17, -1.1597870935511247e-18, -5.2859330972488031e-18, -0.11615707312692666, -0.066008629311131328, -0.00092545630040479637, -0.0011225718683487845, 0.0062747044291535312, -0.017792459905717959},
   {0, 0, -0.0031307625779670055, 0.00043510202938807605, 0, 0, 0, 0, 0.002962204331993882, -9.6592233286171427e-05, 0, 0, -6.5467172017307638e-20, 1.4090076270086281e-21, 0.0020704888629184477, -8.7898711085388723e-05, 0.0020944931497867405, -0.0020642537951545766, 1.5580694667947714e-05, 1.8032028758110225e-06, 0.0003714779145445081, 0.00055465422409216563, -0.00011124816961030824, 0.0001428172032601477}}
};

static int failures = 0;

static void check(const char* what, double got, double ref, double tol) {
  const double err = fabs(got - ref) / (fabs(ref) > 1e-300 ? fabs(ref) : 1.0);
  if (!(err < tol)) {
    printf("FAILED %s: %.17g vs %.17g (rel. err. %.2e)\n", what, got, ref, err);
    ++failures;
  }
}

/* Relative error of a complex vector, normalized by its largest element */
static double vec_err(const double* a, const double* b, int n) {
  double num = 0.0, den = 0.0;
  for (int i = 0; i < n; ++i) {
    num = fmax(num, fabs(a[i] - b[i]));
    den = fmax(den, fabs(b[i]));
  }
  return num / den;
}

int main(void) {
  const double theta[4] = {0.0, 3.14159265358979323846 / 3.0, 3.14159265358979323846 / 2.0, 3.14159265358979323846};
  char what[128];
  printf("scattnlay %s\n", scattnlay_version());
  for (int c = 0; c < 3; ++c) {
    const Case* k = &cases[c];
    double q[SCATTNLAY_NQ], S1[8], S2[8], E[24], H[24], an[200], bn[200];
    int terms = 0, nterms = 0;
    int rc = scattnlay_mie(k->L, k->x, k->m, -1, -1, 4, theta, q, S1, S2, &terms);
    if (rc != SCATTNLAY_OK) { printf("FAILED %s: scattnlay_mie returned %d (%s)\n", k->name, rc, scattnlay_last_error()); ++failures; continue; }
    for (int i = 0; i < SCATTNLAY_NQ; ++i) {
      snprintf(what, sizeof what, "%s q[%d]", k->name, i);
      check(what, q[i], k->q[i], 1e-10);
    }
    snprintf(what, sizeof what, "%s S1", k->name);
    check(what, vec_err(S1, k->S1, 8), 0.0, 1e-10);
    snprintf(what, sizeof what, "%s S2", k->name);
    check(what, vec_err(S2, k->S2, 8), 0.0, 1e-10);
    rc = scattnlay_field(k->L, k->x, k->m, -1, -1, -1, SCATTNLAY_MODE_ALL, 4, (double[]){k->pts[0], k->pts[3], k->pts[6], k->pts[9]},
                         (double[]){k->pts[1], k->pts[4], k->pts[7], k->pts[10]}, (double[]){k->pts[2], k->pts[5], k->pts[8], k->pts[11]},
                         E, H, NULL);
    if (rc != SCATTNLAY_OK) { printf("FAILED %s: scattnlay_field returned %d (%s)\n", k->name, rc, scattnlay_last_error()); ++failures; continue; }
    snprintf(what, sizeof what, "%s E", k->name);
    check(what, vec_err(E, k->E, 24), 0.0, 1e-9);
    snprintf(what, sizeof what, "%s H", k->name);
    check(what, vec_err(H, k->H, 24), 0.0, 1e-9);
    rc = scattnlay_coefficients(k->L, k->x, k->m, -1, -1, 0, NULL, NULL, &nterms);
    if (rc != SCATTNLAY_E_BUFFER || nterms <= 0) { printf("FAILED %s: coefficients size query (%d)\n", k->name, rc); ++failures; }
    rc = scattnlay_coefficients(k->L, k->x, k->m, -1, -1, 100, an, bn, &nterms);
    if (rc != SCATTNLAY_OK) { printf("FAILED %s: coefficients (%d)\n", k->name, rc); ++failures; }
    /* Qext = (2/x^2) sum (2n+1) Re(a_n + b_n) */
    double qext = 0.0;
    for (int n = 0; n < nterms; ++n) qext += (2.0 * (n + 1) + 1.0) * (an[2 * n] + bn[2 * n]);
    qext *= 2.0 / (k->x[k->L - 1] * k->x[k->L - 1]);
    snprintf(what, sizeof what, "%s Qext from a_n, b_n", k->name);
    check(what, qext, k->q[0], 1e-10);
    printf("%-10s terms %d  Qext %.12f  Qsca %.12f  Qabs %.3e\n", k->name, terms, q[0], q[1], q[2]);
  }
  {
    /* Spectrum in physical units equals single calls with x = 2 pi n_host r / lambda */
    const double lambda[3] = {400.0, 550.0, 700.0}, r[2] = {40.0, 60.0}, n_host = 1.33;
    const double nl[12] = {1.5, 0.1, 2.0, 0.01, 1.5, 0.1, 2.0, 0.01, 1.5, 0.1, 2.0, 0.01};
    double out[3 * SCATTNLAY_NQ], q[SCATTNLAY_NQ];
    int rc = scattnlay_spectrum(3, lambda, 2, r, nl, n_host, -1, out);
    if (rc != SCATTNLAY_OK) { printf("FAILED spectrum (%d: %s)\n", rc, scattnlay_last_error()); ++failures; }
    for (int i = 0; i < 3 && rc == SCATTNLAY_OK; ++i) {
      const double k0 = 2.0 * 3.14159265358979323846 * n_host / lambda[i];
      const double x[2] = {k0 * r[0], k0 * r[1]}, m[4] = {1.5 / n_host, 0.1 / n_host, 2.0 / n_host, 0.01 / n_host};
      scattnlay_mie(2, x, m, -1, -1, 0, NULL, q, NULL, NULL, NULL);
      for (int j = 0; j < SCATTNLAY_NQ; ++j) {
        snprintf(what, sizeof what, "spectrum lambda %g q[%d]", lambda[i], j);
        check(what, out[i * SCATTNLAY_NQ + j], q[j], 1e-14);
      }
    }
  }
  {
    /* Convergence and accuracy; references from an 80-800 digit mpmath evaluation */
    double q[SCATTNLAY_NQ];
    int terms = 0;
    /* A one-term series must still contain that term (Rayleigh sphere) */
    const double xr = 0.1, mr[2] = {1.5, 0.0};
    scattnlay_mie(1, &xr, mr, -1, 1, 0, NULL, q, NULL, NULL, &terms);
    check("nmax = 1 Qext", q[SCATTNLAY_QEXT], 2.3084093578520512734e-5, 1e-5);
    /* Weakly absorbing sphere: Qabs without cancellation against Qext - Qsca */
    const double xw = 2.0, mw[2] = {1.5, 1e-6};
    scattnlay_mie(1, &xw, mw, -1, -1, 0, NULL, q, NULL, NULL, &terms);
    check("weak absorption Qabs", q[SCATTNLAY_QABS], 9.1696222411212377126e-6, 1e-13);
    /* Tiny sphere: Qext from two positive series */
    const double xt = 1e-3, mt[2] = {1.33, 1e-7};
    scattnlay_mie(1, &xt, mt, -1, -1, 0, NULL, q, NULL, NULL, &terms);
    check("tiny sphere Qext", q[SCATTNLAY_QEXT], 2.2482689645778992728e-10, 1e-13);
    check("tiny sphere Qabs", q[SCATTNLAY_QABS], 2.2471590764826581868e-10, 1e-13);
    /* High index: the series length follows the outer size parameter only */
    const double xh = 1.0, mh[2] = {200.0, 0.0};
    int rc = scattnlay_mie(1, &xh, mh, -1, -1, 0, NULL, q, NULL, NULL, &terms);
    if (rc != SCATTNLAY_OK || terms > 30) { printf("FAILED high index: rc %d, %d terms\n", rc, terms); ++failures; }
    check("high index Qext", q[SCATTNLAY_QEXT], 1.9849380087850444392, 1e-13);
    /* Opaque absorbing shell (Im(m) x of 800 at the surface) */
    const double xo[2] = {10.0, 20.0}, mo[4] = {1.5, 0.0, 1.0, 40.0};
    rc = scattnlay_mie(2, xo, mo, -1, -1, 0, NULL, q, NULL, NULL, &terms);
    if (rc != SCATTNLAY_OK) { printf("FAILED opaque shell (%d: %s)\n", rc, scattnlay_last_error()); ++failures; }
    check("opaque shell Qext", q[SCATTNLAY_QEXT], 2.0605543720640673816, 1e-13);
    check("opaque shell Qsca", q[SCATTNLAY_QSCA], 2.0569366788640343102, 1e-13);
    /* Thick shell: tangential E continuous across the core boundary */
    const double xs[2] = {11.3, 37.8}, ms[4] = {1.5, 0.0, 1.125, 0.0};
    const double d[3] = {0.48, 0.64, -0.6};
    double px[2], py[2], pz[2], E[12];
    for (int s = 0; s < 2; ++s) {
      const double r = xs[0] * (s ? 1.0 + 1e-11 : 1.0 - 1e-11);
      px[s] = r * d[0]; py[s] = r * d[1]; pz[s] = r * d[2];
    }
    scattnlay_field(2, xs, ms, -1, -1, -1, -1, 2, px, py, pz, E, NULL, &terms);
    double jump = 0.0, emax = 0.0;
    for (int part = 0; part < 2; ++part) {
      double er[2];
      for (int s = 0; s < 2; ++s) er[s] = E[6 * s + part] * d[0] + E[6 * s + 2 + part] * d[1] + E[6 * s + 4 + part] * d[2];
      for (int c = 0; c < 3; ++c) {
        const double t0 = E[2 * c + part] - er[0] * d[c], t1 = E[6 + 2 * c + part] - er[1] * d[c];
        jump = fmax(jump, fabs(t0 - t1));
        emax = fmax(emax, fabs(E[2 * c + part]));
      }
    }
    check("thick shell tangential E jump", jump / emax, 0.0, 1e-8);
  }
  {
    /* Error paths */
    double q[SCATTNLAY_NQ];
    const double x[2] = {2.0, 1.0}, m[4] = {1.5, 0.0, 1.2, 0.0};
    int rc = scattnlay_mie(2, x, m, -1, -1, 0, NULL, q, NULL, NULL, NULL);
    if (rc != SCATTNLAY_E_ARGUMENT || strlen(scattnlay_last_error()) == 0) { printf("FAILED decreasing x not rejected\n"); ++failures; }
    rc = scattnlay_mie(1, x, m, 3, -1, 0, NULL, q, NULL, NULL, NULL);
    if (rc != SCATTNLAY_E_ARGUMENT) { printf("FAILED bad pec_layer not rejected\n"); ++failures; }
  }
  printf("%s (%d failures)\n", failures ? "FAILED" : "ALL OK", failures);
  return failures ? 1 : 0;
}
