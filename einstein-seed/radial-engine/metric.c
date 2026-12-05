#include <math.h>
#include <stddef.h>

/* Spherical Einstein constraints on spatially flat, ingoing PG slices.
   m is the Misner-Sharp mass in length units (G times the mass).
   u = sqrt(2m/r), and the radial coordinate shift is lapse times u. */
int radial_metric(size_t n, double h, double four_pi_g, const double *density,
                  const double *momentum_gradient, double *u, double *lapse,
                  double *total_mass) {
    double m_left = 0.0;
    double log_lapse_left = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double left = i * h;
        double r = left + 0.5 * h;
        double shell = h * (r * r + h * h / 12.0);
        double half_shell = (r - left) * (r*r + r*left + left*left) / 3.0;
        double k = four_pi_g * half_shell;
        double b = k * momentum_gradient[i] / r;
        double radicand = b*b + 2.0 * (m_left + k*density[i]) / r;
        if (!(radicand >= 0.0)) return -1;
        u[i] = b + sqrt(radicand);
        m_left += four_pi_g * shell * (density[i] + u[i]*momentum_gradient[i]);
        double slope = u[i] > 0.0 ? -four_pi_g*r*momentum_gradient[i]/u[i] : 0.0;
        lapse[i] = log_lapse_left + 0.5*h*slope;
        log_lapse_left += h*slope;
    }
    for (size_t i = 0; i < n; ++i) lapse[i] = exp(lapse[i] - log_lapse_left);
    *total_mass = m_left;
    return 0;
}
