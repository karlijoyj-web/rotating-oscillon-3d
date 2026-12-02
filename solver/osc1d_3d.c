/*
 * osc1d_3d.c — Fast 3+1D spherically symmetric oscillon finder & lifetime bench.
 *   d_tt phi = phi_rr + (2/r)*phi_r - V'(phi) - damp(r)*phi_t
 * Models:
 *   0: phi^6: V(phi) = 0.5*phi^2 - 0.25*phi^4 + (g/6)*phi^6
 *   1: monodromy alpha=0.5: V(phi) = sqrt(1 + phi^2) - 1, V'(phi) = phi / sqrt(1 + phi^2)
 *   2: monodromy alpha=0.0 (log): V(phi) = 0.5*log(1 + phi^2), V'(phi) = phi / (1 + phi^2)
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static inline double Vpot(int model, double g, double f) {
    double f2 = f * f;
    if (model == 0) return 0.5 * f2 - 0.25 * f2 * f2 + (g / 6.0) * f2 * f2 * f2;
    if (model == 1) return sqrt(1.0 + f2) - 1.0;
    if (model == 2) return 0.5 * log(1.0 + f2);
    if (model == 3) { double th = tanh(f); return 0.5 * th * th; }
    if (model == 4) return f * atan(f) - 0.5 * log(1.0 + f2);
    return 1.5 * (cbrt(1.0 + f2) - 1.0);
}

static inline double Vprime(int model, double g, double f) {
    double f2 = f * f;
    if (model == 0) return f * (1.0 - f2 + g * f2 * f2);
    if (model == 1) return f / sqrt(1.0 + f2);
    if (model == 2) return f / (1.0 + f2);
    if (model == 3) { double th = tanh(f); return th * (1.0 - th * th); }
    if (model == 4) return atan(f);
    double c = cbrt(1.0 + f2);
    return f / (c * c);
}

static void compute_acc(int N, double dr, int model, double g, const double *damp,
                        const double *ff, const double *pp, double *aa) {
    /* r = 0: lap = 3 * f_rr (4th-order symmetric even extension) */
    double f0 = ff[0], f1 = ff[1], f2 = ff[2];
    double lap0 = 3.0 * (-2.5 * f0 + (8.0 / 3.0) * f1 - (1.0 / 6.0) * f2) / (dr * dr);
    aa[0] = lap0 - Vprime(model, g, f0) - damp[0] * pp[0];
    for (int i = 1; i < N - 2; ++i) {
        double r = i * dr;
        double fm2 = (i == 1) ? ff[1] : ff[i - 2];
        double fm1 = ff[i - 1], fc = ff[i], fp1 = ff[i + 1], fp2 = ff[i + 2];
        double f_rr = (-fm2 + 16.0 * fm1 - 30.0 * fc + 16.0 * fp1 - fp2) / (12.0 * dr * dr);
        double f_r  = (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * dr);
        aa[i] = f_rr + (2.0 / r) * f_r - Vprime(model, g, fc) - damp[i] * pp[i];
    }
    aa[N - 2] = 0.0;
    aa[N - 1] = 0.0;
}

static void run_case(int model, double g, double A0, double R0, double Tmax, const char *save_path) {
    const int N = 640;
    const double dr = 0.0625; /* Rmax = 40.0 */
    const double dt = 0.0125;
    const double R_sp = 26.0;
    const double R_max = (N - 1) * dr;
    const double damp_max = 0.4;

    double *f = calloc(N, sizeof(double));
    double *p = calloc(N, sizeof(double));
    double *a = calloc(N, sizeof(double));
    double *damp = calloc(N, sizeof(double));

    for (int i = 0; i < N; ++i) {
        double r = i * dr;
        f[i] = A0 * exp(-(r * r) / (R0 * R0));
        if (r > R_sp) {
            double s = (r - R_sp) / (R_max - R_sp);
            damp[i] = damp_max * s * s * s;
        }
    }

    long steps = (long)llround(Tmax / dt);
    double E_core_init = 0.0, E_core_mid = 0.0, E_core_end = 0.0;
    double f0_max_late = 0.0;
    double t_prev_up = -1.0, sum_T = 0.0;
    int n_T = 0;
    double prev_f0 = f[0];

    /* Save at peak positive f[0] (p[0] ~ 0) near Tmax */
    int saved = 0;
    double best_peak_f0 = -1e9;
    double *f_save = save_path ? calloc(N, sizeof(double)) : NULL;
    double *p_save = save_path ? calloc(N, sizeof(double)) : NULL;
    double t_save = 0.0;

    for (long s = 0; s <= steps; ++s) {
        double t = s * dt;
        if (s > 0) {
            compute_acc(N, dr, model, g, damp, f, p, a);
            for (int i = 0; i < N - 2; ++i) p[i] += 0.5 * dt * a[i];
            for (int i = 0; i < N - 2; ++i) f[i] += dt * p[i];
            compute_acc(N, dr, model, g, damp, f, p, a);
            for (int i = 0; i < N - 2; ++i) {
                p[i] = (p[i] + 0.5 * dt * (a[i] + damp[i] * p[i])) / (1.0 + 0.5 * dt * damp[i]);
            }
        }
        if (t > Tmax - 200.0) {
            if (fabs(f[0]) > f0_max_late) f0_max_late = fabs(f[0]);
            if (prev_f0 <= 0.0 && f[0] > 0.0) {
                if (t_prev_up > 0.0) { sum_T += (t - t_prev_up); n_T++; }
                t_prev_up = t;
            }
            if (save_path && t > Tmax - 30.0 && f[0] > best_peak_f0 && fabs(p[0]) < 0.05 * f[0]) {
                best_peak_f0 = f[0];
                memcpy(f_save, f, N * sizeof(double));
                memcpy(p_save, p, N * sizeof(double));
                t_save = t;
                saved = 1;
            }
        }
        prev_f0 = f[0];

        if (s == 0 || s == steps / 2 || s == steps) {
            double E = 0.0;
            for (int i = 1; i < (int)(20.0 / dr); ++i) {
                double r = i * dr;
                double fr = (f[i + 1] - f[i - 1]) / (2.0 * dr);
                double ed = 0.5 * p[i] * p[i] + 0.5 * fr * fr + Vpot(model, g, f[i]);
                E += 4.0 * M_PI * r * r * ed * dr;
            }
            if (s == 0) E_core_init = E;
            else if (s == steps / 2) E_core_mid = E;
            else E_core_end = E;
        }
    }

    double omega = (n_T > 0) ? (2.0 * M_PI / (sum_T / n_T)) : 0.0;
    /* Compute RMS energy radius at end */
    double r2_num = 0.0, r2_den = 0.0;
    for (int i = 1; i < (int)(20.0 / dr); ++i) {
        double r = i * dr;
        double fr = (f[i + 1] - f[i - 1]) / (2.0 * dr);
        double ed = 0.5 * p[i] * p[i] + 0.5 * fr * fr + Vpot(model, g, f[i]);
        double w = 4.0 * M_PI * r * r * ed * dr;
        r2_num += w * r * r;
        r2_den += w;
    }
    double r_rms = (r2_den > 1e-9) ? sqrt(r2_num / r2_den) : 0.0;

    printf("m=%d g=%.3f A0=%.2f R0=%.2f | E0=%7.1f Emid=%7.1f Eend=%7.1f (ratio=%.4f) | f0_pk=%.3f w=%.4f r_rms=%.2f\n",
           model, g, A0, R0, E_core_init, E_core_mid, E_core_end,
           (E_core_mid > 1e-6) ? E_core_end / E_core_mid : 0.0,
           f0_max_late, omega, r_rms);

    if (save_path && saved) {
        FILE *fp = fopen(save_path, "wb");
        if (fp) {
            fwrite(&N, sizeof(int), 1, fp);
            fwrite(&dr, sizeof(double), 1, fp);
            fwrite(&model, sizeof(int), 1, fp);
            fwrite(&g, sizeof(double), 1, fp);
            fwrite(&omega, sizeof(double), 1, fp);
            fwrite(&E_core_end, sizeof(double), 1, fp);
            fwrite(&r_rms, sizeof(double), 1, fp);
            fwrite(f_save, sizeof(double), N, fp);
            fwrite(p_save, sizeof(double), N, fp);
            fclose(fp);
            printf("  -> saved clean peak profile (t=%.2f, f0=%.4f, p0=%.5f) to %s\n",
                   t_save, f_save[0], p_save[0], save_path);
        }
    }

    free(f); free(p); free(a); free(damp);
    free(f_save); free(p_save);
}

int main(int argc, char **argv) {
    if (argc >= 7) {
        run_case(atoi(argv[1]), atof(argv[2]), atof(argv[3]), atof(argv[4]), atof(argv[5]), argv[6]);
        return 0;
    }
    printf("=== 3+1D Spherical Oscillon Lifetime Bench (Tmax=2000) ===\n");
    /* Model 0: phi^6 near flat-top regime */
    run_case(0, 0.20, 1.9, 4.0, 2000.0, NULL);
    run_case(0, 0.22, 1.8, 3.5, 2000.0, NULL);
    run_case(0, 0.25, 1.7, 3.5, 2000.0, NULL);
    run_case(0, 0.30, 1.5, 3.5, 2000.0, NULL);
    run_case(0, 0.50, 1.2, 3.0, 2000.0, NULL);
    run_case(0, 1.08, 0.9, 3.0, 2000.0, NULL);
    /* Model 1: Axion monodromy alpha = 0.5 */
    run_case(1, 0.0, 2.0, 3.5, 2000.0, NULL);
    run_case(1, 0.0, 3.0, 3.5, 2000.0, NULL);
    run_case(1, 0.0, 4.0, 4.0, 2000.0, NULL);
    run_case(1, 0.0, 5.0, 4.5, 2000.0, NULL);
    /* Model 2: Logarithmic V = 0.5*ln(1+phi^2) */
    run_case(2, 0.0, 2.5, 3.5, 2000.0, NULL);
    run_case(2, 0.0, 4.0, 4.0, 2000.0, NULL);
    return 0;
}
