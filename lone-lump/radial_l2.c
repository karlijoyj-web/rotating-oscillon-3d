#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

/*
 * 1+1D radial solver for 3+1D spherical oscillons phi_0(r, t)
 * AND their exact linearized l=2 quadrupole perturbation psi_2(r, t).
 *
 * Uses u = r * phi_0 and w = r * psi_2 on cell-centered grid r_i = (i + 0.5) * dr
 * with odd ghost reflection at r = 0 (exact to 4th order for even phi_0, psi_2)
 * and classical RK4 time integration.
 */

static inline double V_pot(double phi, int pot) {
    double s = 1.0 + phi * phi;
    if (pot == 0) {
        return sqrt(s) - 1.0;                          /* Monodromy alpha=1/2 */
    } else {
        return 1.5 * (pow(s, 1.0 / 3.0) - 1.0);        /* Monodromy alpha=1/3 */
    }
}

static inline double Vp(double phi, int pot) {
    double s = 1.0 + phi * phi;
    if (pot == 0) {
        return phi / sqrt(s);
    } else {
        return phi * pow(s, -2.0 / 3.0);
    }
}

static inline double Vpp(double phi, int pot) {
    double s = 1.0 + phi * phi;
    if (pot == 0) {
        return 1.0 / (s * sqrt(s));
    } else {
        return (1.0 - (1.0 / 3.0) * phi * phi) * pow(s, -5.0 / 3.0);
    }
}

static inline double get_odd(const double *a, int i, int N) {
    if (i < 0) return -a[-1 - i];
    if (i >= N) return 0.0;
    return a[i];
}

static void rhs_bg(const double *u, const double *ut,
                   double *du, double *dut,
                   const double *r, const double *gamma,
                   int N, double dr, int pot) {
    double inv12dr2 = 1.0 / (12.0 * dr * dr);
    for (int i = 0; i < N; i++) {
        double um2 = get_odd(u, i - 2, N);
        double um1 = get_odd(u, i - 1, N);
        double u0  = u[i];
        double up1 = get_odd(u, i + 1, N);
        double up2 = get_odd(u, i + 2, N);
        double d2u = (-um2 + 16.0 * um1 - 30.0 * u0 + 16.0 * up1 - up2) * inv12dr2;
        double phi = u0 / r[i];
        du[i]  = ut[i];
        dut[i] = d2u - r[i] * Vp(phi, pot) - gamma[i] * ut[i];
    }
}

static void rhs_both(const double *u, const double *ut,
                     const double *w, const double *wt,
                     double *du, double *dut,
                     double *dw, double *dwt,
                     const double *r, const double *gamma,
                     int N, double dr, int pot) {
    double inv12dr2 = 1.0 / (12.0 * dr * dr);
    for (int i = 0; i < N; i++) {
        double um2 = get_odd(u, i - 2, N);
        double um1 = get_odd(u, i - 1, N);
        double u0  = u[i];
        double up1 = get_odd(u, i + 1, N);
        double up2 = get_odd(u, i + 2, N);
        double d2u = (-um2 + 16.0 * um1 - 30.0 * u0 + 16.0 * up1 - up2) * inv12dr2;

        double wm2 = get_odd(w, i - 2, N);
        double wm1 = get_odd(w, i - 1, N);
        double w0  = w[i];
        double wp1 = get_odd(w, i + 1, N);
        double wp2 = get_odd(w, i + 2, N);
        double d2w = (-wm2 + 16.0 * wm1 - 30.0 * w0 + 16.0 * wp1 - wp2) * inv12dr2;

        double ri  = r[i];
        double phi = u0 / ri;
        du[i]  = ut[i];
        dut[i] = d2u - ri * Vp(phi, pot) - gamma[i] * ut[i];
        dw[i]  = wt[i];
        dwt[i] = d2w - (6.0 / (ri * ri) + Vpp(phi, pot)) * w0 - gamma[i] * wt[i];
    }
}

static void compute_bg_stats(const double *u, const double *ut,
                             const double *r, int N, double dr, int pot,
                             double r_cut, double *E_out, double *x2_out) {
    double E = 0.0, r2E = 0.0;
    for (int i = 0; i < N; i++) {
        double ri = r[i];
        if (ri > r_cut) break;
        double phi = u[i] / ri;
        double phit = ut[i] / ri;
        /* Central 2nd-order dphi/dr using even reflection */
        double phim1 = (i == 0) ? (u[0] / r[0]) : (u[i - 1] / r[i - 1]);
        double phip1 = (i + 1 < N) ? (u[i + 1] / r[i + 1]) : 0.0;
        double dphi = (phip1 - phim1) / (2.0 * dr);
        double eps = 0.5 * phit * phit + 0.5 * dphi * dphi + V_pot(phi, pot);
        double dV = 4.0 * M_PI * ri * ri * dr;
        E   += eps * dV;
        r2E += ri * ri * eps * dV;
    }
    *E_out  = E;
    *x2_out = (E > 0.0) ? (r2E / (3.0 * E)) : 0.0;
}

static double compute_Qlin(const double *u, const double *ut,
                           const double *w, const double *wt,
                           const double *r, int N, double dr, int pot,
                           double r_cut) {
    double Q = 0.0;
    for (int i = 0; i < N; i++) {
        double ri = r[i];
        if (ri > r_cut) break;
        double phi = u[i] / ri;
        double phit = ut[i] / ri;
        double psi = w[i] / ri;
        double psit = wt[i] / ri;

        double phim1 = (i == 0) ? (u[0] / r[0]) : (u[i - 1] / r[i - 1]);
        double phip1 = (i + 1 < N) ? (u[i + 1] / r[i + 1]) : 0.0;
        double dphi = (phip1 - phim1) / (2.0 * dr);

        double psim1 = (i == 0) ? (w[0] / r[0]) : (w[i - 1] / r[i - 1]);
        double psip1 = (i + 1 < N) ? (w[i + 1] / r[i + 1]) : 0.0;
        double dpsi = (psip1 - psim1) / (2.0 * dr);

        double deps = phit * psit + dphi * dpsi + Vp(phi, pot) * psi;
        Q += (ri * ri * ri * ri) * deps * dr;
    }
    return Q;
}

int main(int argc, char **argv) {
    int from_seed = argc > 1 && strcmp(argv[1], "--seed") == 0;
    if ((from_seed && argc != 6) || (!from_seed && argc < 7)) {
        fprintf(stderr, "Usage: %s <pot:0=mono12,1=mono13> <A_init> <R_init> <T_relax> <T_ring> <out_prefix> [dr=0.05] [dt=0.01]\n", argv[0]);
        fprintf(stderr, "   or: %s --seed <relaxed_seed.dat> <T_ring> <out_prefix> <dt>\n", argv[0]);
        return 1;
    }
    int pot, seed_count = 0;
    double A_init = 0.0, R_init = 1.0, T_rel = 0.0, T_ring, dr, dt;
    const char *prefix;
    FILE *input_seed = NULL;
    if (from_seed) {
        char header[128];
        input_seed = fopen(argv[2], "r");
        if (!input_seed || !fgets(header, sizeof(header), input_seed) ||
            sscanf(header, "# N=%d dr=%lf pot=%d", &seed_count, &dr, &pot) != 3 ||
            dr <= 0 || seed_count != (int)llround(56.0 / dr) || (pot != 0 && pot != 1)) {
            fprintf(stderr, "Cannot read radial seed header: %s\n", argv[2]);
            return 1;
        }
        T_ring = atof(argv[3]);
        prefix = argv[4];
        dt = atof(argv[5]);
    } else {
        pot = atoi(argv[1]);
        A_init = atof(argv[2]);
        R_init = atof(argv[3]);
        T_rel = atof(argv[4]);
        T_ring = atof(argv[5]);
        prefix = argv[6];
        dr = (argc > 7) ? atof(argv[7]) : 0.05;
        dt = (argc > 8) ? atof(argv[8]) : 0.01;
    }
    if (!isfinite(dt) || dt <= 0 || dt > 0.2 || !isfinite(T_ring) || T_ring < 0 || dr <= 0)
        return 1;

    double R_max = 56.0;
    double R_sp  = 34.0;
    int N = (int)llround(R_max / dr);

    double *r     = calloc(N, sizeof(double));
    double *gamma = calloc(N, sizeof(double));
    double *u     = calloc(N, sizeof(double));
    double *ut    = calloc(N, sizeof(double));
    double *w     = calloc(N, sizeof(double));
    double *wt    = calloc(N, sizeof(double));

    double *ku1 = calloc(N, sizeof(double)), *kut1 = calloc(N, sizeof(double));
    double *ku2 = calloc(N, sizeof(double)), *kut2 = calloc(N, sizeof(double));
    double *ku3 = calloc(N, sizeof(double)), *kut3 = calloc(N, sizeof(double));
    double *ku4 = calloc(N, sizeof(double)), *kut4 = calloc(N, sizeof(double));
    double *kw1 = calloc(N, sizeof(double)), *kwt1 = calloc(N, sizeof(double));
    double *kw2 = calloc(N, sizeof(double)), *kwt2 = calloc(N, sizeof(double));
    double *kw3 = calloc(N, sizeof(double)), *kwt3 = calloc(N, sizeof(double));
    double *kw4 = calloc(N, sizeof(double)), *kwt4 = calloc(N, sizeof(double));
    double *tu  = calloc(N, sizeof(double)), *tut  = calloc(N, sizeof(double));
    double *tw  = calloc(N, sizeof(double)), *twt  = calloc(N, sizeof(double));

    for (int i = 0; i < N; i++) {
        r[i] = (i + 0.5) * dr;
        if (r[i] > R_sp) {
            double s = (r[i] - R_sp) / (R_max - R_sp);
            gamma[i] = 2.0 * s * s * s;
        }
        double phi0, phit0 = 0.0;
        if (from_seed) {
            double radius;
            if (fscanf(input_seed, "%lf %lf %lf", &radius, &phi0, &phit0) != 3 ||
                !isfinite(phi0) || !isfinite(phit0) || fabs(radius - r[i]) > 1e-9) {
                fprintf(stderr, "Bad radial seed sample at index %d\n", i);
                return 1;
            }
        } else {
            phi0 = A_init * exp(-(r[i] * r[i]) / (R_init * R_init));
        }
        u[i]  = r[i] * phi0;
        ut[i] = r[i] * phit0;
    }
    if (input_seed) fclose(input_seed);

    /* Phase 1: relax spherical oscillon */
    long n_rel = (long)llround(T_rel / dt);
    for (long step = 0; step < n_rel; step++) {
        rhs_bg(u, ut, ku1, kut1, r, gamma, N, dr, pot);
        for (int i = 0; i < N; i++) { tu[i] = u[i] + 0.5*dt*ku1[i]; tut[i] = ut[i] + 0.5*dt*kut1[i]; }
        rhs_bg(tu, tut, ku2, kut2, r, gamma, N, dr, pot);
        for (int i = 0; i < N; i++) { tu[i] = u[i] + 0.5*dt*ku2[i]; tut[i] = ut[i] + 0.5*dt*kut2[i]; }
        rhs_bg(tu, tut, ku3, kut3, r, gamma, N, dr, pot);
        for (int i = 0; i < N; i++) { tu[i] = u[i] + dt*ku3[i];     tut[i] = ut[i] + dt*kut3[i]; }
        rhs_bg(tu, tut, ku4, kut4, r, gamma, N, dr, pot);
        for (int i = 0; i < N; i++) {
            u[i]  += (dt / 6.0) * (ku1[i]  + 2.0*ku2[i]  + 2.0*ku3[i]  + ku4[i]);
            ut[i] += (dt / 6.0) * (kut1[i] + 2.0*kut2[i] + 2.0*kut3[i] + kut4[i]);
        }
    }

    /* Advance slightly until a clean positive peak of phi0(0) (ut[0] crosses from + to -) */
    double prev_phit = ut[0] / r[0];
    for (int step = 0; !from_seed && step < 5000; step++) {
        rhs_bg(u, ut, ku1, kut1, r, gamma, N, dr, pot);
        for (int i = 0; i < N; i++) { tu[i] = u[i] + 0.5*dt*ku1[i]; tut[i] = ut[i] + 0.5*dt*kut1[i]; }
        rhs_bg(tu, tut, ku2, kut2, r, gamma, N, dr, pot);
        for (int i = 0; i < N; i++) { tu[i] = u[i] + 0.5*dt*ku2[i]; tut[i] = ut[i] + 0.5*dt*kut2[i]; }
        rhs_bg(tu, tut, ku3, kut3, r, gamma, N, dr, pot);
        for (int i = 0; i < N; i++) { tu[i] = u[i] + dt*ku3[i];     tut[i] = ut[i] + dt*kut3[i]; }
        rhs_bg(tu, tut, ku4, kut4, r, gamma, N, dr, pot);
        for (int i = 0; i < N; i++) {
            u[i]  += (dt / 6.0) * (ku1[i]  + 2.0*ku2[i]  + 2.0*ku3[i]  + ku4[i]);
            ut[i] += (dt / 6.0) * (kut1[i] + 2.0*kut2[i] + 2.0*kut3[i] + kut4[i]);
        }
        double cur_phit = ut[0] / r[0];
        double cur_phi  = u[0] / r[0];
        if (prev_phit > 0.0 && cur_phit <= 0.0 && cur_phi > 0.0) break;
        prev_phit = cur_phit;
    }

    /* Save relaxed peak radial seed */
    if (!from_seed) {
        char seed_path[512];
        snprintf(seed_path, sizeof(seed_path), "%s_seed.dat", prefix);
        FILE *fs = fopen(seed_path, "w");
        if (!fs) { perror(seed_path); return 1; }
        fprintf(fs, "# N=%d dr=%.12g pot=%d\n", N, dr, pot);
        for (int i = 0; i < N; i++) {
            fprintf(fs, "%.15e %.15e %.15e\n", r[i], u[i] / r[i], ut[i] / r[i]);
        }
        fclose(fs);
    }

    /* Initialize l=2 perturbation w = r * (r * dphi_0/dr), matching exact quadrupole coordinate stretch */
    double w_norm = 0.0;
    for (int i = 0; i < N; i++) {
        double ri = r[i];
        double phim1 = (i == 0) ? (u[0] / r[0]) : (u[i - 1] / r[i - 1]);
        double phip1 = (i + 1 < N) ? (u[i + 1] / r[i + 1]) : 0.0;
        double dphi = (phip1 - phim1) / (2.0 * dr);
        double env = (ri < 24.0) ? 1.0 : exp(-0.25 * (ri - 24.0) * (ri - 24.0));
        w[i]  = ri * (ri * dphi) * env;
        wt[i] = 0.0;
        if (fabs(w[i]) > w_norm) w_norm = fabs(w[i]);
    }
    if (w_norm > 0.0) {
        for (int i = 0; i < N; i++) w[i] /= w_norm;
    }

    /* Phase 2: evolve background + l=2 linear perturbation */
    char trace_path[512];
    snprintf(trace_path, sizeof(trace_path), "%s_trace.csv", prefix);
    FILE *ft = fopen(trace_path, from_seed ? "wx" : "w");
    if (!ft) { perror(trace_path); return 1; }
    fprintf(ft, "t,phi0,E16,x2_16,psi2_r2,psi2_r4,Qlin\n");

    long n_ring = (long)llround(T_ring / dt);
    long sample_every = (long)llround(0.2 / dt);
    int idx_r2 = (int)llround(2.0 / dr);
    int idx_r4 = (int)llround(4.0 / dr);

    for (long step = 0; step <= n_ring; step++) {
        if (step % sample_every == 0) {
            double E16, x2_16;
            compute_bg_stats(u, ut, r, N, dr, pot, 16.0, &E16, &x2_16);
            double Qlin = compute_Qlin(u, ut, w, wt, r, N, dr, pot, 16.0);
            fprintf(ft, "%.6f,%.12e,%.10e,%.10e,%.12e,%.12e,%.12e\n",
                    step * dt, u[0] / r[0], E16, x2_16,
                    w[idx_r2] / r[idx_r2], w[idx_r4] / r[idx_r4], Qlin);
        }
        if (step == n_ring) break;

        rhs_both(u, ut, w, wt, ku1, kut1, kw1, kwt1, r, gamma, N, dr, pot);
        for (int i = 0; i < N; i++) {
            tu[i] = u[i] + 0.5*dt*ku1[i]; tut[i] = ut[i] + 0.5*dt*kut1[i];
            tw[i] = w[i] + 0.5*dt*kw1[i]; twt[i] = wt[i] + 0.5*dt*kwt1[i];
        }
        rhs_both(tu, tut, tw, twt, ku2, kut2, kw2, kwt2, r, gamma, N, dr, pot);
        for (int i = 0; i < N; i++) {
            tu[i] = u[i] + 0.5*dt*ku2[i]; tut[i] = ut[i] + 0.5*dt*kut2[i];
            tw[i] = w[i] + 0.5*dt*kw2[i]; twt[i] = wt[i] + 0.5*dt*kwt2[i];
        }
        rhs_both(tu, tut, tw, twt, ku3, kut3, kw3, kwt3, r, gamma, N, dr, pot);
        for (int i = 0; i < N; i++) {
            tu[i] = u[i] + dt*ku3[i]; tut[i] = ut[i] + dt*kut3[i];
            tw[i] = w[i] + dt*kw3[i]; twt[i] = wt[i] + dt*kwt3[i];
        }
        rhs_both(tu, tut, tw, twt, ku4, kut4, kw4, kwt4, r, gamma, N, dr, pot);
        for (int i = 0; i < N; i++) {
            u[i]  += (dt / 6.0) * (ku1[i]  + 2.0*ku2[i]  + 2.0*ku3[i]  + ku4[i]);
            ut[i] += (dt / 6.0) * (kut1[i] + 2.0*kut2[i] + 2.0*kut3[i] + kut4[i]);
            w[i]  += (dt / 6.0) * (kw1[i]  + 2.0*kw2[i]  + 2.0*kw3[i]  + kw4[i]);
            wt[i] += (dt / 6.0) * (kwt1[i] + 2.0*kwt2[i] + 2.0*kwt3[i] + kwt4[i]);
        }
    }
    fclose(ft);

    double E16, x2_16;
    compute_bg_stats(u, ut, r, N, dr, pot, 16.0, &E16, &x2_16);
    printf("DONE pot=%d A=%.3f R=%.3f -> E16=%.2f x2=%.4f phi0_end=%.4f\n",
           pot, A_init, R_init, E16, x2_16, u[0]/r[0]);
    return 0;
}
