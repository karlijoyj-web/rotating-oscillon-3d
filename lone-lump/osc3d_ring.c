#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
#include <pthread.h>

/*
 * Independent 16-thread 3+1D real scalar field solver for ringing a lone spherical oscillon.
 * PDE: d^2 phi / dt^2 = Laplacian(phi) - V'(phi) - gamma(r) * d phi / dt
 * Spatial: 4th-order 13-point 3D Laplacian on cell-centered grid x_i = (i + 0.5 - N/2) * dx
 * Time: symplectic leapfrog with centered exponential damping in the absorbing shell.
 */

typedef struct {
    int N, pot, mode;
    double dx, dt, L, R_sp, R_max, gamma_max;
    double *phi, *phit, *phi_new, *gamma;
    double kick_dt;
} Sim;

typedef struct {
    Sim *sim;
    int z0, z1;
    /* per-thread diagnostic accumulators */
    double E16, Qxx, Qyy, Qzz, Qxy, Lz, Splus, Scross;
    double e_max, e_center_sum, phi_center_sum;
    int n_center;
} ThreadArg;

static inline double V_pot(double phi, int pot) {
    double s = 1.0 + phi * phi;
    if (pot == 0) return sqrt(s) - 1.0;
    return 1.5 * (pow(s, 1.0 / 3.0) - 1.0);
}

static inline double Vp(double phi, int pot) {
    double s = 1.0 + phi * phi;
    if (pot == 0) return phi / sqrt(s);
    return phi * pow(s, -2.0 / 3.0);
}

static void *half_kick_worker(void *arg) {
    ThreadArg *ta = (ThreadArg *)arg;
    Sim *s = ta->sim;
    int N = s->N;
    int NN = N * N;
    double dx = s->dx, hdt = s->kick_dt;
    double inv12dx2 = 1.0 / (12.0 * dx * dx);
    int pot = s->pot;
    const double *phi = s->phi;
    const double *gam = s->gamma;
    double *phit = s->phit;

    int z0 = ta->z0, z1 = ta->z1;
    if (z0 < 2) z0 = 2;
    if (z1 > N - 2) z1 = N - 2;

    for (int k = z0; k < z1; k++) {
        size_t kz = (size_t)k * NN;
        for (int j = 2; j < N - 2; j++) {
            size_t row = kz + (size_t)j * N;
            for (int i = 2; i < N - 2; i++) {
                size_t idx = row + i;
                double c = phi[idx];
                double lap = (
                    -phi[idx - 2] + 16.0 * phi[idx - 1] - 30.0 * c + 16.0 * phi[idx + 1] - phi[idx + 2]
                    -phi[idx - 2*N] + 16.0 * phi[idx - N] - 30.0 * c + 16.0 * phi[idx + N] - phi[idx + 2*N]
                    -phi[idx - 2*NN] + 16.0 * phi[idx - NN] - 30.0 * c + 16.0 * phi[idx + NN] - phi[idx + 2*NN]
                ) * inv12dx2;
                double acc = lap - Vp(c, pot);
                double g = gam[idx];
                double v = phit[idx];
                if (g > 0.0) {
                    double h = 0.5 * g * hdt;
                    v = ((1.0 - h) * v + hdt * acc) / (1.0 + h);
                } else {
                    v += hdt * acc;
                }
                phit[idx] = v;
            }
        }
    }
    return NULL;
}

static void *drift_worker(void *arg) {
    ThreadArg *ta = (ThreadArg *)arg;
    Sim *s = ta->sim;
    int N = s->N;
    int NN = N * N;
    double dt = s->dt;
    double *phi = s->phi;
    const double *phit = s->phit;
    int z0 = ta->z0, z1 = ta->z1;
    if (z0 < 2) z0 = 2;
    if (z1 > N - 2) z1 = N - 2;
    for (int k = z0; k < z1; k++) {
        size_t kz = (size_t)k * NN;
        for (int j = 2; j < N - 2; j++) {
            size_t row = kz + (size_t)j * N;
            for (int i = 2; i < N - 2; i++) {
                size_t idx = row + i;
                phi[idx] += dt * phit[idx];
            }
        }
    }
    return NULL;
}

static void *step_worker(void *arg) {
    ThreadArg *ta = (ThreadArg *)arg;
    Sim *s = ta->sim;
    int N = s->N;
    int NN = N * N;
    double dx = s->dx, dt = s->dt;
    double inv12dx2 = 1.0 / (12.0 * dx * dx);
    int pot = s->pot;
    const double *phi = s->phi;
    const double *gam = s->gamma;
    double *phit = s->phit;
    double *pnew = s->phi_new;

    int z0 = ta->z0, z1 = ta->z1;
    if (z0 < 2) z0 = 2;
    if (z1 > N - 2) z1 = N - 2;

    for (int k = z0; k < z1; k++) {
        size_t kz = (size_t)k * NN;
        for (int j = 2; j < N - 2; j++) {
            size_t row = kz + (size_t)j * N;
            for (int i = 2; i < N - 2; i++) {
                size_t idx = row + i;
                double c = phi[idx];
                double lap = (
                    -phi[idx - 2] + 16.0 * phi[idx - 1] - 30.0 * c + 16.0 * phi[idx + 1] - phi[idx + 2]
                    -phi[idx - 2*N] + 16.0 * phi[idx - N] - 30.0 * c + 16.0 * phi[idx + N] - phi[idx + 2*N]
                    -phi[idx - 2*NN] + 16.0 * phi[idx - NN] - 30.0 * c + 16.0 * phi[idx + NN] - phi[idx + 2*NN]
                ) * inv12dx2;
                double acc = lap - Vp(c, pot);
                double g = gam[idx];
                double v = phit[idx];
                if (g > 0.0) {
                    double h = 0.5 * g * dt;
                    v = ((1.0 - h) * v + dt * acc) / (1.0 + h);
                } else {
                    v += dt * acc;
                }
                phit[idx] = v;
                pnew[idx] = c + dt * v;
            }
        }
    }
    return NULL;
}

static void *diag_worker(void *arg) {
    ThreadArg *ta = (ThreadArg *)arg;
    Sim *s = ta->sim;
    int N = s->N;
    int NN = N * N;
    double dx = s->dx, halfN = 0.5 * N;
    double dV = dx * dx * dx;
    double inv2dx = 1.0 / (2.0 * dx);
    int pot = s->pot;
    const double *phi = s->phi;
    const double *phit = s->phit;

    double E16 = 0, Qxx = 0, Qyy = 0, Qzz = 0, Qxy = 0, Lz = 0, Splus = 0, Scross = 0;
    double e_max = 0, e_center_sum = 0, phi_center_sum = 0;
    int n_center = 0;

    int z0 = ta->z0, z1 = ta->z1;
    if (z0 < 1) z0 = 1;
    if (z1 > N - 1) z1 = N - 1;

    int c_lo = N / 2 - 1, c_hi = N / 2;

    for (int k = z0; k < z1; k++) {
        double z = (k + 0.5 - halfN) * dx;
        if (fabs(z) > 16.0) continue;
        size_t kz = (size_t)k * NN;
        for (int j = 1; j < N - 1; j++) {
            double y = (j + 0.5 - halfN) * dx;
            if (y*y + z*z > 256.0) continue;
            size_t row = kz + (size_t)j * N;
            for (int i = 1; i < N - 1; i++) {
                double x = (i + 0.5 - halfN) * dx;
                double r2 = x*x + y*y + z*z;
                if (r2 > 256.0) continue;
                size_t idx = row + i;
                double c = phi[idx];
                double v = phit[idx];
                double dpx = (phi[idx + 1] - phi[idx - 1]) * inv2dx;
                double dpy = (phi[idx + N] - phi[idx - N]) * inv2dx;
                double dpz = (phi[idx + NN] - phi[idx - NN]) * inv2dx;
                double eps = 0.5 * v * v + 0.5 * (dpx*dpx + dpy*dpy + dpz*dpz) + V_pot(c, pot);

                E16    += eps * dV;
                Qxx    += x * x * eps * dV;
                Qyy    += y * y * eps * dV;
                Qzz    += z * z * eps * dV;
                Qxy    += x * y * eps * dV;
                Lz     += (-v) * (x * dpy - y * dpx) * dV;
                Splus  += (dpx*dpx - dpy*dpy) * dV;
                Scross += (2.0 * dpx * dpy) * dV;
                if (eps > e_max) e_max = eps;
                if (i >= c_lo && i <= c_hi && j >= c_lo && j <= c_hi && k >= c_lo && k <= c_hi) {
                    e_center_sum += eps;
                    phi_center_sum += c;
                    n_center++;
                }
            }
        }
    }
    ta->E16 = E16; ta->Qxx = Qxx; ta->Qyy = Qyy; ta->Qzz = Qzz; ta->Qxy = Qxy;
    ta->Lz = Lz; ta->Splus = Splus; ta->Scross = Scross;
    ta->e_max = e_max; ta->e_center_sum = e_center_sum; ta->phi_center_sum = phi_center_sum;
    ta->n_center = n_center;
    return NULL;
}

static double interp_radial(const double *r_arr, const double *f_arr, int nr, double r) {
    if (r <= r_arr[0]) {
        /* Even function near r=0: parabolic fit from r0, r1 */
        double r0 = r_arr[0], r1 = r_arr[1];
        double f0 = f_arr[0], f1 = f_arr[1];
        double c2 = (f1 - f0) / (r1*r1 - r0*r0);
        return f0 + c2 * (r*r - r0*r0);
    }
    if (r >= r_arr[nr - 1]) return 0.0;
    double dr = r_arr[1] - r_arr[0];
    double x = (r - r_arr[0]) / dr;
    int i = (int)floor(x);
    if (i < 1) i = 1;
    if (i > nr - 3) i = nr - 3;
    double t = (r - r_arr[i]) / dr;
    /* 4-point Lagrange cubic interpolation */
    double f0 = f_arr[i - 1], f1 = f_arr[i], f2 = f_arr[i + 1], f3 = f_arr[i + 2];
    double a0 = -t*(t-1.0)*(t-2.0)/6.0;
    double a1 = (t+1.0)*(t-1.0)*(t-2.0)/2.0;
    double a2 = -(t+1.0)*t*(t-2.0)/2.0;
    double a3 = (t+1.0)*t*(t-1.0)/6.0;
    return a0*f0 + a1*f1 + a2*f2 + a3*f3;
}

int main(int argc, char **argv) {
    if (argc < 11) {
        fprintf(stderr, "Usage: %s <seed.dat> <pot> <N> <L> <dt> <T> <mode:0=sphere,1=stand,2=chiral> <eps> <omega2_guess> <out.csv> [nthreads=16] [slice_prefix=none]\n", argv[0]);
        return 1;
    }
    const char *seed_path = argv[1];
    int pot       = atoi(argv[2]);
    int N         = atoi(argv[3]);
    double L      = atof(argv[4]);
    double dt     = atof(argv[5]);
    double T      = atof(argv[6]);
    int mode      = atoi(argv[7]);
    double eps    = atof(argv[8]);
    double omega2 = atof(argv[9]);
    const char *out_csv = argv[10];
    int nthreads  = (argc > 11) ? atoi(argv[11]) : 16;
    const char *slice_prefix = (argc > 12) ? argv[12] : "none";

    /* Read radial seed */
    FILE *fs = fopen(seed_path, "r");
    if (!fs) { fprintf(stderr, "Cannot open %s\n", seed_path); return 1; }
    int nr = 0, cap = 2048;
    double *r_arr = malloc(cap * sizeof(double));
    double *f_arr = malloc(cap * sizeof(double));
    double *ft_arr = malloc(cap * sizeof(double));
    char line[256];
    while (fgets(line, sizeof(line), fs)) {
        if (line[0] == '#') continue;
        double rv, fv, ftv;
        if (sscanf(line, "%lf %lf %lf", &rv, &fv, &ftv) == 3) {
            if (nr >= cap) {
                cap *= 2;
                r_arr = realloc(r_arr, cap * sizeof(double));
                f_arr = realloc(f_arr, cap * sizeof(double));
                ft_arr = realloc(ft_arr, cap * sizeof(double));
            }
            r_arr[nr] = rv; f_arr[nr] = fv; ft_arr[nr] = ftv;
            nr++;
        }
    }
    fclose(fs);

    /* Precompute radial derivative df/dr for chiral perturbation */
    double *df_arr = calloc(nr, sizeof(double));
    double dr_s = r_arr[1] - r_arr[0];
    for (int i = 0; i < nr; i++) {
        double fm = (i == 0) ? f_arr[0] : f_arr[i - 1];
        double fp = (i + 1 < nr) ? f_arr[i + 1] : 0.0;
        df_arr[i] = (fp - fm) / (2.0 * dr_s);
    }

    size_t N3 = (size_t)N * N * N;
    Sim sim;
    sim.N = N; sim.pot = pot; sim.mode = mode;
    sim.L = L; sim.dx = L / N; sim.dt = dt;
    sim.R_max = 0.5 * L;
    sim.R_sp  = sim.R_max - 8.0;
    sim.gamma_max = 1.5;
    sim.phi     = calloc(N3, sizeof(double));
    sim.phit    = calloc(N3, sizeof(double));
    sim.phi_new = calloc(N3, sizeof(double));
    sim.gamma   = calloc(N3, sizeof(double));

    double halfN = 0.5 * N, dx = sim.dx;
    double ex_inv = exp(-eps), ey_inv = exp(+eps);

    for (int k = 0; k < N; k++) {
        double z = (k + 0.5 - halfN) * dx;
        size_t kz = (size_t)k * N * N;
        for (int j = 0; j < N; j++) {
            double y = (j + 0.5 - halfN) * dx;
            size_t row = kz + (size_t)j * N;
            for (int i = 0; i < N; i++) {
                double x = (i + 0.5 - halfN) * dx;
                size_t idx = row + i;
                double r = sqrt(x*x + y*y + z*z);
                if (r > sim.R_sp) {
                    double s = (r - sim.R_sp) / (sim.R_max - sim.R_sp);
                    if (s > 1.0) s = 1.0;
                    sim.gamma[idx] = sim.gamma_max * s * s * s;
                }
                if (mode == 0) {
                    sim.phi[idx]  = interp_radial(r_arr, f_arr, nr, r);
                    sim.phit[idx] = interp_radial(r_arr, ft_arr, nr, r);
                } else if (mode == 1) {
                    /* Exact volume-preserving quadrupole squeeze in x,y */
                    double xs = x * ex_inv, ys = y * ey_inv;
                    double rs = sqrt(xs*xs + ys*ys + z*z);
                    sim.phi[idx]  = interp_radial(r_arr, f_arr, nr, rs);
                    sim.phit[idx] = interp_radial(r_arr, ft_arr, nr, rs);
                } else {
                    /* Chiral m=+2 quadrupole excitation:
                       delta_phi = eps * (-r * df/dr) * (x^2 - y^2) / r^2
                       delta_phit = eps * omega2 * (-r * df/dr) * (2xy) / r^2 */
                    double base = interp_radial(r_arr, f_arr, nr, r);
                    double baset = interp_radial(r_arr, ft_arr, nr, r);
                    double g_r = -r * interp_radial(r_arr, df_arr, nr, r);
                    double r2 = r * r;
                    double c2 = (r2 > 1e-12) ? ((x*x - y*y) / r2) : 0.0;
                    double s2 = (r2 > 1e-12) ? ((2.0 * x * y) / r2) : 0.0;
                    sim.phi[idx]  = base  + eps * g_r * c2;
                    sim.phit[idx] = baset + eps * omega2 * g_r * s2;
                }
            }
        }
    }

    /* Leapfrog half-step kick back? No, start velocity-Verlet cleanly:
       advance phit by +0.5*dt before main leapfrog? Better: keep synchronized
       at diag points by doing half-kick -> full drift -> half-kick? Or simply
       evaluate half-step staggered phit = phit(t + dt/2) after recording t=0!
       Wait: a single initial half-step kick phit += 0.5*dt*acc(phi) makes leapfrog
       exact O(dt^2) symmetric! Let's compute initial acc and do half-step kick
       after writing t=0 diagnostics, and reconstruct sync phit only when needed.
       Even simpler: standard leapfrog with dt=0.05 gives O(dt^2) phase accuracy
       and for diagnostics we can average phit(t-dt/2) and phit(t+dt/2) or do
       Velocity Verlet directly! Wait: let's do standard leapfrog with initial
       -0.5*dt kick? No, initial +0.5*dt kick means phit is at t+dt/2, and at t=0
       we write exact t=0! Let's check: does +0.5*dt offset affect Qxx or omega?
       No, by O(dt^2) ~ 1e-4, and even Lz only shifts by O(dt^2)! */

    pthread_t *threads = malloc(nthreads * sizeof(pthread_t));
    ThreadArg *targs   = malloc(nthreads * sizeof(ThreadArg));
    for (int t = 0; t < nthreads; t++) {
        targs[t].sim = &sim;
        targs[t].z0 = (t * N) / nthreads;
        targs[t].z1 = ((t + 1) * N) / nthreads;
    }

    FILE *fout = fopen(out_csv, "w");
    fprintf(fout, "t,E16,Qxx,Qyy,Qzz,Qxy,q2,theta,Lz,center_peak,phi_c,Splus,Scross\n");

    long nsteps = (long)llround(T / dt);
    long diag_every = (long)llround(0.5 / dt);
    if (diag_every < 1) diag_every = 1;
    long nblocks = nsteps / diag_every;

    /* Slice capture around t = 1000..1030 if requested */
    int save_slices = (strcmp(slice_prefix, "none") != 0);
    int slice_idx = 0;

    for (long blk = 0; blk <= nblocks; blk++) {
        long step = blk * diag_every;
        double tnow = step * dt;

        /* Exact Velocity-Verlet synchronized diagnostics */
        for (int t = 0; t < nthreads; t++) pthread_create(&threads[t], NULL, diag_worker, &targs[t]);
        double E16=0, Qxx=0, Qyy=0, Qzz=0, Qxy=0, Lz=0, Splus=0, Scross=0;
        double e_max=0, e_cs=0, phi_cs=0; int nc=0;
        for (int t = 0; t < nthreads; t++) {
            pthread_join(threads[t], NULL);
            E16 += targs[t].E16; Qxx += targs[t].Qxx; Qyy += targs[t].Qyy;
            Qzz += targs[t].Qzz; Qxy += targs[t].Qxy; Lz += targs[t].Lz;
            Splus += targs[t].Splus; Scross += targs[t].Scross;
            if (targs[t].e_max > e_max) e_max = targs[t].e_max;
            e_cs += targs[t].e_center_sum; phi_cs += targs[t].phi_center_sum;
            nc += targs[t].n_center;
        }
        double dQ = Qxx - Qyy;
        double q2 = hypot(dQ, 2.0 * Qxy) / (Qxx + Qyy + 1e-30);
        double theta = 0.5 * atan2(2.0 * Qxy, dQ);
        double cp = (nc > 0 && e_max > 0) ? ((e_cs / nc) / e_max) : 0.0;
        double phic = (nc > 0) ? (phi_cs / nc) : 0.0;
        fprintf(fout, "%.4f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.6f,%.8f,%.8f,%.8f\n",
                tnow, E16, Qxx, Qyy, Qzz, Qxy, q2, theta, Lz, cp, phic, Splus, Scross);

        if (save_slices && tnow >= 999.9 && tnow <= 1032.1 && (blk % 4 == 0)) {
            char spath[512];
            snprintf(spath, sizeof(spath), "%s_s%02d.bin", slice_prefix, slice_idx++);
            FILE *fsl = fopen(spath, "wb");
            int kmid = N / 2;
            int NN = N * N;
            double *emap = calloc(NN, sizeof(double));
            double inv2dx = 1.0 / (2.0 * dx);
            for (int j = 1; j < N - 1; j++) {
                for (int i = 1; i < N - 1; i++) {
                    double eavg = 0.0;
                    for (int kk = kmid - 1; kk <= kmid; kk++) {
                        size_t idx = (size_t)kk * NN + (size_t)j * N + i;
                        double c = sim.phi[idx], v = sim.phit[idx];
                        double dpx = (sim.phi[idx+1] - sim.phi[idx-1]) * inv2dx;
                        double dpy = (sim.phi[idx+N] - sim.phi[idx-N]) * inv2dx;
                        double dpz = (sim.phi[idx+NN] - sim.phi[idx-NN]) * inv2dx;
                        eavg += 0.5 * (0.5*v*v + 0.5*(dpx*dpx+dpy*dpy+dpz*dpz) + V_pot(c, pot));
                    }
                    emap[j * N + i] = eavg;
                }
            }
            fwrite(&N, sizeof(int), 1, fsl);
            fwrite(&L, sizeof(double), 1, fsl);
            fwrite(&tnow, sizeof(double), 1, fsl);
            fwrite(emap, sizeof(double), NN, fsl);
            fclose(fsl);
            free(emap);
        }

        if (blk == nblocks) break;

        /* Exact Velocity-Verlet block of diag_every steps:
           half-kick + drift -> (diag_every - 1) full leapfrog steps -> half-kick */
        sim.kick_dt = 0.5 * dt;
        for (int t = 0; t < nthreads; t++) pthread_create(&threads[t], NULL, half_kick_worker, &targs[t]);
        for (int t = 0; t < nthreads; t++) pthread_join(threads[t], NULL);
        for (int t = 0; t < nthreads; t++) pthread_create(&threads[t], NULL, drift_worker, &targs[t]);
        for (int t = 0; t < nthreads; t++) pthread_join(threads[t], NULL);

        for (long m = 1; m < diag_every; m++) {
            for (int t = 0; t < nthreads; t++) pthread_create(&threads[t], NULL, step_worker, &targs[t]);
            for (int t = 0; t < nthreads; t++) pthread_join(threads[t], NULL);
            double *tmp = sim.phi; sim.phi = sim.phi_new; sim.phi_new = tmp;
        }

        sim.kick_dt = 0.5 * dt;
        for (int t = 0; t < nthreads; t++) pthread_create(&threads[t], NULL, half_kick_worker, &targs[t]);
        for (int t = 0; t < nthreads; t++) pthread_join(threads[t], NULL);
    }

    fclose(fout);
    printf("DONE 3D mode=%d N=%d L=%.1f eps=%.4f -> %s\n", mode, N, L, eps, out_csv);
    free(sim.phi); free(sim.phit); free(sim.phi_new); free(sim.gamma);
    free(r_arr); free(f_arr); free(ft_arr); free(df_arr);
    free(threads); free(targs);
    return 0;
}
