/*
 * osc3d.c — Multi-threaded 3+1D real scalar field PDE solver for off-axis oscillon mergers.
 *   d_tt phi = lap_4th(phi) - V'(phi) - damp(r) * d_t phi
 *
 * Models:
 *   0: phi^6: V(phi) = 0.5*phi^2 - 0.25*phi^4 + (g/6)*phi^6
 *   1: axion monodromy alpha=0.5: V(phi) = sqrt(1 + phi^2) - 1
 *   2: logarithmic: V(phi) = 0.5*log(1 + phi^2)
 *
 * Features:
 *   - 4th-order 13-point 3D spatial Laplacian (O(dx^4), periodic outside spherical sponge)
 *   - Velocity Verlet symplectic update with smooth spherical absorbing sponge r > R_sp
 *   - Multi-threaded via POSIX pthreads across z-slabs
 *   - Lorentz-boosted initialization of two aged 1D spherical oscillon profiles at (+/- x0, +/- b/2, 0)
 *     with optional relative phase shift (0 = in-phase, pi = opposite sign phi -> -phi, pi -> -pi)
 *   - Full 3D diagnostics:
 *       E_core(R=16), L_z(R=16), central energy e(0) vs e_max (filled-core check!),
 *       3D energy second-moment tensor Q_ij (xx, yy, zz, xy, xz, yz) -> bar phase, q2, triaxial axes,
 *       exact stress-energy quadrupole GW strains h_+ = int(phi_x^2 - phi_y^2) d^3x,
 *       h_x = 2 int(phi_x phi_y) d^3x (zero time-derivative noise!)
 *   - Optional equatorial (z=0) and meridional (y=0) energy-density snapshot PPM/binary dumps
 */
#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct {
    int N;          /* grid size per axis (N^3 total) */
    double L;       /* box length [-L/2, L/2]^3 */
    double dx;
    double dt;
    int model;
    double g;
    double R_sp;    /* sponge inner radius */
    double damp_max;
    int n_threads;

    double *phi;
    double *pi;
    double *acc;
    double *damp;
} Sim3D;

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

static inline size_t idx3(int N, int i, int j, int k) {
    return ((size_t)k * (size_t)N + (size_t)j) * (size_t)N + (size_t)i;
}

/* ---------- Multi-threaded kernel ---------- */
typedef struct {
    Sim3D *s;
    int k_start;
    int k_end;
    int phase; /* 0 = acc + half-kick + drift; 1 = acc + implicit half-kick; 2 = diag */
    double dt;
    /* Diagnostic partial sums */
    double E_tot, E_core, Lz_core, e_max;
    double Qxx, Qyy, Qzz, Qxy, Qxz, Qyz;
    double h_plus, h_cross;
    double h_plus_all, h_cross_all;
} WorkerArg;

static void *worker_step(void *arg) {
    WorkerArg *w = (WorkerArg *)arg;
    Sim3D *s = w->s;
    const int N = s->N;
    const double inv12dx2 = 1.0 / (12.0 * s->dx * s->dx);
    const double dt = w->dt;
    const double hdt = 0.5 * dt;
    const int model = s->model;
    const double g = s->g;
    const double *phi = s->phi;
    double *pi = s->pi;
    double *acc = s->acc;
    const double *damp = s->damp;
    const size_t N2 = (size_t)N * (size_t)N;

    if (w->phase == 0) {
        /* Compute acceleration (force without damping) + first half-kick + drift */
        for (int k = w->k_start; k < w->k_end; ++k) {
            int km2 = (k - 2 + N) % N, km1 = (k - 1 + N) % N;
            int kp1 = (k + 1) % N,     kp2 = (k + 2) % N;
            size_t zk  = (size_t)k   * N2;
            size_t zkm2 = (size_t)km2 * N2, zkm1 = (size_t)km1 * N2;
            size_t zkp1 = (size_t)kp1 * N2, zkp2 = (size_t)kp2 * N2;
            for (int j = 0; j < N; ++j) {
                int jm2 = (j - 2 + N) % N, jm1 = (j - 1 + N) % N;
                int jp1 = (j + 1) % N,     jp2 = (j + 2) % N;
                size_t row   = zk + (size_t)j * N;
                size_t rowm2 = zk + (size_t)jm2 * N, rowm1 = zk + (size_t)jm1 * N;
                size_t rowp1 = zk + (size_t)jp1 * N, rowp2 = zk + (size_t)jp2 * N;
                size_t jN = (size_t)j * N;
                for (int i = 0; i < N; ++i) {
                    int im2 = (i - 2 + N) % N, im1 = (i - 1 + N) % N;
                    int ip1 = (i + 1) % N,     ip2 = (i + 2) % N;
                    size_t id = row + i;
                    double fc = phi[id];
                    double lap = (
                        -phi[row + im2] + 16.0 * phi[row + im1]
                        + 16.0 * phi[row + ip1] - phi[row + ip2]
                        - phi[rowm2 + i] + 16.0 * phi[rowm1 + i]
                        + 16.0 * phi[rowp1 + i] - phi[rowp2 + i]
                        - phi[zkm2 + jN + i] + 16.0 * phi[zkm1 + jN + i]
                        + 16.0 * phi[zkp1 + jN + i] - phi[zkp2 + jN + i]
                        - 90.0 * fc
                    ) * inv12dx2;
                    double f_acc = lap - Vprime(model, g, fc);
                    double d = damp[id];
                    double p_half = (pi[id] * (1.0 - 0.5 * hdt * d) + hdt * f_acc) / (1.0 + 0.5 * hdt * d);
                    pi[id] = p_half;
                    acc[id] = fc + dt * p_half; /* store new phi in acc buffer temporarily */
                }
            }
        }
    } else if (w->phase == 1) {
        /* Second half-kick using updated phi (already swapped into s->phi) */
        for (int k = w->k_start; k < w->k_end; ++k) {
            int km2 = (k - 2 + N) % N, km1 = (k - 1 + N) % N;
            int kp1 = (k + 1) % N,     kp2 = (k + 2) % N;
            size_t zk  = (size_t)k   * N2;
            size_t zkm2 = (size_t)km2 * N2, zkm1 = (size_t)km1 * N2;
            size_t zkp1 = (size_t)kp1 * N2, zkp2 = (size_t)kp2 * N2;
            for (int j = 0; j < N; ++j) {
                int jm2 = (j - 2 + N) % N, jm1 = (j - 1 + N) % N;
                int jp1 = (j + 1) % N,     jp2 = (j + 2) % N;
                size_t row   = zk + (size_t)j * N;
                size_t rowm2 = zk + (size_t)jm2 * N, rowm1 = zk + (size_t)jm1 * N;
                size_t rowp1 = zk + (size_t)jp1 * N, rowp2 = zk + (size_t)jp2 * N;
                size_t jN = (size_t)j * N;
                for (int i = 0; i < N; ++i) {
                    int im2 = (i - 2 + N) % N, im1 = (i - 1 + N) % N;
                    int ip1 = (i + 1) % N,     ip2 = (i + 2) % N;
                    size_t id = row + i;
                    double fc = phi[id];
                    double lap = (
                        -phi[row + im2] + 16.0 * phi[row + im1]
                        + 16.0 * phi[row + ip1] - phi[row + ip2]
                        - phi[rowm2 + i] + 16.0 * phi[rowm1 + i]
                        + 16.0 * phi[rowp1 + i] - phi[rowp2 + i]
                        - phi[zkm2 + jN + i] + 16.0 * phi[zkm1 + jN + i]
                        + 16.0 * phi[zkp1 + jN + i] - phi[zkp2 + jN + i]
                        - 90.0 * fc
                    ) * inv12dx2;
                    double f_acc = lap - Vprime(model, g, fc);
                    double d = damp[id];
                    pi[id] = (pi[id] * (1.0 - 0.5 * hdt * d) + hdt * f_acc) / (1.0 + 0.5 * hdt * d);
                }
            }
        }
    } else if (w->phase == 2) {
        /* Full 3D diagnostics */
        const double dx = s->dx;
        const double dV = dx * dx * dx;
        const double inv12dx = 1.0 / (12.0 * dx);
        const double halfL = 0.5 * s->L;
        const double Rcore2 = 16.0 * 16.0;
        double E_tot = 0, E_core = 0, Lz_core = 0, e_max = 0;
        double Qxx = 0, Qyy = 0, Qzz = 0, Qxy = 0, Qxz = 0, Qyz = 0;
        double hp = 0, hx = 0, hp_all = 0, hx_all = 0;

        for (int k = w->k_start; k < w->k_end; ++k) {
            double z = (k + 0.5) * dx - halfL;
            int km2 = (k - 2 + N) % N, km1 = (k - 1 + N) % N;
            int kp1 = (k + 1) % N,     kp2 = (k + 2) % N;
            size_t zk  = (size_t)k   * N2;
            size_t zkm2 = (size_t)km2 * N2, zkm1 = (size_t)km1 * N2;
            size_t zkp1 = (size_t)kp1 * N2, zkp2 = (size_t)kp2 * N2;
            for (int j = 0; j < N; ++j) {
                double y = (j + 0.5) * dx - halfL;
                int jm2 = (j - 2 + N) % N, jm1 = (j - 1 + N) % N;
                int jp1 = (j + 1) % N,     jp2 = (j + 2) % N;
                size_t row   = zk + (size_t)j * N;
                size_t rowm2 = zk + (size_t)jm2 * N, rowm1 = zk + (size_t)jm1 * N;
                size_t rowp1 = zk + (size_t)jp1 * N, rowp2 = zk + (size_t)jp2 * N;
                size_t jN = (size_t)j * N;
                for (int i = 0; i < N; ++i) {
                    double x = (i + 0.5) * dx - halfL;
                    int im2 = (i - 2 + N) % N, im1 = (i - 1 + N) % N;
                    int ip1 = (i + 1) % N,     ip2 = (i + 2) % N;
                    size_t id = row + i;
                    double fc = phi[id];
                    double pc = pi[id];
                    double fx = (phi[row + im2] - 8.0 * phi[row + im1] + 8.0 * phi[row + ip1] - phi[row + ip2]) * inv12dx;
                    double fy = (phi[rowm2 + i] - 8.0 * phi[rowm1 + i] + 8.0 * phi[rowp1 + i] - phi[rowp2 + i]) * inv12dx;
                    double fz = (phi[zkm2 + jN + i] - 8.0 * phi[zkm1 + jN + i] + 8.0 * phi[zkp1 + jN + i] - phi[zkp2 + jN + i]) * inv12dx;
                    double ed = 0.5 * (pc * pc + fx * fx + fy * fy + fz * fz) + Vpot(model, g, fc);
                    double r2 = x * x + y * y + z * z;
                    E_tot += ed * dV;
                    hp_all += (fx * fx - fy * fy) * dV;
                    hx_all += 2.0 * (fx * fy) * dV;
                    if (r2 <= Rcore2) {
                        double edV = ed * dV;
                        E_core += edV;
                        if (ed > e_max) e_max = ed;
                        /* Field angular momentum density: l_z = -pi * (x * fy - y * fx) */
                        Lz_core += (-pc * (x * fy - y * fx)) * dV;
                        Qxx += edV * x * x;
                        Qyy += edV * y * y;
                        Qzz += edV * z * z;
                        Qxy += edV * x * y;
                        Qxz += edV * x * z;
                        Qyz += edV * y * z;
                        hp  += (fx * fx - fy * fy) * dV;
                        hx  += 2.0 * (fx * fy) * dV;
                    }
                }
            }
        }
        w->E_tot = E_tot; w->E_core = E_core; w->Lz_core = Lz_core; w->e_max = e_max;
        w->Qxx = Qxx; w->Qyy = Qyy; w->Qzz = Qzz;
        w->Qxy = Qxy; w->Qxz = Qxz; w->Qyz = Qyz;
        w->h_plus = hp; w->h_cross = hx;
        w->h_plus_all = hp_all; w->h_cross_all = hx_all;
    }
    return NULL;
}

static void dispatch_phase(Sim3D *s, int phase, WorkerArg *args) {
    pthread_t th[32];
    int nt = s->n_threads;
    int base = s->N / nt, rem = s->N % nt, cur = 0;
    for (int t = 0; t < nt; ++t) {
        int len = base + (t < rem ? 1 : 0);
        args[t].s = s;
        args[t].k_start = cur;
        args[t].k_end = cur + len;
        args[t].phase = phase;
        args[t].dt = s->dt;
        cur += len;
        if (t > 0) pthread_create(&th[t], NULL, worker_step, &args[t]);
    }
    worker_step(&args[0]);
    for (int t = 1; t < nt; ++t) pthread_join(th[t], NULL);
}

static void step_sim(Sim3D *s, WorkerArg *args) {
    dispatch_phase(s, 0, args);
    /* Swap phi and acc (acc holds phi_new) */
    double *tmp = s->phi;
    s->phi = s->acc;
    s->acc = tmp;
    dispatch_phase(s, 1, args);
}

/* ---------- Profile loader & Lorentz-boosted 3D embedding ---------- */
typedef struct {
    int N_r;
    double dr;
    int model;
    double g;
    double omega;
    double E_1d;
    double r_rms;
    double *f;
    double *p;
} Profile1D;

static Profile1D load_profile(const char *path) {
    Profile1D pr;
    memset(&pr, 0, sizeof(pr));
    FILE *fp = fopen(path, "rb");
    if (!fp) { fprintf(stderr, "ERROR: cannot open profile %s\n", path); exit(1); }
    fread(&pr.N_r, sizeof(int), 1, fp);
    fread(&pr.dr, sizeof(double), 1, fp);
    fread(&pr.model, sizeof(int), 1, fp);
    fread(&pr.g, sizeof(double), 1, fp);
    fread(&pr.omega, sizeof(double), 1, fp);
    fread(&pr.E_1d, sizeof(double), 1, fp);
    fread(&pr.r_rms, sizeof(double), 1, fp);
    pr.f = calloc(pr.N_r, sizeof(double));
    pr.p = calloc(pr.N_r, sizeof(double));
    fread(pr.f, sizeof(double), pr.N_r, fp);
    fread(pr.p, sizeof(double), pr.N_r, fp);
    fclose(fp);
    return pr;
}

static inline void sample_profile(const Profile1D *pr, double r, double *fv, double *pv, double *frv) {
    double max_r = (pr->N_r - 3) * pr->dr;
    if (r >= max_r) { *fv = 0; *pv = 0; *frv = 0; return; }
    double u = r / pr->dr;
    int i = (int)u;
    double t = u - i;
    double f0 = pr->f[i], f1 = pr->f[i + 1];
    double p0 = pr->p[i], p1 = pr->p[i + 1];
    *fv = f0 + t * (f1 - f0);
    *pv = p0 + t * (p1 - p0);
    if (r < 1e-9) { *frv = 0.0; }
    else {
        int im = (i > 0) ? i - 1 : 0;
        double d0 = (pr->f[i + 1] - pr->f[im]) / ((i > 0 ? 2.0 : 1.0) * pr->dr);
        double d1 = (pr->f[i + 2] - pr->f[i]) / (2.0 * pr->dr);
        *frv = d0 + t * (d1 - d0);
    }
}

/* Add a Lorentz-boosted oscillon moving along x with velocity vx, centered at (cx, cy, cz),
 * multiplied by sign_phase (+1 or -1 for 0 or pi phase shift).
 * Note: For small v, exact boost at t=0 has x' = gamma*(x-cx), t' = -gamma*vx*(x-cx).
 * Since profile is saved at peak (p ~ 0), first-order exact boost is:
 *   phi(x,0) = f(r') + t' * p(r')  (plus -0.5 * t'^2 * omega^2 * f(r') for 2nd order!)
 *   pi(x,0)  = gamma * (p(r') - vx * (x'/r') * f'(r')) - gamma * t' * omega^2 * f(r')
 */
static void add_oscillon(Sim3D *s, const Profile1D *pr,
                         double cx, double cy, double cz,
                         double vx, double sign_phase) {
    const int N = s->N;
    const double dx = s->dx;
    const double halfL = 0.5 * s->L;
    const double gam = 1.0 / sqrt(1.0 - vx * vx);
    const double w2 = pr->omega * pr->omega;
    const double Rcut = 22.0;

    for (int k = 0; k < N; ++k) {
        double z = (k + 0.5) * dx - halfL - cz;
        for (int j = 0; j < N; ++j) {
            double y = (j + 0.5) * dx - halfL - cy;
            double yz2 = y * y + z * z;
            if (yz2 > Rcut * Rcut) continue;
            for (int i = 0; i < N; ++i) {
                double x = (i + 0.5) * dx - halfL - cx;
                double xp = gam * x;
                double r = sqrt(xp * xp + yz2);
                if (r > Rcut) continue;
                /* Smooth radial taper near Rcut to avoid any edge jump */
                double taper = 1.0;
                if (r > 18.0) {
                    double u = (r - 18.0) / 4.0;
                    taper = 1.0 - 3.0 * u * u + 2.0 * u * u * u;
                }
                double fv, pv, frv;
                sample_profile(pr, r, &fv, &pv, &frv);
                double tp = -gam * vx * x;
                /* Cosine evolution around peak: cos(w*tp) ~ 1 - 0.5*w^2*tp^2, sin(w*tp)/w ~ tp */
                double c = cos(pr->omega * tp);
                double sn = sin(pr->omega * tp);
                double f_loc = fv * c + (pv / pr->omega) * sn;
                double pt_loc = pv * c - pr->omega * fv * sn;
                double fx_rest = (r > 1e-9) ? (frv * (xp / r) * c) : 0.0;
                double pi_loc = gam * (pt_loc - vx * fx_rest);
                size_t id = idx3(N, i, j, k);
                s->phi[id] += sign_phase * taper * f_loc;
                s->pi[id]  += sign_phase * taper * pi_loc;
            }
        }
    }
}

/* Compute central energy density averaged over the central 2x2x2 cube */
static double central_energy(const Sim3D *s) {
    const int N = s->N;
    const int c0 = N / 2 - 1;
    const double dx = s->dx;
    const double inv2dx = 0.5 / dx;
    double sum = 0.0;
    for (int k = c0; k <= c0 + 1; ++k) {
        for (int j = c0; j <= c0 + 1; ++j) {
            for (int i = c0; i <= c0 + 1; ++i) {
                size_t id = idx3(N, i, j, k);
                double fc = s->phi[id], pc = s->pi[id];
                double fx = (s->phi[idx3(N, i + 1, j, k)] - s->phi[idx3(N, i - 1, j, k)]) * inv2dx;
                double fy = (s->phi[idx3(N, i, j + 1, k)] - s->phi[idx3(N, i, j - 1, k)]) * inv2dx;
                double fz = (s->phi[idx3(N, i, j, k + 1)] - s->phi[idx3(N, i, j, k - 1)]) * inv2dx;
                sum += 0.5 * (pc * pc + fx * fx + fy * fy + fz * fz) + Vpot(s->model, s->g, fc);
            }
        }
    }
    return sum / 8.0;
}

/* Dump equatorial z=mid and meridional y=mid energy slices to raw binary float32 for visualization */
static void dump_slices(const Sim3D *s, const char *prefix, double t) {
    const int N = s->N;
    const double dx = s->dx;
    const double inv2dx = 0.5 / dx;
    const int mid = N / 2;
    char fname[256];
    snprintf(fname, sizeof(fname), "%s_t%05d.bin", prefix, (int)llround(t));
    FILE *fp = fopen(fname, "wb");
    if (!fp) return;
    fwrite(&N, sizeof(int), 1, fp);
    fwrite(&s->L, sizeof(double), 1, fp);
    fwrite(&t, sizeof(double), 1, fp);
    float *buf = malloc((size_t)N * (size_t)N * sizeof(float));
    /* Slice 1: z = mid (x-y equatorial plane) */
    for (int j = 0; j < N; ++j) {
        int jm = (j - 1 + N) % N, jp = (j + 1) % N;
        for (int i = 0; i < N; ++i) {
            int im = (i - 1 + N) % N, ip = (i + 1) % N;
            double fc = s->phi[idx3(N, i, j, mid)];
            double pc = s->pi[idx3(N, i, j, mid)];
            double fx = (s->phi[idx3(N, ip, j, mid)] - s->phi[idx3(N, im, j, mid)]) * inv2dx;
            double fy = (s->phi[idx3(N, i, jp, mid)] - s->phi[idx3(N, i, jm, mid)]) * inv2dx;
            double fz = (s->phi[idx3(N, i, j, mid + 1)] - s->phi[idx3(N, i, j, mid - 1)]) * inv2dx;
            buf[j * N + i] = (float)(0.5 * (pc * pc + fx * fx + fy * fy + fz * fz) + Vpot(s->model, s->g, fc));
        }
    }
    fwrite(buf, sizeof(float), (size_t)N * N, fp);
    /* Slice 2: y = mid (x-z meridional plane) */
    for (int k = 0; k < N; ++k) {
        int km = (k - 1 + N) % N, kp = (k + 1) % N;
        for (int i = 0; i < N; ++i) {
            int im = (i - 1 + N) % N, ip = (i + 1) % N;
            double fc = s->phi[idx3(N, i, mid, k)];
            double pc = s->pi[idx3(N, i, mid, k)];
            double fx = (s->phi[idx3(N, ip, mid, k)] - s->phi[idx3(N, im, mid, k)]) * inv2dx;
            double fy = (s->phi[idx3(N, i, mid + 1, k)] - s->phi[idx3(N, i, mid - 1, k)]) * inv2dx;
            double fz = (s->phi[idx3(N, i, mid, kp)] - s->phi[idx3(N, i, mid, km)]) * inv2dx;
            buf[k * N + i] = (float)(0.5 * (pc * pc + fx * fx + fy * fy + fz * fz) + Vpot(s->model, s->g, fc));
        }
    }
    fwrite(buf, sizeof(float), (size_t)N * N, fp);
    /* Slice 3: z = mid raw phi */
    for (int j = 0; j < N; ++j)
        for (int i = 0; i < N; ++i)
            buf[j * N + i] = (float)s->phi[idx3(N, i, j, mid)];
    fwrite(buf, sizeof(float), (size_t)N * N, fp);
    free(buf);
    fclose(fp);
}

int main(int argc, char **argv) {
    if (argc < 11) {
        fprintf(stderr,
            "Usage: %s <profile.bin> <N> <L> <dt> <Tmax> <x0> <b> <vx> <phase_sign> <out.csv> [slice_prefix] [slice_dt] [single_mode]\n"
            "  phase_sign: +1 (in-phase) or -1 (out-of-phase pi)\n"
            "  single_mode: 0 (binary merger, default) or 1 (single oscillon rest control)\n",
            argv[0]);
        return 1;
    }
    const char *prof_path = argv[1];
    int N = atoi(argv[2]);
    double L = atof(argv[3]);
    double dt = atof(argv[4]);
    double Tmax = atof(argv[5]);
    double x0 = atof(argv[6]);
    double b = atof(argv[7]);
    double vx = atof(argv[8]);
    double phase_sign = atof(argv[9]);
    const char *csv_path = argv[10];
    const char *slice_prefix = (argc >= 12 && strcmp(argv[11], "-") != 0) ? argv[11] : NULL;
    double slice_dt = (argc >= 13) ? atof(argv[12]) : 250.0;
    int single_mode = (argc >= 14) ? atoi(argv[13]) : 0;
    double slice_tstart = (argc >= 15) ? atof(argv[14]) : 0.0;

    Profile1D pr = load_profile(prof_path);

    Sim3D sim;
    sim.N = N;
    sim.L = L;
    sim.dx = L / N;
    sim.dt = dt;
    sim.model = pr.model;
    sim.g = pr.g;
    sim.R_sp = 0.5 * L - 6.0; /* smooth 6-unit absorbing sponge at outer boundary */
    sim.damp_max = 0.4;
    sim.n_threads = 12;

    size_t N3 = (size_t)N * (size_t)N * (size_t)N;
    sim.phi  = calloc(N3, sizeof(double));
    sim.pi   = calloc(N3, sizeof(double));
    sim.acc  = calloc(N3, sizeof(double));
    sim.damp = calloc(N3, sizeof(double));

    /* Initialize spherical + box-edge absorbing sponge */
    double halfL = 0.5 * L;
    double R_max = halfL;
    for (int k = 0; k < N; ++k) {
        double z = (k + 0.5) * sim.dx - halfL;
        for (int j = 0; j < N; ++j) {
            double y = (j + 0.5) * sim.dx - halfL;
            for (int i = 0; i < N; ++i) {
                double x = (i + 0.5) * sim.dx - halfL;
                double r = sqrt(x * x + y * y + z * z);
                double d = 0.0;
                if (r > sim.R_sp) {
                    double s = (r - sim.R_sp) / (R_max - sim.R_sp);
                    if (s > 1.0) s = 1.0;
                    d = sim.damp_max * s * s * s;
                }
                sim.damp[idx3(N, i, j, k)] = d;
            }
        }
    }

    if (single_mode) {
        add_oscillon(&sim, &pr, 0.0, 0.0, 0.0, 0.0, 1.0);
    } else {
        /* Oscillon 1 at (-x0, -b/2, 0) moving +vx; Oscillon 2 at (+x0, +b/2, 0) moving -vx
         * Orbital angular momentum L_z = r x p -> (-x0)(0) - (-b/2)(+P) + (+x0)(0) - (+b/2)(-P) = +b * P > 0 (CCW!) */
        add_oscillon(&sim, &pr, -x0, -0.5 * b, 0.0, +vx, 1.0);
        add_oscillon(&sim, &pr, +x0, +0.5 * b, 0.0, -vx, phase_sign);
    }

    FILE *csv = fopen(csv_path, "w");
    if (!csv) { fprintf(stderr, "ERROR: cannot open %s\n", csv_path); return 1; }
    fprintf(csv, "t,E_tot,E_core,Lz_core,e_center,e_max,Qxx,Qyy,Qzz,Qxy,Qxz,Qyz,h_plus,h_cross,h_plus_all,h_cross_all\n");

    WorkerArg args[32];
    long steps = (long)llround(Tmax / dt);
    long diag_every = (long)llround(0.5 / dt); /* sample every 0.5 time units for clean carrier + GW spectrum! */
    if (diag_every < 1) diag_every = 1;
    long slice_every = (slice_prefix && slice_dt > 0) ? (long)llround(slice_dt / dt) : 0;

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    for (long s = 0; s <= steps; ++s) {
        double t = s * dt;
        if (s % diag_every == 0) {
            dispatch_phase(&sim, 2, args);
            double E_tot = 0, E_core = 0, Lz_core = 0, e_max = 0;
            double Qxx = 0, Qyy = 0, Qzz = 0, Qxy = 0, Qxz = 0, Qyz = 0;
            double hp = 0, hx = 0, hp_all = 0, hx_all = 0;
            for (int th = 0; th < sim.n_threads; ++th) {
                E_tot += args[th].E_tot;
                E_core += args[th].E_core;
                Lz_core += args[th].Lz_core;
                if (args[th].e_max > e_max) e_max = args[th].e_max;
                Qxx += args[th].Qxx; Qyy += args[th].Qyy; Qzz += args[th].Qzz;
                Qxy += args[th].Qxy; Qxz += args[th].Qxz; Qyz += args[th].Qyz;
                hp += args[th].h_plus; hx += args[th].h_cross;
                hp_all += args[th].h_plus_all; hx_all += args[th].h_cross_all;
            }
            double ec = central_energy(&sim);
            fprintf(csv, "%.4f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
                    t, E_tot, E_core, Lz_core, ec, e_max,
                    Qxx, Qyy, Qzz, Qxy, Qxz, Qyz, hp, hx, hp_all, hx_all);
            if (s % (diag_every * 400) == 0 || s == steps) {
                double M_re = Qxx - Qyy, M_im = 2.0 * Qxy;
                double Ixy = Qxx + Qyy;
                double q2 = (Ixy > 1e-9) ? hypot(M_re, M_im) / Ixy : 0.0;
                double ang = 0.5 * atan2(M_im, M_re);
                clock_gettime(CLOCK_MONOTONIC, &t1);
                double wall = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
                printf("[t=%7.1f | %5.1fs] E_core=%7.1f Lz=%7.2f q2=%.3f ang=%+.2f ec/emax=%.2f z/xy=%.2f\n",
                       t, wall, E_core, Lz_core, q2, ang, (e_max > 1e-9 ? ec / e_max : 0.0),
                       (Ixy > 1e-9 ? 2.0 * Qzz / Ixy : 0.0));
                fflush(stdout);
            }
        }
        if (slice_every > 0 && t >= slice_tstart - 1e-9 && s % slice_every == 0) {
            dump_slices(&sim, slice_prefix, t);
        }
        if (s < steps) step_sim(&sim, args);
    }

    fclose(csv);
    free(sim.phi); free(sim.pi); free(sim.acc); free(sim.damp);
    free(pr.f); free(pr.p);
    return 0;
}
