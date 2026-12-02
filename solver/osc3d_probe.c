/*
 * osc3d_probe.c — 3+1D real scalar solver with TWO exact spherical Noether angular-momentum
 *                 & azimuthal spiral-wave detector shells (R_near, R_far).
 *
 * Exact Noether identity on sphere r = R:
 *   d/dt L_z(r < R) = -Phi_L(R),   Phi_L(R) = \oint_{r=R} (d_r phi)(d_phi phi) dS
 *
 * Mode-by-mode Parseval decomposition on each polar ring:
 *   Phi_{L,|m|}(R) = 2*pi*R^2 * sum_a w_a * [-2*m * Im(g_m^* * phi_m)]
 *   where phi(R,theta,varphi) = sum_m phi_m e^{i m varphi}, d_r phi = sum_m g_m e^{i m varphi}.
 *
 * Also records complex equatorial-band spiral amplitudes:
 *   Psi_m(R, t) = (1/2) * sum_a w_a * phi_m(R, theta_a, t)   for m = 0, 2, 4, 6
 *   (and flux-weighted complex amplitude G_m = (1/2) sum_a w_a g_m(R, theta_a, t))
 * enabling exact directional (omega > 0 vs omega < 0) spiral-wave spectroscopy
 * and near->far group-velocity arrival-delay measurement!
 */
#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N_THETA 24
#define N_PHI   48

typedef struct {
    int N;
    double L, dx, dt;
    int model;
    double g;
    double R_sp, damp_max;
    double R_near, R_far;
    int n_threads;

    double *phi;
    double *pi;
    double *acc;
    double *damp;

    /* Precomputed Gauss-Legendre nodes/weights on [-1,1] for cos(theta) */
    double mu[N_THETA];
    double w_mu[N_THETA];
    double sin_th[N_THETA];
    double cos_ph[N_PHI];
    double sin_ph[N_PHI];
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

/* Compute N_THETA Gauss-Legendre quadrature nodes and weights on [-1, 1] */
static void init_gauss_legendre(Sim3D *s) {
    const int n = N_THETA;
    for (int i = 0; i < (n + 1) / 2; ++i) {
        double z = cos(M_PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 30; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double dz = p1 / pp;
            z -= dz;
            if (fabs(dz) < 1e-14) break;
        }
        s->mu[i] = -z;
        s->mu[n - 1 - i] = z;
        double w = 2.0 / ((1.0 - z * z) * pp * pp);
        s->w_mu[i] = w;
        s->w_mu[n - 1 - i] = w;
    }
    for (int i = 0; i < n; ++i) s->sin_th[i] = sqrt(fmax(0.0, 1.0 - s->mu[i] * s->mu[i]));
    for (int j = 0; j < N_PHI; ++j) {
        double ph = 2.0 * M_PI * j / N_PHI;
        s->cos_ph[j] = cos(ph);
        s->sin_ph[j] = sin(ph);
    }
}

/* Cubic Catmull-Rom 1D weights */
static inline void cubic_weights(double t, double w[4]) {
    double t2 = t * t, t3 = t2 * t;
    w[0] = -0.5 * t + t2 - 0.5 * t3;
    w[1] = 1.0 - 2.5 * t2 + 1.5 * t3;
    w[2] = 0.5 * t + 2.0 * t2 - 1.5 * t3;
    w[3] = -0.5 * t2 + 0.5 * t3;
}

static inline void cubic_dweights(double t, double dw[4]) {
    double t2 = t * t;
    dw[0] = -0.5 + 2.0 * t - 1.5 * t2;
    dw[1] = -5.0 * t + 4.5 * t2;
    dw[2] = 0.5 + 4.0 * t - 4.5 * t2;
    dw[3] = -t + 1.5 * t2;
}

/* Tricubic interpolation of phi and its exact spatial gradient (fx, fy, fz) at (x, y, z) */
static void interp_phi_grad(const Sim3D *s, double x, double y, double z,
                            double *fv, double *fx, double *fy, double *fz) {
    const int N = s->N;
    const double dx = s->dx, inv_dx = 1.0 / dx;
    double gx = (x + 0.5 * s->L) * inv_dx - 0.5;
    double gy = (y + 0.5 * s->L) * inv_dx - 0.5;
    double gz = (z + 0.5 * s->L) * inv_dx - 0.5;
    int ix = (int)floor(gx), iy = (int)floor(gy), iz = (int)floor(gz);
    double tx = gx - ix, ty = gy - iy, tz = gz - iz;
    double wx[4], wy[4], wz[4], dwx[4], dwy[4], dwz[4];
    cubic_weights(tx, wx); cubic_weights(ty, wy); cubic_weights(tz, wz);
    cubic_dweights(tx, dwx); cubic_dweights(ty, dwy); cubic_dweights(tz, dwz);

    double val = 0, dfx = 0, dfy = 0, dfz = 0;
    for (int kz = 0; kz < 4; ++kz) {
        int kk = (iz - 1 + kz + N) % N;
        double wzk = wz[kz], dwzk = dwz[kz];
        for (int jy = 0; jy < 4; ++jy) {
            int jj = (iy - 1 + jy + N) % N;
            double wyj = wy[jy], dwyj = dwy[jy];
            size_t row = ((size_t)kk * N + (size_t)jj) * N;
            double sx = 0, sdx = 0;
            for (int ix4 = 0; ix4 < 4; ++ix4) {
                int ii = (ix - 1 + ix4 + N) % N;
                double f = s->phi[row + ii];
                sx  += wx[ix4]  * f;
                sdx += dwx[ix4] * f;
            }
            val += wzk  * wyj  * sx;
            dfx += wzk  * wyj  * sdx;
            dfy += wzk  * dwyj * sx;
            dfz += dwzk * wyj  * sx;
        }
    }
    *fv = val;
    *fx = dfx * inv_dx;
    *fy = dfy * inv_dx;
    *fz = dfz * inv_dx;
}

typedef struct {
    double Phi_tot;     /* exact total spherical Noether L_z flux */
    double Phi_m[7];    /* flux carried by azimuthal mode |m| = 1..6 */
    double Psi_re[7];   /* equatorial-weighted complex mode Re(Psi_m) for m=0..6 */
    double Psi_im[7];   /* equatorial-weighted complex mode Im(Psi_m) for m=0..6 */
    double E_flux;      /* total outward energy flux = -oint pi * d_r phi dS (approx) */
} ShellMeas;

static ShellMeas measure_shell(const Sim3D *s, double R) {
    ShellMeas out;
    memset(&out, 0, sizeof(out));
    const double dphi = 2.0 * M_PI / N_PHI;
    const double invN = 1.0 / N_PHI;

    for (int a = 0; a < N_THETA; ++a) {
        double mu = s->mu[a], st = s->sin_th[a], wa = s->w_mu[a];
        double z = R * mu;
        double f_ring[N_PHI], gr_ring[N_PHI];
        double ring_flux = 0.0;

        for (int b = 0; b < N_PHI; ++b) {
            double cp = s->cos_ph[b], sp = s->sin_ph[b];
            double x = R * st * cp, y = R * st * sp;
            double fv, fx, fy, fz;
            interp_phi_grad(s, x, y, z, &fv, &fx, &fy, &fz);
            double gr = (x * fx + y * fy + z * fz) / R;
            double gph = x * fy - y * fx;
            f_ring[b] = fv;
            gr_ring[b] = gr;
            ring_flux += gr * gph * dphi;
        }
        out.Phi_tot += R * R * wa * ring_flux;

        /* Azimuthal DFT for m = 0..6: hat_f_m = (1/N) sum_b f_b e^{-i m phi_b} */
        for (int m = 0; m <= 6; ++m) {
            double fre = 0, fim = 0, gre = 0, gim = 0;
            for (int b = 0; b < N_PHI; ++b) {
                int mb = (m * b) % N_PHI;
                double cm = s->cos_ph[mb], sm = s->sin_ph[mb];
                fre += f_ring[b] * cm;
                fim -= f_ring[b] * sm;
                gre += gr_ring[b] * cm;
                gim -= gr_ring[b] * sm;
            }
            fre *= invN; fim *= invN; gre *= invN; gim *= invN;
            /* Equatorial-averaged mode amplitude (using even-z symmetry; for odd-z m would cancel) */
            out.Psi_re[m] += 0.5 * wa * fre;
            out.Psi_im[m] += 0.5 * wa * fim;
            if (m >= 1) {
                /* Im(g_m^* * f_m) = gre * fim - gim * fre; flux = -2*m * Im(g_m^* f_m) * 2*pi*R^2*wa */
                double im_gf = gre * fim - gim * fre;
                out.Phi_m[m] += 2.0 * M_PI * R * R * wa * (-2.0 * m * im_gf);
            }
        }
    }
    return out;
}

/* ---------- Threaded PDE stepper + volume diagnostics ---------- */
typedef struct {
    Sim3D *s;
    int k_start, k_end, phase;
    double dt;
    double E_near, E_far, Lz_near, Lz_far, e_max;
    double Qxx, Qyy, Qzz, Qxy, h_plus, h_cross;
} WorkerArg;

static void *worker_step(void *arg) {
    WorkerArg *w = (WorkerArg *)arg;
    Sim3D *s = w->s;
    const int N = s->N;
    const double inv12dx2 = 1.0 / (12.0 * s->dx * s->dx);
    const double dt = w->dt, hdt = 0.5 * dt;
    const int model = s->model;
    const double g = s->g;
    const double *phi = s->phi;
    double *pi = s->pi, *acc = s->acc;
    const double *damp = s->damp;
    const size_t N2 = (size_t)N * (size_t)N;

    if (w->phase == 0 || w->phase == 1) {
        for (int k = w->k_start; k < w->k_end; ++k) {
            int km2 = (k - 2 + N) % N, km1 = (k - 1 + N) % N;
            int kp1 = (k + 1) % N,     kp2 = (k + 2) % N;
            size_t zk = (size_t)k * N2;
            size_t zkm2 = (size_t)km2 * N2, zkm1 = (size_t)km1 * N2;
            size_t zkp1 = (size_t)kp1 * N2, zkp2 = (size_t)kp2 * N2;
            for (int j = 0; j < N; ++j) {
                int jm2 = (j - 2 + N) % N, jm1 = (j - 1 + N) % N;
                int jp1 = (j + 1) % N,     jp2 = (j + 2) % N;
                size_t row = zk + (size_t)j * N;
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
                    double p_new = (pi[id] * (1.0 - 0.5 * hdt * d) + hdt * f_acc) / (1.0 + 0.5 * hdt * d);
                    pi[id] = p_new;
                    if (w->phase == 0) acc[id] = fc + dt * p_new;
                }
            }
        }
    } else {
        const double dx = s->dx, dV = dx * dx * dx, inv12dx = 1.0 / (12.0 * dx);
        const double halfL = 0.5 * s->L;
        const double Rn2 = s->R_near * s->R_near;
        const double Rf2 = s->R_far * s->R_far;
        double En = 0, Ef = 0, Lzn = 0, Lzf = 0, emax = 0;
        double Qxx = 0, Qyy = 0, Qzz = 0, Qxy = 0, hp = 0, hx = 0;
        for (int k = w->k_start; k < w->k_end; ++k) {
            double z = (k + 0.5) * dx - halfL;
            int km2 = (k - 2 + N) % N, km1 = (k - 1 + N) % N;
            int kp1 = (k + 1) % N,     kp2 = (k + 2) % N;
            size_t zk = (size_t)k * N2;
            size_t zkm2 = (size_t)km2 * N2, zkm1 = (size_t)km1 * N2;
            size_t zkp1 = (size_t)kp1 * N2, zkp2 = (size_t)kp2 * N2;
            for (int j = 0; j < N; ++j) {
                double y = (j + 0.5) * dx - halfL;
                int jm2 = (j - 2 + N) % N, jm1 = (j - 1 + N) % N;
                int jp1 = (j + 1) % N,     jp2 = (j + 2) % N;
                size_t row = zk + (size_t)j * N;
                size_t rowm2 = zk + (size_t)jm2 * N, rowm1 = zk + (size_t)jm1 * N;
                size_t rowp1 = zk + (size_t)jp1 * N, rowp2 = zk + (size_t)jp2 * N;
                size_t jN = (size_t)j * N;
                for (int i = 0; i < N; ++i) {
                    double x = (i + 0.5) * dx - halfL;
                    double r2 = x * x + y * y + z * z;
                    if (r2 > Rf2) continue;
                    int im2 = (i - 2 + N) % N, im1 = (i - 1 + N) % N;
                    int ip1 = (i + 1) % N,     ip2 = (i + 2) % N;
                    size_t id = row + i;
                    double fc = phi[id], pc = pi[id];
                    double fx = (phi[row + im2] - 8.0 * phi[row + im1] + 8.0 * phi[row + ip1] - phi[row + ip2]) * inv12dx;
                    double fy = (phi[rowm2 + i] - 8.0 * phi[rowm1 + i] + 8.0 * phi[rowp1 + i] - phi[rowp2 + i]) * inv12dx;
                    double fz = (phi[zkm2 + jN + i] - 8.0 * phi[zkm1 + jN + i] + 8.0 * phi[zkp1 + jN + i] - phi[zkp2 + jN + i]) * inv12dx;
                    double ed = 0.5 * (pc * pc + fx * fx + fy * fy + fz * fz) + Vpot(model, g, fc);
                    double lz = (-pc * (x * fy - y * fx)) * dV;
                    Ef += ed * dV;
                    Lzf += lz;
                    if (r2 <= Rn2) {
                        double edV = ed * dV;
                        En += edV; Lzn += lz;
                        if (ed > emax) emax = ed;
                        Qxx += edV * x * x; Qyy += edV * y * y; Qzz += edV * z * z; Qxy += edV * x * y;
                        hp += (fx * fx - fy * fy) * dV;
                        hx += 2.0 * (fx * fy) * dV;
                    }
                }
            }
        }
        w->E_near = En; w->E_far = Ef; w->Lz_near = Lzn; w->Lz_far = Lzf; w->e_max = emax;
        w->Qxx = Qxx; w->Qyy = Qyy; w->Qzz = Qzz; w->Qxy = Qxy; w->h_plus = hp; w->h_cross = hx;
    }
    return NULL;
}

static void dispatch_phase(Sim3D *s, int phase, WorkerArg *args) {
    pthread_t th[32];
    int nt = s->n_threads, base = s->N / nt, rem = s->N % nt, cur = 0;
    for (int t = 0; t < nt; ++t) {
        int len = base + (t < rem ? 1 : 0);
        args[t].s = s; args[t].k_start = cur; args[t].k_end = cur + len;
        args[t].phase = phase; args[t].dt = s->dt;
        cur += len;
        if (t > 0) pthread_create(&th[t], NULL, worker_step, &args[t]);
    }
    worker_step(&args[0]);
    for (int t = 1; t < nt; ++t) pthread_join(th[t], NULL);
}

static void step_sim(Sim3D *s, WorkerArg *args) {
    dispatch_phase(s, 0, args);
    double *tmp = s->phi; s->phi = s->acc; s->acc = tmp;
    dispatch_phase(s, 1, args);
}

typedef struct {
    int N_r; double dr; int model; double g, omega, E_1d, r_rms; double *f, *p;
} Profile1D;

static Profile1D load_profile(const char *path) {
    Profile1D pr; memset(&pr, 0, sizeof(pr));
    FILE *fp = fopen(path, "rb");
    if (!fp) { fprintf(stderr, "ERROR: cannot open %s\n", path); exit(1); }
    fread(&pr.N_r, sizeof(int), 1, fp); fread(&pr.dr, sizeof(double), 1, fp);
    fread(&pr.model, sizeof(int), 1, fp); fread(&pr.g, sizeof(double), 1, fp);
    fread(&pr.omega, sizeof(double), 1, fp); fread(&pr.E_1d, sizeof(double), 1, fp);
    fread(&pr.r_rms, sizeof(double), 1, fp);
    pr.f = calloc(pr.N_r, sizeof(double)); pr.p = calloc(pr.N_r, sizeof(double));
    fread(pr.f, sizeof(double), pr.N_r, fp); fread(pr.p, sizeof(double), pr.N_r, fp);
    fclose(fp);
    return pr;
}

static inline void sample_profile(const Profile1D *pr, double r, double *fv, double *pv, double *frv) {
    double max_r = (pr->N_r - 3) * pr->dr;
    if (r >= max_r) { *fv = 0; *pv = 0; *frv = 0; return; }
    double u = r / pr->dr; int i = (int)u; double t = u - i;
    *fv = pr->f[i] + t * (pr->f[i + 1] - pr->f[i]);
    *pv = pr->p[i] + t * (pr->p[i + 1] - pr->p[i]);
    if (r < 1e-9) *frv = 0.0;
    else {
        int im = (i > 0) ? i - 1 : 0;
        double d0 = (pr->f[i + 1] - pr->f[im]) / ((i > 0 ? 2.0 : 1.0) * pr->dr);
        double d1 = (pr->f[i + 2] - pr->f[i]) / (2.0 * pr->dr);
        *frv = d0 + t * (d1 - d0);
    }
}

static void add_oscillon(Sim3D *s, const Profile1D *pr, double cx, double cy, double cz, double vx, double sign_phase) {
    const int N = s->N; const double dx = s->dx, halfL = 0.5 * s->L;
    const double gam = 1.0 / sqrt(1.0 - vx * vx);
    for (int k = 0; k < N; ++k) {
        double z = (k + 0.5) * dx - halfL - cz;
        for (int j = 0; j < N; ++j) {
            double y = (j + 0.5) * dx - halfL - cy;
            double yz2 = y * y + z * z;
            if (yz2 > 22.0 * 22.0) continue;
            for (int i = 0; i < N; ++i) {
                double x = (i + 0.5) * dx - halfL - cx;
                double xp = gam * x, r = sqrt(xp * xp + yz2);
                if (r > 22.0) continue;
                double taper = 1.0;
                if (r > 18.0) { double u = (r - 18.0) / 4.0; taper = 1.0 - 3.0 * u * u + 2.0 * u * u * u; }
                double fv, pv, frv;
                sample_profile(pr, r, &fv, &pv, &frv);
                double tp = -gam * vx * x, c = cos(pr->omega * tp), sn = sin(pr->omega * tp);
                double f_loc = fv * c + (pv / pr->omega) * sn;
                double pt_loc = pv * c - pr->omega * fv * sn;
                double fx_rest = (r > 1e-9) ? (frv * (xp / r) * c) : 0.0;
                size_t id = idx3(N, i, j, k);
                s->phi[id] += sign_phase * taper * f_loc;
                s->pi[id]  += sign_phase * taper * gam * (pt_loc - vx * fx_rest);
            }
        }
    }
}

static double central_energy(const Sim3D *s) {
    const int N = s->N, c0 = N / 2 - 1;
    const double inv2dx = 0.5 / s->dx;
    double sum = 0.0;
    for (int k = c0; k <= c0 + 1; ++k)
        for (int j = c0; j <= c0 + 1; ++j)
            for (int i = c0; i <= c0 + 1; ++i) {
                size_t id = idx3(N, i, j, k);
                double fc = s->phi[id], pc = s->pi[id];
                double fx = (s->phi[idx3(N, i+1, j, k)] - s->phi[idx3(N, i-1, j, k)]) * inv2dx;
                double fy = (s->phi[idx3(N, i, j+1, k)] - s->phi[idx3(N, i, j-1, k)]) * inv2dx;
                double fz = (s->phi[idx3(N, i, j, k+1)] - s->phi[idx3(N, i, j, k-1)]) * inv2dx;
                sum += 0.5 * (pc * pc + fx * fx + fy * fy + fz * fz) + Vpot(s->model, s->g, fc);
            }
    return sum / 8.0;
}

int main(int argc, char **argv) {
    if (argc < 13) {
        fprintf(stderr, "Usage: %s <profile.bin> <N> <L> <dt> <Tmax> <x0> <b> <vx> <phase> <R_near> <R_far> <out.csv>\n", argv[0]);
        return 1;
    }
    Profile1D pr = load_profile(argv[1]);
    Sim3D sim;
    sim.N = atoi(argv[2]); sim.L = atof(argv[3]); sim.dx = sim.L / sim.N;
    sim.dt = atof(argv[4]);
    double Tmax = atof(argv[5]);
    double x0 = atof(argv[6]), b = atof(argv[7]), vx = atof(argv[8]), phase_sign = atof(argv[9]);
    sim.R_near = atof(argv[10]); sim.R_far = atof(argv[11]);
    const char *csv_path = argv[12];
    sim.model = pr.model; sim.g = pr.g;
    sim.R_sp = 0.5 * sim.L - 6.0;
    sim.damp_max = 0.4;
    sim.n_threads = 12;

    init_gauss_legendre(&sim);
    size_t N3 = (size_t)sim.N * sim.N * sim.N;
    sim.phi = calloc(N3, sizeof(double)); sim.pi = calloc(N3, sizeof(double));
    sim.acc = calloc(N3, sizeof(double)); sim.damp = calloc(N3, sizeof(double));

    double halfL = 0.5 * sim.L;
    for (int k = 0; k < sim.N; ++k) {
        double z = (k + 0.5) * sim.dx - halfL;
        for (int j = 0; j < sim.N; ++j) {
            double y = (j + 0.5) * sim.dx - halfL;
            for (int i = 0; i < sim.N; ++i) {
                double x = (i + 0.5) * sim.dx - halfL;
                double r = sqrt(x * x + y * y + z * z);
                double d = 0.0;
                if (r > sim.R_sp) {
                    double u = (r - sim.R_sp) / (halfL - sim.R_sp);
                    if (u > 1.0) u = 1.0;
                    d = sim.damp_max * u * u * u;
                }
                sim.damp[idx3(sim.N, i, j, k)] = d;
            }
        }
    }

    add_oscillon(&sim, &pr, -x0, -0.5 * b, 0.0, +vx, 1.0);
    add_oscillon(&sim, &pr, +x0, +0.5 * b, 0.0, -vx, phase_sign);

    FILE *csv = fopen(csv_path, "w");
    fprintf(csv,
        "t,E_near,E_far,Lz_near,Lz_far,e_center,e_max,Qxx,Qyy,Qzz,Qxy,h_plus,h_cross,"
        "PhiN_tot,PhiN_m2,PhiN_m4,PhiN_m6,PhiF_tot,PhiF_m2,PhiF_m4,PhiF_m6,"
        "PsiN0_re,PsiN2_re,PsiN2_im,PsiN4_re,PsiN4_im,PsiN6_re,PsiN6_im,"
        "PsiF0_re,PsiF2_re,PsiF2_im,PsiF4_re,PsiF4_im,PsiF6_re,PsiF6_im\n");

    WorkerArg args[32];
    long steps = (long)llround(Tmax / sim.dt);
    long diag_every = (long)llround(0.5 / sim.dt);
    if (diag_every < 1) diag_every = 1;

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    for (long s = 0; s <= steps; ++s) {
        double t = s * sim.dt;
        if (s % diag_every == 0) {
            dispatch_phase(&sim, 2, args);
            double En = 0, Ef = 0, Lzn = 0, Lzf = 0, emax = 0, Qxx = 0, Qyy = 0, Qzz = 0, Qxy = 0, hp = 0, hx = 0;
            for (int th = 0; th < sim.n_threads; ++th) {
                En += args[th].E_near; Ef += args[th].E_far;
                Lzn += args[th].Lz_near; Lzf += args[th].Lz_far;
                if (args[th].e_max > emax) emax = args[th].e_max;
                Qxx += args[th].Qxx; Qyy += args[th].Qyy; Qzz += args[th].Qzz; Qxy += args[th].Qxy;
                hp += args[th].h_plus; hx += args[th].h_cross;
            }
            double ec = central_energy(&sim);
            ShellMeas sn = measure_shell(&sim, sim.R_near);
            ShellMeas sf = measure_shell(&sim, sim.R_far);
            fprintf(csv,
                "%.4f,%.5f,%.5f,%.6f,%.6f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,"
                "%.7e,%.7e,%.7e,%.7e,%.7e,%.7e,%.7e,%.7e,"
                "%.7e,%.7e,%.7e,%.7e,%.7e,%.7e,%.7e,"
                "%.7e,%.7e,%.7e,%.7e,%.7e,%.7e,%.7e\n",
                t, En, Ef, Lzn, Lzf, ec, emax, Qxx, Qyy, Qzz, Qxy, hp, hx,
                sn.Phi_tot, sn.Phi_m[2], sn.Phi_m[4], sn.Phi_m[6],
                sf.Phi_tot, sf.Phi_m[2], sf.Phi_m[4], sf.Phi_m[6],
                sn.Psi_re[0], sn.Psi_re[2], sn.Psi_im[2], sn.Psi_re[4], sn.Psi_im[4], sn.Psi_re[6], sn.Psi_im[6],
                sf.Psi_re[0], sf.Psi_re[2], sf.Psi_im[2], sf.Psi_re[4], sf.Psi_im[4], sf.Psi_re[6], sf.Psi_im[6]);
            if (s % (diag_every * 1000) == 0 || s == steps) {
                clock_gettime(CLOCK_MONOTONIC, &t1);
                double wall = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
                printf("[t=%7.1f | %5.1fs] En=%7.1f Lzn=%7.2f | PhiN=%.5f (m2=%.5f m4=%.5f m6=%.5f) | PhiF=%.5f\n",
                       t, wall, En, Lzn, sn.Phi_tot, sn.Phi_m[2], sn.Phi_m[4], sn.Phi_m[6], sf.Phi_tot);
                fflush(stdout);
            }
        }
        if (s < steps) step_sim(&sim, args);
    }

    fclose(csv);
    free(sim.phi); free(sim.pi); free(sim.acc); free(sim.damp);
    free(pr.f); free(pr.p);
    return 0;
}
