/*
 * osc3d_lone_probe.c — Full nonlinear 3+1D lone-egg solver with TWO exact 24x48
 * Gauss-Legendre tricubic Noether spherical shells (R_near=15, R_far=22).
 *
 * Tests BOTH:
 *   - GPT-6.2's opposite-tiny-seed linear spin-up instability test (+/-eps, +/-eps/2)
 *     on the 1D-Floquet-discovered unstable bands (monodromy 1/3 A=11.0, monodromy 1/2 A=12.5)
 *   - Claude Opus 5.5's merger-sized lone bar (prep=2) & Gemini 4 Neon's breathing/polar-pumped lone eggs (prep=3,4)
 *     on the quiet w_A145-matched core (monodromy 1/2 w0 ~ 0.582)
 *
 * PDE: phi_tt = Laplacian(phi) - V'(phi) - damp(r)*phi_t
 *      pot=0: V = sqrt(1+phi^2) - 1           (Monodromy alpha = 1/2)
 *      pot=1: V = 1.5*((1+phi^2)^(1/3) - 1)   (Monodromy alpha = 1/3)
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
    int N, pot, n_threads;
    double L, dx, dt, R_sp, damp_max, R_near, R_far;
    double *phi, *pi, *acc, *damp;
    double mu[N_THETA], w_mu[N_THETA], sin_th[N_THETA];
    double cos_ph[N_PHI], sin_ph[N_PHI];
} Sim3D;

static inline double Vpot(int pot, double f) {
    double s = 1.0 + f * f;
    return (pot == 0) ? (sqrt(s) - 1.0) : (1.5 * (cbrt(s) - 1.0));
}
static inline double Vprime(int pot, double f) {
    double s = 1.0 + f * f;
    if (pot == 0) return f / sqrt(s);
    double c = cbrt(s);
    return f / (c * c);
}
static inline size_t idx3(int N, int i, int j, int k) {
    return ((size_t)k * (size_t)N + (size_t)j) * (size_t)N + (size_t)i;
}

static void init_gl(Sim3D *s) {
    const int n = N_THETA;
    for (int i = 0; i < (n + 1) / 2; ++i) {
        double z = cos(M_PI * (i + 0.75) / (n + 0.5)), pp = 0.0;
        for (int it = 0; it < 30; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2; p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double dz = p1 / pp; z -= dz;
            if (fabs(dz) < 1e-14) break;
        }
        s->mu[i] = -z; s->mu[n - 1 - i] = z;
        double w = 2.0 / ((1.0 - z * z) * pp * pp);
        s->w_mu[i] = w; s->w_mu[n - 1 - i] = w;
    }
    for (int i = 0; i < n; ++i) s->sin_th[i] = sqrt(fmax(0.0, 1.0 - s->mu[i]*s->mu[i]));
    for (int j = 0; j < N_PHI; ++j) {
        double ph = 2.0 * M_PI * j / N_PHI;
        s->cos_ph[j] = cos(ph); s->sin_ph[j] = sin(ph);
    }
}

static inline void cw(double t, double w[4], double dw[4]) {
    double t2 = t*t, t3 = t2*t;
    w[0] = -0.5*t + t2 - 0.5*t3;   dw[0] = -0.5 + 2.0*t - 1.5*t2;
    w[1] = 1.0 - 2.5*t2 + 1.5*t3;  dw[1] = -5.0*t + 4.5*t2;
    w[2] = 0.5*t + 2.0*t2 - 1.5*t3;dw[2] = 0.5 + 4.0*t - 4.5*t2;
    w[3] = -0.5*t2 + 0.5*t3;       dw[3] = -t + 1.5*t2;
}

static void interp_phi_grad(const Sim3D *s, double x, double y, double z,
                            double *fv, double *fx, double *fy, double *fz) {
    const int N = s->N; const double inv_dx = 1.0 / s->dx;
    double gx = (x + 0.5*s->L)*inv_dx - 0.5, gy = (y + 0.5*s->L)*inv_dx - 0.5, gz = (z + 0.5*s->L)*inv_dx - 0.5;
    int ix = (int)floor(gx), iy = (int)floor(gy), iz = (int)floor(gz);
    double wx[4], dwx[4], wy[4], dwy[4], wz[4], dwz[4];
    cw(gx - ix, wx, dwx); cw(gy - iy, wy, dwy); cw(gz - iz, wz, dwz);
    double val=0, dfx=0, dfy=0, dfz=0;
    for (int kz = 0; kz < 4; ++kz) {
        int kk = (iz - 1 + kz + N) % N; double wzk = wz[kz], dwzk = dwz[kz];
        for (int jy = 0; jy < 4; ++jy) {
            int jj = (iy - 1 + jy + N) % N; double wyj = wy[jy], dwyj = dwy[jy];
            size_t row = ((size_t)kk * N + (size_t)jj) * N;
            double sx = 0, sdx = 0;
            for (int ix4 = 0; ix4 < 4; ++ix4) {
                int ii = (ix - 1 + ix4 + N) % N;
                double f = s->phi[row + ii];
                sx += wx[ix4]*f; sdx += dwx[ix4]*f;
            }
            val += wzk*wyj*sx; dfx += wzk*wyj*sdx; dfy += wzk*dwyj*sx; dfz += dwzk*wyj*sx;
        }
    }
    *fv = val; *fx = dfx*inv_dx; *fy = dfy*inv_dx; *fz = dfz*inv_dx;
}

typedef struct { double Phi_tot, Phi_m[7], Psi_re[7], Psi_im[7]; } ShellMeas;

static ShellMeas measure_shell(const Sim3D *s, double R) {
    ShellMeas out; memset(&out, 0, sizeof(out));
    const double dphi = 2.0*M_PI/N_PHI, invN = 1.0/N_PHI;
    for (int a = 0; a < N_THETA; ++a) {
        double mu = s->mu[a], st = s->sin_th[a], wa = s->w_mu[a], z = R*mu;
        double f_r[N_PHI], gr_r[N_PHI], rf = 0.0;
        for (int b = 0; b < N_PHI; ++b) {
            double x = R*st*s->cos_ph[b], y = R*st*s->sin_ph[b], fv, fx, fy, fz;
            interp_phi_grad(s, x, y, z, &fv, &fx, &fy, &fz);
            double gr = (x*fx + y*fy + z*fz)/R, gph = x*fy - y*fx;
            f_r[b] = fv; gr_r[b] = gr; rf += gr*gph*dphi;
        }
        out.Phi_tot += R*R*wa*rf;
        for (int m = 0; m <= 6; ++m) {
            double fre=0, fim=0, gre=0, gim=0;
            for (int b = 0; b < N_PHI; ++b) {
                int mb = (m*b)%N_PHI; double cm = s->cos_ph[mb], sm = s->sin_ph[mb];
                fre += f_r[b]*cm; fim -= f_r[b]*sm; gre += gr_r[b]*cm; gim -= gr_r[b]*sm;
            }
            fre*=invN; fim*=invN; gre*=invN; gim*=invN;
            out.Psi_re[m] += 0.5*wa*fre; out.Psi_im[m] += 0.5*wa*fim;
            if (m >= 1) out.Phi_m[m] += 2.0*M_PI*R*R*wa*(-2.0*m*(gre*fim - gim*fre));
        }
    }
    return out;
}

typedef struct {
    Sim3D *s; int k0, k1, phase; double dt;
    double En, Ef, Lzn, Lzf, Qxx, Qyy, Qzz, Qxy, emax;
} WArg;

static void *w_step(void *arg) {
    WArg *w = (WArg *)arg; Sim3D *s = w->s;
    const int N = s->N, pot = s->pot;
    const size_t N2 = (size_t)N*N;
    const double inv12dx2 = 1.0/(12.0*s->dx*s->dx), dt = w->dt, hdt = 0.5*dt;
    const double *phi = s->phi, *damp = s->damp; double *pi = s->pi, *acc = s->acc;

    if (w->phase == 0 || w->phase == 1) {
        for (int k = w->k0; k < w->k1; ++k) {
            int km2=(k-2+N)%N, km1=(k-1+N)%N, kp1=(k+1)%N, kp2=(k+2)%N;
            size_t zk=(size_t)k*N2, zkm2=(size_t)km2*N2, zkm1=(size_t)km1*N2, zkp1=(size_t)kp1*N2, zkp2=(size_t)kp2*N2;
            for (int j = 0; j < N; ++j) {
                int jm2=(j-2+N)%N, jm1=(j-1+N)%N, jp1=(j+1)%N, jp2=(j+2)%N;
                size_t row=zk+(size_t)j*N, rm2=zk+(size_t)jm2*N, rm1=zk+(size_t)jm1*N, rp1=zk+(size_t)jp1*N, rp2=zk+(size_t)jp2*N, jN=(size_t)j*N;
                for (int i = 0; i < N; ++i) {
                    int im2=(i-2+N)%N, im1=(i-1+N)%N, ip1=(i+1)%N, ip2=(i+2)%N;
                    size_t id = row + i; double fc = phi[id];
                    double lap = (-phi[row+im2]+16*phi[row+im1]+16*phi[row+ip1]-phi[row+ip2]
                                  -phi[rm2+i]+16*phi[rm1+i]+16*phi[rp1+i]-phi[rp2+i]
                                  -phi[zkm2+jN+i]+16*phi[zkm1+jN+i]+16*phi[zkp1+jN+i]-phi[zkp2+jN+i]
                                  -90.0*fc)*inv12dx2;
                    double fa = lap - Vprime(pot, fc), d = damp[id];
                    double pn = (pi[id]*(1.0 - 0.5*hdt*d) + hdt*fa)/(1.0 + 0.5*hdt*d);
                    pi[id] = pn;
                    if (w->phase == 0) acc[id] = fc + dt*pn;
                }
            }
        }
    } else {
        const double dx = s->dx, dV = dx*dx*dx, inv12dx = 1.0/(12.0*dx), halfL = 0.5*s->L;
        const double Rn2 = s->R_near*s->R_near, Rf2 = s->R_far*s->R_far;
        double En=0,Ef=0,Lzn=0,Lzf=0,Qxx=0,Qyy=0,Qzz=0,Qxy=0,emax=0;
        for (int k = w->k0; k < w->k1; ++k) {
            double z = (k+0.5)*dx - halfL;
            int km2=(k-2+N)%N, km1=(k-1+N)%N, kp1=(k+1)%N, kp2=(k+2)%N;
            size_t zk=(size_t)k*N2, zkm2=(size_t)km2*N2, zkm1=(size_t)km1*N2, zkp1=(size_t)kp1*N2, zkp2=(size_t)kp2*N2;
            for (int j = 0; j < N; ++j) {
                double y = (j+0.5)*dx - halfL;
                int jm2=(j-2+N)%N, jm1=(j-1+N)%N, jp1=(j+1)%N, jp2=(j+2)%N;
                size_t row=zk+(size_t)j*N, rm2=zk+(size_t)jm2*N, rm1=zk+(size_t)jm1*N, rp1=zk+(size_t)jp1*N, rp2=zk+(size_t)jp2*N, jN=(size_t)j*N;
                for (int i = 0; i < N; ++i) {
                    double x = (i+0.5)*dx - halfL, r2 = x*x + y*y + z*z;
                    if (r2 > Rf2) continue;
                    int im2=(i-2+N)%N, im1=(i-1+N)%N, ip1=(i+1)%N, ip2=(i+2)%N;
                    size_t id = row + i; double fc = phi[id], pc = pi[id];
                    double fx = (phi[row+im2]-8*phi[row+im1]+8*phi[row+ip1]-phi[row+ip2])*inv12dx;
                    double fy = (phi[rm2+i]-8*phi[rm1+i]+8*phi[rp1+i]-phi[rp2+i])*inv12dx;
                    double fz = (phi[zkm2+jN+i]-8*phi[zkm1+jN+i]+8*phi[zkp1+jN+i]-phi[zkp2+jN+i])*inv12dx;
                    double ed = 0.5*(pc*pc + fx*fx + fy*fy + fz*fz) + Vpot(pot, fc);
                    double lz = (-pc*(x*fy - y*fx))*dV;
                    Ef += ed*dV; Lzf += lz;
                    if (r2 <= Rn2) {
                        double edV = ed*dV; En += edV; Lzn += lz;
                        if (ed > emax) emax = ed;
                        Qxx += edV*x*x; Qyy += edV*y*y; Qzz += edV*z*z; Qxy += edV*x*y;
                    }
                }
            }
        }
        w->En=En; w->Ef=Ef; w->Lzn=Lzn; w->Lzf=Lzf; w->Qxx=Qxx; w->Qyy=Qyy; w->Qzz=Qzz; w->Qxy=Qxy; w->emax=emax;
    }
    return NULL;
}

static void dispatch(Sim3D *s, int phase, WArg *a) {
    pthread_t th[32]; int nt = s->n_threads, base = s->N/nt, rem = s->N%nt, cur = 0;
    for (int t = 0; t < nt; ++t) {
        int len = base + (t < rem ? 1 : 0);
        a[t].s=s; a[t].k0=cur; a[t].k1=cur+len; a[t].phase=phase; a[t].dt=s->dt; cur+=len;
        if (t > 0) pthread_create(&th[t], NULL, w_step, &a[t]);
    }
    w_step(&a[0]);
    for (int t = 1; t < nt; ++t) pthread_join(th[t], NULL);
}

typedef struct { int N; double dr, w0, E16; int pot; double *r, *f, *p; } SeedDat;

static SeedDat load_dat(const char *path) {
    FILE *fp = fopen(path, "r");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", path); exit(1); }
    char hdr[256]; fgets(hdr, sizeof(hdr), fp);
    SeedDat sd; sd.w0 = 0.55; sd.E16 = 0;
    sscanf(hdr, "# N=%d dr=%lf pot=%d w0=%lf E16=%lf", &sd.N, &sd.dr, &sd.pot, &sd.w0, &sd.E16);
    sd.r = calloc(sd.N, 8); sd.f = calloc(sd.N, 8); sd.p = calloc(sd.N, 8);
    for (int i = 0; i < sd.N; ++i) fscanf(fp, "%lf %lf %lf", &sd.r[i], &sd.f[i], &sd.p[i]);
    fclose(fp);
    return sd;
}

static void sample_dat(const SeedDat *sd, double r, double *fv, double *pv, double *frv) {
    double max_r = (sd->N - 3) * sd->dr;
    if (r >= max_r) { *fv = *pv = *frv = 0.0; return; }
    double u = r / sd->dr - 0.5;
    if (u < 0.0) {
        /* Even quadratic extrapolation to r = 0 */
        double r0 = sd->r[0], r1 = sd->r[1];
        double f_c = (sd->f[0]*r1*r1 - sd->f[1]*r0*r0)/(r1*r1 - r0*r0);
        double p_c = (sd->p[0]*r1*r1 - sd->p[1]*r0*r0)/(r1*r1 - r0*r0);
        double c2f = (sd->f[0] - f_c)/(r0*r0);
        double c2p = (sd->p[0] - p_c)/(r0*r0);
        *fv = f_c + c2f*r*r; *pv = p_c + c2p*r*r; *frv = 2.0*c2f*r;
        return;
    }
    int i = (int)floor(u); double t = u - i;
    *fv = sd->f[i] + t*(sd->f[i+1] - sd->f[i]);
    *pv = sd->p[i] + t*(sd->p[i+1] - sd->p[i]);
    double d0 = (i==0) ? ((sd->f[1]-sd->f[0])/sd->dr) : ((sd->f[i+1]-sd->f[i-1])/(2*sd->dr));
    double d1 = (sd->f[i+2]-sd->f[i])/(2*sd->dr);
    *frv = d0 + t*(d1 - d0);
}

int main(int argc, char **argv) {
    if (argc < 11) {
        fprintf(stderr, "Usage: %s <seed.dat> <N> <L> <dt> <Tmax> <eps_rot> <alpha_br> <alpha_pol> <out.csv> <n_threads>\n", argv[0]);
        return 1;
    }
    SeedDat sd = load_dat(argv[1]);
    Sim3D sim;
    sim.N = atoi(argv[2]); sim.L = atof(argv[3]); sim.dx = sim.L/sim.N;
    sim.dt = atof(argv[4]); double Tmax = atof(argv[5]);
    double eps_rot = atof(argv[6]);   /* signed! >0 -> CCW (+Lz), <0 -> CW (-Lz) */
    double alpha_br = atof(argv[7]);  /* pure spherical l=0 radial stretch (exact Lz=0!) */
    double alpha_pol = atof(argv[8]); /* pure axisymmetric l=2,m=0 polar stretch (exact Lz=0!) */
    const char *csv_path = argv[9];
    sim.n_threads = atoi(argv[10]);
    sim.pot = sd.pot;
    sim.R_near = 15.0; sim.R_far = 22.0;
    sim.R_sp = 0.5*sim.L - 6.0; sim.damp_max = 0.4;

    init_gl(&sim);
    size_t N3 = (size_t)sim.N*sim.N*sim.N;
    sim.phi = calloc(N3, 8); sim.pi = calloc(N3, 8); sim.acc = calloc(N3, 8); sim.damp = calloc(N3, 8);

    double halfL = 0.5*sim.L;
    double w_est = fmin(0.95, sd.w0 + 0.22);
    double sgn = (eps_rot >= 0.0) ? 1.0 : -1.0;
    double aeps = fabs(eps_rot);

    for (int k = 0; k < sim.N; ++k) {
        double z = (k+0.5)*sim.dx - halfL;
        for (int j = 0; j < sim.N; ++j) {
            double y = (j+0.5)*sim.dx - halfL;
            for (int i = 0; i < sim.N; ++i) {
                double x = (i+0.5)*sim.dx - halfL;
                double r2 = x*x + y*y + z*z, r = sqrt(r2);
                double d = 0.0;
                if (r > sim.R_sp) {
                    double u = (r - sim.R_sp)/(halfL - sim.R_sp);
                    if (u > 1.0) u = 1.0;
                    d = sim.damp_max*u*u*u;
                }
                size_t id = idx3(sim.N, i, j, k);
                sim.damp[id] = d;

                /* Apply spherical breathing stretch & axisymmetric polar stretch (both exact Lz=0) */
                double sx = 1.0 / ((1.0 + alpha_br) * (1.0 - 0.5*alpha_pol));
                double sz = 1.0 / ((1.0 + alpha_br) * (1.0 + alpha_pol));
                double r_eff = sqrt((x*x + y*y)*sx*sx + z*z*sz*sz);
                double fv, pv, frv;
                sample_dat(&sd, r_eff, &fv, &pv, &frv);
                double taper = (r < 22.0) ? 1.0 : exp(-0.25*(r-22.0)*(r-22.0));

                /* Add rotating l=2, m=+2 quadrupole mode: dphi ~ (x^2-y^2)/r^2, dpi ~ -sgn*w_est*(2xy)/r^2 */
                double dphi = 0.0, dpi = 0.0;
                if (r > 1e-6 && aeps > 0.0) {
                    double mode_r = (r_eff * frv) * exp(-pow(r/18.0, 4.0));
                    double c2 = (x*x - y*y) / r2;
                    double s2 = (2.0*x*y) / r2;
                    dphi = aeps * mode_r * c2;
                    dpi  = -sgn * aeps * w_est * mode_r * s2;
                }
                sim.phi[id] = taper * (fv + dphi);
                sim.pi[id]  = taper * (pv + dpi);
            }
        }
    }

    FILE *csv = fopen(csv_path, "w");
    fprintf(csv, "t,E_near,E_far,Lz_near,Lz_far,q2,Qxx,Qyy,Qxy,PhiN_tot,PhiN_m2,PhiN_m4,PhiN_m6,PhiF_tot,PhiF_m2,PhiF_m4,PhiF_m6,PsiN2_re,PsiN2_im,PsiF2_re,PsiF2_im\n");

    WArg args[32];
    long steps = (long)llround(Tmax / sim.dt);
    long diag_every = (long)llround(1.0 / sim.dt);
    if (diag_every < 1) diag_every = 1;

    for (long s = 0; s <= steps; ++s) {
        double t = s * sim.dt;
        if (s % diag_every == 0) {
            dispatch(&sim, 2, args);
            double En=0,Ef=0,Lzn=0,Lzf=0,Qxx=0,Qyy=0,Qxy=0;
            for (int th = 0; th < sim.n_threads; ++th) {
                En+=args[th].En; Ef+=args[th].Ef; Lzn+=args[th].Lzn; Lzf+=args[th].Lzf;
                Qxx+=args[th].Qxx; Qyy+=args[th].Qyy; Qxy+=args[th].Qxy;
            }
            double q2 = (Qxx+Qyy > 1e-9) ? hypot(Qxx-Qyy, 2.0*Qxy)/(Qxx+Qyy) : 0.0;
            ShellMeas sn = measure_shell(&sim, sim.R_near);
            ShellMeas sf = measure_shell(&sim, sim.R_far);
            fprintf(csv, "%.2f,%.4f,%.4f,%.6f,%.6f,%.6f,%.4f,%.4f,%.4f,%.7e,%.7e,%.7e,%.7e,%.7e,%.7e,%.7e,%.7e,%.7e,%.7e,%.7e,%.7e\n",
                    t, En, Ef, Lzn, Lzf, q2, Qxx, Qyy, Qxy,
                    sn.Phi_tot, sn.Phi_m[2], sn.Phi_m[4], sn.Phi_m[6],
                    sf.Phi_tot, sf.Phi_m[2], sf.Phi_m[4], sf.Phi_m[6],
                    sn.Psi_re[2], sn.Psi_im[2], sf.Psi_re[2], sf.Psi_im[2]);
            if (s % (diag_every * 500) == 0 || s == steps) {
                printf("[%s t=%6.1f] En=%7.1f Lzn=%+8.3f Lzf=%+8.3f q2=%.5f | PhiN=%+.4e (m2=%+.4e) PhiF=%+.4e\n",
                       csv_path, t, En, Lzn, Lzf, q2, sn.Phi_tot, sn.Phi_m[2], sf.Phi_tot);
                fflush(stdout);
            }
        }
        if (s < steps) {
            dispatch(&sim, 0, args);
            double *tmp = sim.phi; sim.phi = sim.acc; sim.acc = tmp;
            dispatch(&sim, 1, args);
        }
    }
    fclose(csv);
    free(sim.phi); free(sim.pi); free(sim.acc); free(sim.damp);
    free(sd.r); free(sd.f); free(sd.p);
    return 0;
}
