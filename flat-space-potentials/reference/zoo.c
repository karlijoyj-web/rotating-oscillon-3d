/* Reference 3D evolution for seeded scalar oscillons.
 * Primary implementation by Gemini 4 Neon (Google).
 * The archived runs in this study use pot=3 (T-model) and pot=4 (phi^6).
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <pthread.h>

#ifndef NTHREADS
#define NTHREADS 16
#endif

static inline double V_pot(double f, int pot) {
    double s = 1.0 + f*f;
    if (pot == 0) return sqrt(s) - 1.0;
    if (pot == 1) return 1.5*(cbrt(s) - 1.0);
    if (pot == 2) return 0.5*log(s);
    if (pot == 3) { double th = tanh(f); return 0.5*th*th; }
    double f2 = f*f; return 0.5*f2 - 0.25*f2*f2 + (0.25/6.0)*f2*f2*f2;
}
static inline double Vp(double f, int pot) {
    double s = 1.0 + f*f;
    if (pot == 0) return f / sqrt(s);
    if (pot == 1) { double c = cbrt(s); return f / (c*c); }
    if (pot == 2) return f / s;
    if (pot == 3) { double th = tanh(f), ch = cosh(f); return th / (ch*ch); }
    double f2 = f*f; return f*(1.0 - f2 + 0.25*f2*f2);
}

static inline double get_odd(const double *a, int i, int N) {
    if (i < 0) return -a[-1-i];
    if (i >= N) return 0.0;
    return a[i];
}

/* Relax clean spherical 1D radial seed */
static void relax_radial_seed(int pot, double A0, double R0, double T_rel,
                              int *Ns_out, double *dr_out, double **ps_out, double **pts_out, double *w0_out) {
    double dr = 0.05, R_max = 56.0, R_sp = 34.0, dt = 0.01;
    int N = (int)llround(R_max / dr);
    double *r=calloc(N,8), *gam=calloc(N,8), *u=calloc(N,8), *ut=calloc(N,8);
    double *k1u=calloc(N,8),*k1v=calloc(N,8),*k2u=calloc(N,8),*k2v=calloc(N,8);
    double *k3u=calloc(N,8),*k3v=calloc(N,8),*k4u=calloc(N,8),*k4v=calloc(N,8);
    double *tu=calloc(N,8),*tv=calloc(N,8);
    for (int i = 0; i < N; i++) {
        r[i] = (i + 0.5)*dr;
        if (r[i] > R_sp) { double s = (r[i]-R_sp)/(R_max-R_sp); gam[i]=2.0*s*s*s; }
        u[i] = r[i] * A0 * exp(-(r[i]*r[i])/(R0*R0));
    }
    double inv12 = 1.0/(12.0*dr*dr);
    long n_steps = (long)llround((T_rel + 60.0) / dt);
    long n_rel = (long)llround(T_rel / dt);
    double prev = 0, t0 = -1, t1 = -1; int nzc = 0;
    for (long s = 1; s <= n_steps; s++) {
        #define RHS(U,V,DU,DV) for(int i=0;i<N;i++){ \
            double d2=(-get_odd(U,i-2,N)+16*get_odd(U,i-1,N)-30*U[i]+16*get_odd(U,i+1,N)-get_odd(U,i+2,N))*inv12; \
            DU[i]=V[i]; DV[i]=d2 - r[i]*Vp(U[i]/r[i],pot) - gam[i]*V[i]; }
        RHS(u,ut,k1u,k1v);
        for(int i=0;i<N;i++){tu[i]=u[i]+0.5*dt*k1u[i]; tv[i]=ut[i]+0.5*dt*k1v[i];}
        RHS(tu,tv,k2u,k2v);
        for(int i=0;i<N;i++){tu[i]=u[i]+0.5*dt*k2u[i]; tv[i]=ut[i]+0.5*dt*k2v[i];}
        RHS(tu,tv,k3u,k3v);
        for(int i=0;i<N;i++){tu[i]=u[i]+dt*k3u[i]; tv[i]=ut[i]+dt*k3v[i];}
        RHS(tu,tv,k4u,k4v);
        for(int i=0;i<N;i++){u[i]+=(dt/6.0)*(k1u[i]+2*k2u[i]+2*k3u[i]+k4u[i]); ut[i]+=(dt/6.0)*(k1v[i]+2*k2v[i]+2*k3v[i]+k4v[i]);}
        #undef RHS
        if (s > n_rel) {
            double c = u[0]/r[0];
            if (prev <= 0 && c > 0) {
                double tc = (s - 1 + (-prev)/(c - prev))*dt;
                if (t0 < 0) t0 = tc;
                t1 = tc; nzc++;
            }
            prev = c;
        }
    }
    double *ps = calloc(N, 8), *pts = calloc(N, 8);
    for (int i = 0; i < N; i++) { ps[i] = u[i]/r[i]; pts[i] = ut[i]/r[i]; }
    *Ns_out = N; *dr_out = dr; *ps_out = ps; *pts_out = pts;
    *w0_out = (nzc >= 3) ? (2.0*M_PI*(nzc - 1)/(t1 - t0)) : 0.55;
    free(r);free(gam);free(u);free(ut);free(k1u);free(k1v);free(k2u);free(k2v);
    free(k3u);free(k3v);free(k4u);free(k4v);free(tu);free(tv);
}

typedef struct {
    int tid, N, pot, stage;
    double dt, inv12dx2;
    double *phi, *vel, *acc, *gam;
} ZTask;

static void *z_worker(void *arg) {
    ZTask *t = (ZTask *)arg;
    int N = t->N, z0 = (t->tid * N)/NTHREADS, z1 = ((t->tid + 1) * N)/NTHREADS;
    double *phi=t->phi, *vel=t->vel, *acc=t->acc, *gam=t->gam;
    if (t->stage == 0) {
        double dt = t->dt;
        for (int z = z0; z < z1; z++) {
            size_t base = (size_t)z*N*N;
            for (size_t i = 0; i < (size_t)N*N; i++) {
                size_t idx = base + i;
                double d = 1.0 + 0.5*dt*gam[idx], m = (1.0 - 0.5*dt*gam[idx])/d;
                vel[idx] = vel[idx]*m + 0.5*dt*acc[idx]/d;
                phi[idx] += dt * vel[idx];
            }
        }
    } else if (t->stage == 1) {
        double inv12 = t->inv12dx2; int pot = t->pot;
        int za = (z0 < 2) ? 2 : z0, zb = (z1 > N-2) ? (N-2) : z1;
        for (int z = za; z < zb; z++) {
            for (int y = 2; y < N-2; y++) {
                size_t row = ((size_t)z*N + y)*N;
                for (int x = 2; x < N-2; x++) {
                    size_t idx = row + x;
                    double c = phi[idx];
                    double lx = -phi[idx-2]+16*phi[idx-1]-30*c+16*phi[idx+1]-phi[idx+2];
                    double ly = -phi[idx-2*N]+16*phi[idx-N]-30*c+16*phi[idx+N]-phi[idx+2*N];
                    double lz = -phi[idx-2*(size_t)N*N]+16*phi[idx-(size_t)N*N]-30*c+16*phi[idx+(size_t)N*N]-phi[idx+2*(size_t)N*N];
                    acc[idx] = (lx + ly + lz)*inv12 - Vp(c, pot);
                }
            }
        }
    } else {
        double dt = t->dt;
        for (int z = z0; z < z1; z++) {
            size_t base = (size_t)z*N*N;
            for (size_t i = 0; i < (size_t)N*N; i++) {
                size_t idx = base + i;
                double d = 1.0 + 0.5*dt*gam[idx];
                vel[idx] = (vel[idx] + 0.5*dt*acc[idx])/d;
            }
        }
    }
    return NULL;
}

static void run_z(pthread_t *th, ZTask *tk, int st) {
    for (int k = 0; k < NTHREADS; k++) { tk[k].stage=st; pthread_create(&th[k], NULL, z_worker, &tk[k]); }
    for (int k = 0; k < NTHREADS; k++) pthread_join(th[k], NULL);
}

static inline double tri_get(const double *f, int N, double x0, double dx, double x, double y, double z) {
    double gx=(x-x0)/dx, gy=(y-x0)/dx, gz=(z-x0)/dx;
    int ix=(int)floor(gx), iy=(int)floor(gy), iz=(int)floor(gz);
    double fx=gx-ix, fy=gy-iy, fz=gz-iz;
    size_t i000 = ((size_t)iz*N + iy)*N + ix;
    double c00 = (1-fx)*f[i000] + fx*f[i000+1];
    double c10 = (1-fx)*f[i000+N] + fx*f[i000+N+1];
    double c01 = (1-fx)*f[i000+(size_t)N*N] + fx*f[i000+(size_t)N*N+1];
    double c11 = (1-fx)*f[i000+(size_t)N*N+N] + fx*f[i000+(size_t)N*N+N+1];
    return (1-fz)*((1-fy)*c00 + fy*c10) + fz*((1-fy)*c01 + fy*c11);
}

static double sphere_flux_L(const double *phi, int N, double x0, double dx, double R) {
    int Nth = 20, Nph = 48;
    double dth = M_PI/Nth, dph = 2.0*M_PI/Nph, h = 0.25*dx, flx = 0.0;
    for (int it = 0; it < Nth; it++) {
        double th = (it + 0.5)*dth, st = sin(th), ct = cos(th);
        for (int ip = 0; ip < Nph; ip++) {
            double ph = ip*dph, cp = cos(ph), sp = sin(ph);
            double nx=st*cp, ny=st*sp, nz=ct;
            double x=R*nx, y=R*ny, z=R*nz;
            double pr = (tri_get(phi,N,x0,dx,x+h*nx,y+h*ny,z+h*nz) - tri_get(phi,N,x0,dx,x-h*nx,y-h*ny,z-h*nz))/(2*h);
            double px = (tri_get(phi,N,x0,dx,x+h,y,z) - tri_get(phi,N,x0,dx,x-h,y,z))/(2*h);
            double py = (tri_get(phi,N,x0,dx,x,y+h,z) - tri_get(phi,N,x0,dx,x,y-h,z))/(2*h);
            flx += pr*(x*py - y*px)*R*R*st*dth*dph;
        }
    }
    return flx;
}

int main(int argc, char **argv) {
    if (argc < 9) {
        fprintf(stderr, "Usage: %s pot(0=m12,1=m13,2=log,3=tmod,4=phi6) A0 R0 ell_seed eps T_end Ngrid out_csv [slice_pref]\n", argv[0]);
        return 1;
    }
    int pot = atoi(argv[1]);
    double A0 = atof(argv[2]), R0 = atof(argv[3]);
    int ell_seed = atoi(argv[4]);
    double eps = atof(argv[5]), T_end = atof(argv[6]);
    int N = atoi(argv[7]);
    const char *out_csv = argv[8];
    const char *slice_pref = (argc > 9) ? argv[9] : NULL;

    int Ns; double dr_s, *ps, *pts, w0;
    relax_radial_seed(pot, A0, R0, 320.0, &Ns, &dr_s, &ps, &pts, &w0);
    printf("3D ZOO: pot=%d A0=%.2f R0=%.2f w0=%.5f ell=%d eps=%+.4f N=%d T=%.0f\n",
           pot, A0, R0, w0, ell_seed, eps, N, T_end);
    fflush(stdout);

    double L = 64.0, dx = L / N, dt = 0.14 * dx, x0 = -0.5*(N - 1)*dx;
    size_t ntot = (size_t)N*N*N;
    double *phi=calloc(ntot,8), *vel=calloc(ntot,8), *acc=calloc(ntot,8), *gam=calloc(ntot,8);
    double R_sp = 24.0, R_edge = 31.5;
    double aeps = fabs(eps), sgn = (eps >= 0) ? 1.0 : -1.0;

    for (int z = 0; z < N; z++) {
        double zz = x0 + z*dx;
        for (int y = 0; y < N; y++) {
            double yy = x0 + y*dx;
            for (int x = 0; x < N; x++) {
                double xx = x0 + x*dx;
                double rr = sqrt(xx*xx + yy*yy + zz*zz);
                size_t idx = ((size_t)z*N + y)*N + x;
                if (rr > R_sp) { double s = (rr - R_sp)/(R_edge - R_sp); if (s > 1) s = 1; gam[idx] = 2.0*s*s*s; }
                int j = (int)((rr - 0.5*dr_s)/dr_s);
                if (j >= 0 && j < Ns - 1) {
                    double f = (rr - (j + 0.5)*dr_s)/dr_s;
                    if (f < 0) f = 0; if (f > 1) f = 1;
                    double p0 = (1-f)*ps[j] + f*ps[j+1];
                    double pt0 = (1-f)*pts[j] + f*pts[j+1];
                    double Rs = 0.65 * R0;
                    double env = exp(-(rr*rr)/(Rs*Rs));
                    double pm = 0, ptm = 0;
                    if (ell_seed == 2) {
                        double c2 = (xx*xx - yy*yy)/(Rs*Rs), s2 = (2.0*xx*yy)/(Rs*Rs);
                        pm = aeps * env * c2;
                        ptm = -sgn * aeps * w0 * env * s2;
                    } else if (ell_seed == 3) {
                        double c3 = (xx*xx*xx - 3.0*xx*yy*yy)/(Rs*Rs*Rs);
                        double s3 = (3.0*xx*xx*yy - yy*yy*yy)/(Rs*Rs*Rs);
                        pm = aeps * env * c3;
                        ptm = -sgn * aeps * w0 * env * s3;
                    }
                    phi[idx] = p0 + pm;
                    vel[idx] = pt0 + ptm;
                }
            }
        }
    }
    free(ps); free(pts);

    pthread_t th[NTHREADS]; ZTask tk[NTHREADS];
    for (int k = 0; k < NTHREADS; k++) {
        tk[k].tid=k; tk[k].N=N; tk[k].pot=pot; tk[k].dt=dt; tk[k].inv12dx2=1.0/(12.0*dx*dx);
        tk[k].phi=phi; tk[k].vel=vel; tk[k].acc=acc; tk[k].gam=gam;
    }
    run_z(th, tk, 1);

    FILE *csv = fopen(out_csv, "w");
    fprintf(csv, "t,E15,Lz15,q2,q3,PhiL15,PhiL22,ang2,ang3\n");
    long steps = (long)llround(T_end / dt);
    long log_every = (long)llround(5.0 / dt);

    for (long s = 0; s <= steps; s++) {
        double t = s * dt;
        if (s % log_every == 0) {
            double E15=0, Lz15=0, c2r=0, c2i=0, r2sum=0, c3r=0, c3i=0, r3sum=0;
            double dV = dx*dx*dx, inv2dx = 0.5/dx;
            for (int z = 2; z < N-2; z++) {
                double zz = x0 + z*dx; if (fabs(zz) > 15.5) continue;
                for (int y = 2; y < N-2; y++) {
                    double yy = x0 + y*dx; if (zz*zz + yy*yy > 15.5*15.5) continue;
                    size_t row = ((size_t)z*N + y)*N;
                    for (int x = 2; x < N-2; x++) {
                        double xx = x0 + x*dx;
                        double r2 = xx*xx + yy*yy + zz*zz;
                        if (r2 > 225.0) continue;
                        size_t idx = row + x;
                        double px=(phi[idx+1]-phi[idx-1])*inv2dx, py=(phi[idx+N]-phi[idx-N])*inv2dx, pz=(phi[idx+(size_t)N*N]-phi[idx-(size_t)N*N])*inv2dx;
                        double ed = 0.5*vel[idx]*vel[idx] + 0.5*(px*px+py*py+pz*pz) + V_pot(phi[idx], pot);
                        E15 += ed*dV;
                        Lz15 += -vel[idx]*(xx*py - yy*px)*dV;
                        double rho2 = xx*xx + yy*yy, rho = sqrt(rho2);
                        c2r += (xx*xx - yy*yy)*ed*dV; c2i += (2*xx*yy)*ed*dV; r2sum += rho2*ed*dV;
                        c3r += (xx*xx*xx - 3*xx*yy*yy)*ed*dV; c3i += (3*xx*xx*yy - yy*yy*yy)*ed*dV; r3sum += rho2*rho*ed*dV;
                    }
                }
            }
            double q2 = hypot(c2r, c2i)/(r2sum + 1e-12);
            double q3 = hypot(c3r, c3i)/(r3sum + 1e-12);
            double ang2 = 0.5*atan2(c2i, c2r), ang3 = atan2(c3i, c3r)/3.0;
            double fl15 = sphere_flux_L(phi, N, x0, dx, 15.0);
            double fl22 = sphere_flux_L(phi, N, x0, dx, 22.0);
            fprintf(csv, "%.2f,%.4f,%.6f,%.6f,%.6f,%.6e,%.6e,%.6f,%.6f\n",
                    t, E15, Lz15, q2, q3, fl15, fl22, ang2, ang3);
            if (s % (log_every * 40) == 0) {
                printf("  t=%6.1f E15=%7.1f Lz15=%+9.3f q2=%.4f q3=%.4f PhiL15=%+.3e PhiL22=%+.3e\n",
                       t, E15, Lz15, q2, q3, fl15, fl22);
                fflush(stdout);
            }
        }
        if (s == steps) break;
        run_z(th, tk, 0);
        run_z(th, tk, 1);
        run_z(th, tk, 2);
    }

    if (slice_pref) {
        char fn[256]; snprintf(fn, sizeof(fn), "%s_eq_slice.bin", slice_pref);
        FILE *sf = fopen(fn, "wb");
        double *sl = calloc(N*N, 8);
        int z = N/2; double inv2dx = 0.5/dx;
        for (int y = 2; y < N-2; y++) {
            for (int x = 2; x < N-2; x++) {
                size_t idx = ((size_t)z*N + y)*N + x;
                double px=(phi[idx+1]-phi[idx-1])*inv2dx, py=(phi[idx+N]-phi[idx-N])*inv2dx, pz=(phi[idx+(size_t)N*N]-phi[idx-(size_t)N*N])*inv2dx;
                sl[y*N + x] = 0.5*vel[idx]*vel[idx] + 0.5*(px*px+py*py+pz*pz) + V_pot(phi[idx], pot);
            }
        }
        fwrite(&N, sizeof(int), 1, sf); fwrite(&L, sizeof(double), 1, sf);
        fwrite(sl, 8, N*N, sf); fclose(sf); free(sl);
    }
    fclose(csv); free(phi); free(vel); free(acc); free(gam);
    return 0;
}
