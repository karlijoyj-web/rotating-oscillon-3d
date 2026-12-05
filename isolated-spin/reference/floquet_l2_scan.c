/*
 * floquet_l2_scan.c — Exact 1+1D radial complex l=2 Floquet linear perturbation solver.
 *
 * Evolves a spherical 3+1D oscillon phi_0(r, t) = u(r, t)/r AND a COMPLEX rotating
 * l=2, m=+2 linear perturbation psi_2(r, t) = (wR + i*wI)/r:
 *   w_tt = w_rr - (6/r^2 + V''(phi_0)) w - gamma(r) w_t
 *
 * Exact Noether angular momentum of the rotating l=2, m=+2 mode:
 *   L_lin(R) = int_0^R [ -Im(w^* w_t) ] dr = int_0^R (wI * wRt - wR * wIt) dr
 *   dL_lin/dt = -Phi_L(R),   Phi_L(R) = [ Im(w^* w_r) ]_{r=R} = (wR * wIr - wI * wRr)
 *
 * Complex FFT of w(R, t) separates:
 *   - omega > 0: co-rotating m=+2 waves (3*w0 + dw2 -> SPIN-DOWN, Phi_L > 0)
 *   - omega < 0: counter-rotating m=-2 waves (-(3*w0 - dw2) -> SPIN-UP, Phi_L < 0!)
 *
 * Supports 4 potentials:
 *   0: monodromy alpha=1/2: V = sqrt(1+phi^2) - 1
 *   1: monodromy alpha=1/3: V = 1.5*((1+phi^2)^(1/3) - 1)
 *   2: log:                 V = 0.5*ln(1+phi^2)
 *   3: atan:                V' = atan(phi)
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

static inline double V_pot(double f, int pot) {
    double s = 1.0 + f * f;
    if (pot == 0) return sqrt(s) - 1.0;
    if (pot == 1) return 1.5 * (cbrt(s) - 1.0);
    if (pot == 2) return 0.5 * log(s);
    return f * atan(f) - 0.5 * log(s);
}
static inline double Vp(double f, int pot) {
    double s = 1.0 + f * f;
    if (pot == 0) return f / sqrt(s);
    if (pot == 1) { double c = cbrt(s); return f / (c * c); }
    if (pot == 2) return f / s;
    return atan(f);
}
static inline double Vpp(double f, int pot) {
    double s = 1.0 + f * f;
    if (pot == 0) return 1.0 / (s * sqrt(s));
    if (pot == 1) return (1.0 - (1.0/3.0)*f*f) / (s * cbrt(s*s));
    if (pot == 2) return (1.0 - f * f) / (s * s);
    return 1.0 / s;
}

static inline double get_odd(const double *a, int i, int N) {
    if (i < 0) return -a[-1 - i];
    if (i >= N) return 0.0;
    return a[i];
}

static void rhs_all(const double *u, const double *ut,
                    const double *wR, const double *wRt,
                    const double *wI, const double *wIt,
                    double *du, double *dut,
                    double *dwR, double *dwRt,
                    double *dwI, double *dwIt,
                    const double *r, const double *gam, int N, double dr, int pot, int do_w) {
    double inv12dr2 = 1.0 / (12.0 * dr * dr);
    for (int i = 0; i < N; i++) {
        double ri = r[i];
        double d2u = (-get_odd(u,i-2,N) + 16.0*get_odd(u,i-1,N) - 30.0*u[i]
                      + 16.0*get_odd(u,i+1,N) - get_odd(u,i+2,N)) * inv12dr2;
        double phi = u[i] / ri;
        du[i]  = ut[i];
        dut[i] = d2u - ri * Vp(phi, pot) - gam[i] * ut[i];
        if (do_w) {
            double v2 = 6.0 / (ri * ri) + Vpp(phi, pot);
            double d2R = (-get_odd(wR,i-2,N) + 16.0*get_odd(wR,i-1,N) - 30.0*wR[i]
                          + 16.0*get_odd(wR,i+1,N) - get_odd(wR,i+2,N)) * inv12dr2;
            double d2I = (-get_odd(wI,i-2,N) + 16.0*get_odd(wI,i-1,N) - 30.0*wI[i]
                          + 16.0*get_odd(wI,i+1,N) - get_odd(wI,i+2,N)) * inv12dr2;
            dwR[i]  = wRt[i];
            dwRt[i] = d2R - v2 * wR[i] - gam[i] * wRt[i];
            dwI[i]  = wIt[i];
            dwIt[i] = d2I - v2 * wI[i] - gam[i] * wIt[i];
        }
    }
}

static void run_one(int pot, double A_init, double R_init, double T_rel, double T_ring, const char *trace_csv) {
    double R_max = 56.0, R_sp = 34.0, dr = 0.05, dt = 0.01;
    int N = (int)llround(R_max / dr);

    double *r = calloc(N, sizeof(double)), *gam = calloc(N, sizeof(double));
    double *u = calloc(N, sizeof(double)), *ut = calloc(N, sizeof(double));
    double *wR = calloc(N, sizeof(double)), *wRt = calloc(N, sizeof(double));
    double *wI = calloc(N, sizeof(double)), *wIt = calloc(N, sizeof(double));
    double *k1[6], *k2[6], *k3[6], *k4[6], *tmp[6];
    for (int j = 0; j < 6; j++) {
        k1[j]=calloc(N,sizeof(double)); k2[j]=calloc(N,sizeof(double));
        k3[j]=calloc(N,sizeof(double)); k4[j]=calloc(N,sizeof(double));
        tmp[j]=calloc(N,sizeof(double));
    }

    for (int i = 0; i < N; i++) {
        r[i] = (i + 0.5) * dr;
        if (r[i] > R_sp) {
            double s = (r[i] - R_sp) / (R_max - R_sp);
            gam[i] = 2.0 * s * s * s;
        }
        u[i] = r[i] * A_init * exp(-(r[i]*r[i]) / (R_init*R_init));
    }

    /* Phase 1: relax spherical oscillon */
    long n_rel = (long)llround(T_rel / dt);
    for (long s = 0; s < n_rel; s++) {
        rhs_all(u,ut,wR,wRt,wI,wIt, k1[0],k1[1],k1[2],k1[3],k1[4],k1[5], r,gam,N,dr,pot,0);
        for (int i=0;i<N;i++){ tmp[0][i]=u[i]+0.5*dt*k1[0][i]; tmp[1][i]=ut[i]+0.5*dt*k1[1][i]; }
        rhs_all(tmp[0],tmp[1],wR,wRt,wI,wIt, k2[0],k2[1],k2[2],k2[3],k2[4],k2[5], r,gam,N,dr,pot,0);
        for (int i=0;i<N;i++){ tmp[0][i]=u[i]+0.5*dt*k2[0][i]; tmp[1][i]=ut[i]+0.5*dt*k2[1][i]; }
        rhs_all(tmp[0],tmp[1],wR,wRt,wI,wIt, k3[0],k3[1],k3[2],k3[3],k3[4],k3[5], r,gam,N,dr,pot,0);
        for (int i=0;i<N;i++){ tmp[0][i]=u[i]+dt*k3[0][i]; tmp[1][i]=ut[i]+dt*k3[1][i]; }
        rhs_all(tmp[0],tmp[1],wR,wRt,wI,wIt, k4[0],k4[1],k4[2],k4[3],k4[4],k4[5], r,gam,N,dr,pot,0);
        for (int i=0;i<N;i++){
            u[i]  += (dt/6.0)*(k1[0][i]+2*k2[0][i]+2*k3[0][i]+k4[0][i]);
            ut[i] += (dt/6.0)*(k1[1][i]+2*k2[1][i]+2*k3[1][i]+k4[1][i]);
        }
    }
    /* Advance to clean positive peak and measure carrier w0 over 4 cycles */
    double prev_ut = ut[0], t_pk1 = -1, t_pk_last = -1; int npk = 0;
    for (int s = 0; s < 10000; s++) {
        rhs_all(u,ut,wR,wRt,wI,wIt, k1[0],k1[1],k1[2],k1[3],k1[4],k1[5], r,gam,N,dr,pot,0);
        for (int i=0;i<N;i++){ tmp[0][i]=u[i]+0.5*dt*k1[0][i]; tmp[1][i]=ut[i]+0.5*dt*k1[1][i]; }
        rhs_all(tmp[0],tmp[1],wR,wRt,wI,wIt, k2[0],k2[1],k2[2],k2[3],k2[4],k2[5], r,gam,N,dr,pot,0);
        for (int i=0;i<N;i++){ tmp[0][i]=u[i]+0.5*dt*k2[0][i]; tmp[1][i]=ut[i]+0.5*dt*k2[1][i]; }
        rhs_all(tmp[0],tmp[1],wR,wRt,wI,wIt, k3[0],k3[1],k3[2],k3[3],k3[4],k3[5], r,gam,N,dr,pot,0);
        for (int i=0;i<N;i++){ tmp[0][i]=u[i]+dt*k3[0][i]; tmp[1][i]=ut[i]+dt*k3[1][i]; }
        rhs_all(tmp[0],tmp[1],wR,wRt,wI,wIt, k4[0],k4[1],k4[2],k4[3],k4[4],k4[5], r,gam,N,dr,pot,0);
        for (int i=0;i<N;i++){
            u[i]  += (dt/6.0)*(k1[0][i]+2*k2[0][i]+2*k3[0][i]+k4[0][i]);
            ut[i] += (dt/6.0)*(k1[1][i]+2*k2[1][i]+2*k3[1][i]+k4[1][i]);
        }
        if (prev_ut > 0.0 && ut[0] <= 0.0 && u[0] > 0.0) {
            if (t_pk1 < 0) t_pk1 = s * dt;
            t_pk_last = s * dt;
            npk++;
            if (npk >= 5) break;
        }
        prev_ut = ut[0];
    }
    double w0 = (npk >= 2) ? 2.0 * M_PI * (npk - 1) / (t_pk_last - t_pk1) : 0.6;
    double phi0_pk = u[0] / r[0];

    /* Compute core energy E16 */
    double E16 = 0.0;
    for (int i = 0; i < N && r[i] <= 16.0; i++) {
        double p = u[i]/r[i], pt = ut[i]/r[i];
        double pm = (i==0)?p:(u[i-1]/r[i-1]), pp = (i+1<N)?(u[i+1]/r[i+1]):0.0;
        double dp = (pp - pm)/(2*dr);
        E16 += (0.5*pt*pt + 0.5*dp*dp + V_pot(p, pot)) * 4.0*M_PI*r[i]*r[i]*dr;
    }

    /* Initialize rotating l=2, m=+2 seed: wR = r*(r*dphi0/dr), wIt = -w_est * wR (gives L_lin > 0!) */
    double w_est = fmin(0.95, w0 + 0.22);
    double w_norm = 0.0;
    for (int i = 0; i < N; i++) {
        double pm = (i==0)?(u[0]/r[0]):(u[i-1]/r[i-1]);
        double pp = (i+1<N)?(u[i+1]/r[i+1]):0.0;
        double dp = (pp - pm)/(2*dr);
        double env = (r[i] < 18.0) ? 1.0 : exp(-0.25*(r[i]-18.0)*(r[i]-18.0));
        wR[i] = r[i] * (r[i] * dp) * env;
        if (fabs(wR[i]) > w_norm) w_norm = fabs(wR[i]);
    }
    for (int i = 0; i < N; i++) {
        wR[i] /= (w_norm > 1e-12 ? w_norm : 1.0);
        wRt[i] = 0.0;
        wI[i]  = 0.0;
        wIt[i] = -w_est * wR[i];
    }

    /* Evolve complex l=2 perturbation and measure L_lin(R=16), Phi_L(R=16), Phi_L(R=24) */
    int i16 = (int)llround(16.0 / dr);
    int i24 = (int)llround(24.0 / dr);
    long n_ring = (long)llround(T_ring / dt);
    long samp = (long)llround(0.25 / dt);
    int n_rec = (int)(n_ring / samp) + 1;
    double *t_arr = calloc(n_rec, sizeof(double));
    double *L_arr = calloc(n_rec, sizeof(double));
    double *P16_arr = calloc(n_rec, sizeof(double));
    double *P24_arr = calloc(n_rec, sizeof(double));
    double *wR24 = calloc(n_rec, sizeof(double)), *wI24 = calloc(n_rec, sizeof(double));
    double *wRr24 = calloc(n_rec, sizeof(double)), *wIr24 = calloc(n_rec, sizeof(double));
    int rec = 0;

    FILE *fcsv = trace_csv ? fopen(trace_csv, "w") : NULL;
    if (fcsv) fprintf(fcsv, "t,L16,Phi16,Phi24,wR24,wI24\n");

    for (long s = 0; s <= n_ring; s++) {
        if (s % samp == 0 && rec < n_rec) {
            double L16 = 0.0;
            for (int i = 0; i < i16; i++) L16 += (wI[i]*wRt[i] - wR[i]*wIt[i]) * dr;
            double wRr16 = (wR[i16-2] - 8*wR[i16-1] + 8*wR[i16+1] - wR[i16+2])/(12*dr);
            double wIr16 = (wI[i16-2] - 8*wI[i16-1] + 8*wI[i16+1] - wI[i16+2])/(12*dr);
            double Phi16 = wR[i16]*wIr16 - wI[i16]*wRr16;
            double wRr24_v = (wR[i24-2] - 8*wR[i24-1] + 8*wR[i24+1] - wR[i24+2])/(12*dr);
            double wIr24_v = (wI[i24-2] - 8*wI[i24-1] + 8*wI[i24+1] - wI[i24+2])/(12*dr);
            double Phi24 = wR[i24]*wIr24_v - wI[i24]*wRr24_v;
            t_arr[rec] = s*dt; L_arr[rec] = L16; P16_arr[rec] = Phi16; P24_arr[rec] = Phi24;
            wR24[rec] = wR[i24]; wI24[rec] = wI[i24]; wRr24[rec] = wRr24_v; wIr24[rec] = wIr24_v;
            if (fcsv) fprintf(fcsv, "%.3f,%.8e,%.8e,%.8e,%.8e,%.8e\n", s*dt, L16, Phi16, Phi24, wR[i24], wI[i24]);
            rec++;
        }
        if (s == n_ring) break;
        rhs_all(u,ut,wR,wRt,wI,wIt, k1[0],k1[1],k1[2],k1[3],k1[4],k1[5], r,gam,N,dr,pot,1);
        for (int i=0;i<N;i++){
            tmp[0][i]=u[i]+0.5*dt*k1[0][i];  tmp[1][i]=ut[i]+0.5*dt*k1[1][i];
            tmp[2][i]=wR[i]+0.5*dt*k1[2][i]; tmp[3][i]=wRt[i]+0.5*dt*k1[3][i];
            tmp[4][i]=wI[i]+0.5*dt*k1[4][i]; tmp[5][i]=wIt[i]+0.5*dt*k1[5][i];
        }
        rhs_all(tmp[0],tmp[1],tmp[2],tmp[3],tmp[4],tmp[5], k2[0],k2[1],k2[2],k2[3],k2[4],k2[5], r,gam,N,dr,pot,1);
        for (int i=0;i<N;i++){
            tmp[0][i]=u[i]+0.5*dt*k2[0][i];  tmp[1][i]=ut[i]+0.5*dt*k2[1][i];
            tmp[2][i]=wR[i]+0.5*dt*k2[2][i]; tmp[3][i]=wRt[i]+0.5*dt*k2[3][i];
            tmp[4][i]=wI[i]+0.5*dt*k2[4][i]; tmp[5][i]=wIt[i]+0.5*dt*k2[5][i];
        }
        rhs_all(tmp[0],tmp[1],tmp[2],tmp[3],tmp[4],tmp[5], k3[0],k3[1],k3[2],k3[3],k3[4],k3[5], r,gam,N,dr,pot,1);
        for (int i=0;i<N;i++){
            tmp[0][i]=u[i]+dt*k3[0][i];  tmp[1][i]=ut[i]+dt*k3[1][i];
            tmp[2][i]=wR[i]+dt*k3[2][i]; tmp[3][i]=wRt[i]+dt*k3[3][i];
            tmp[4][i]=wI[i]+dt*k3[4][i]; tmp[5][i]=wIt[i]+dt*k3[5][i];
        }
        rhs_all(tmp[0],tmp[1],tmp[2],tmp[3],tmp[4],tmp[5], k4[0],k4[1],k4[2],k4[3],k4[4],k4[5], r,gam,N,dr,pot,1);
        for (int i=0;i<N;i++){
            u[i]   += (dt/6.0)*(k1[0][i]+2*k2[0][i]+2*k3[0][i]+k4[0][i]);
            ut[i]  += (dt/6.0)*(k1[1][i]+2*k2[1][i]+2*k3[1][i]+k4[1][i]);
            wR[i]  += (dt/6.0)*(k1[2][i]+2*k2[2][i]+2*k3[2][i]+k4[2][i]);
            wRt[i] += (dt/6.0)*(k1[3][i]+2*k2[3][i]+2*k3[3][i]+k4[3][i]);
            wI[i]  += (dt/6.0)*(k1[4][i]+2*k2[4][i]+2*k3[4][i]+k4[4][i]);
            wIt[i] += (dt/6.0)*(k1[5][i]+2*k2[5][i]+2*k3[5][i]+k4[5][i]);
        }
    }
    if (fcsv) fclose(fcsv);

    /* Measure growth/decay rate Gamma_L = (1/L) dL/dt on [T_ring*0.3, T_ring*0.95]
     * AND split outgoing flux at r=24 into omega > +1 (m=+2 spin-down) vs omega < -1 (m=-2 SPIN-UP!) */
    int i0 = (int)(0.30 * rec), i1 = (int)(0.95 * rec), M = i1 - i0;
    double L_beg = 0, L_end = 0; int nh = M / 8;
    for (int k = 0; k < nh; k++) { L_beg += L_arr[i0 + k]; L_end += L_arr[i1 - nh + k]; }
    L_beg /= nh; L_end /= nh;
    double dt_span = t_arr[i1 - nh/2] - t_arr[i0 + nh/2];
    double Gamma_L = (L_beg > 1e-12 && L_end > 1e-12) ? log(L_end / L_beg) / dt_span : 0.0;
    double avg_P16 = 0, avg_P24 = 0, avg_L = 0;
    for (int k = i0; k < i1; k++) { avg_P16 += P16_arr[k]; avg_P24 += P24_arr[k]; avg_L += L_arr[k]; }
    avg_P16 /= M; avg_P24 /= M; avg_L /= M;

    /* DFT of complex w(24, t) and wr(24, t) with Hann window to measure Phi_+ (w>+1) vs Phi_- (w<-1) */
    double dt_s = 0.25;
    double Phi_pos = 0.0, Phi_neg = 0.0;
    double w_pos_pk = 0, p_pos_max = 0, w_neg_pk = 0, p_neg_max = 0;
    double norm_w = 0.0;
    for (int k = 0; k < M; k++) { double hw = 0.5*(1.0 - cos(2.0*M_PI*k/(M-1))); norm_w += hw*hw; }
    for (int f = 1; f < M; f++) {
        double om = (f <= M/2) ? (2.0*M_PI*f/(M*dt_s)) : (2.0*M_PI*(f - M)/(M*dt_s));
        if (fabs(om) < 1.02 || fabs(om) > 4.5) continue;
        double WRe=0, WIm=0, WRr=0, WIr=0;
        for (int k = 0; k < M; k++) {
            double hw = 0.5*(1.0 - cos(2.0*M_PI*k/(M-1)));
            double ang = om * (k * dt_s); /* e^{+i om t}: positive om picks out e^{-i om t}! */
            double c = cos(ang), sn = sin(ang);
            double r1 = wR24[i0+k]*hw, i1v = wI24[i0+k]*hw;
            double r2 = wRr24[i0+k]*hw, i2v = wIr24[i0+k]*hw;
            WRe += r1*c - i1v*sn; WIm += r1*sn + i1v*c;
            WRr += r2*c - i2v*sn; WIr += r2*sn + i2v*c;
        }
        /* Parseval contribution to Im(w^* w_r) = (WRe*WIr - WIm*WRr) / (M * norm_w) */
        double flux_om = (WRe * WIr - WIm * WRr) / (M * norm_w);
        if (om > 1.0) {
            Phi_pos += flux_om;
            if (fabs(flux_om) > p_pos_max) { p_pos_max = fabs(flux_om); w_pos_pk = om; }
        } else {
            Phi_neg += flux_om;
            if (fabs(flux_om) > p_neg_max) { p_neg_max = fabs(flux_om); w_neg_pk = -om; }
        }
    }

    printf("pot=%d A=%5.2f R=%4.2f | f0=%6.2f E16=%7.1f w0=%.4f | L_avg=%9.3e Gamma_L=%+.4e (-Phi24/L=%+.4e) | Phi24=%+.3e [m+2@%.3f:%+.3e | m-2@%.3f:%+.3e] ratio(|-|/|+)=%.3f %s\n",
           pot, A_init, R_init, phi0_pk, E16, w0, avg_L, Gamma_L, -avg_P24 / (avg_L + 1e-30),
           avg_P24, w_pos_pk, Phi_pos, w_neg_pk, Phi_neg,
           fabs(Phi_neg) / (fabs(Phi_pos) + 1e-30),
           (Gamma_L > 1e-5 || avg_P24 < 0.0) ? "<<< SPIN-UP!!!" : "");
    fflush(stdout);

    free(r); free(gam); free(u); free(ut); free(wR); free(wRt); free(wI); free(wIt);
    for (int j=0;j<6;j++){ free(k1[j]); free(k2[j]); free(k3[j]); free(k4[j]); free(tmp[j]); }
    free(t_arr); free(L_arr); free(P16_arr); free(P24_arr); free(wR24); free(wI24); free(wRr24); free(wIr24);
}

int main(void) {
    printf("=== 1D Complex l=2 Floquet Radiative Spin-Up / Spin-Down Scan ===\n");
    printf("--- Monodromy alpha=1/2 (pot=0) ---\n");
    double As0[] = {5.0, 6.5, 8.0, 9.5, 11.0, 12.5, 14.0, 15.5, 17.5, 20.0};
    double Rs0[] = {4.5, 5.0, 5.5, 5.8,  6.0,  6.2,  6.5,  6.8,  7.2,  7.5};
    for (int i = 0; i < 10; i++) run_one(0, As0[i], Rs0[i], 1500.0, 1200.0, NULL);

    printf("\n--- Monodromy alpha=1/3 (pot=1) ---\n");
    double As1[] = {5.0, 7.0, 9.0, 11.0, 13.0, 15.0};
    double Rs1[] = {4.5, 5.2, 5.8,  6.2,  6.6,  7.0};
    for (int i = 0; i < 6; i++) run_one(1, As1[i], Rs1[i], 1500.0, 1200.0, NULL);

    printf("\n--- Log potential (pot=2) & Arctan potential (pot=3) ---\n");
    run_one(2, 4.0, 4.5, 1500.0, 1200.0, NULL);
    run_one(2, 6.0, 5.5, 1500.0, 1200.0, NULL);
    run_one(2, 8.0, 6.5, 1500.0, 1200.0, NULL);
    run_one(3, 7.0, 5.0, 1500.0, 1200.0, NULL);
    run_one(3, 10.0, 6.0, 1500.0, 1200.0, NULL);
    run_one(3, 13.0, 6.8, 1500.0, 1200.0, NULL);
    return 0;
}
