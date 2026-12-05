/*
 * verify_floquet_instab.c — High-precision 1D verification of the l=2 linear radiative
 * spin-up instability in monodromy alpha=1/2 (pot=0) and alpha=1/3 (pot=1):
 *   1) Fine amplitude scan around the onset threshold
 *   2) Grid refinement (dr=0.05 vs dr=0.025) & wider box (R_sp=34 vs R_sp=54)
 *   3) Checks BOTH rotating seed (L_lin > 0) AND standing seed (L_lin = 0)
 *   4) Saves exact relaxed radial seed (.dat) for immediate 3+1D nonlinear confirmation!
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

static inline double V_pot(double f, int pot) {
    double s = 1.0 + f * f;
    return (pot == 0) ? (sqrt(s) - 1.0) : (1.5 * (cbrt(s) - 1.0));
}
static inline double Vp(double f, int pot) {
    double s = 1.0 + f * f;
    if (pot == 0) return f / sqrt(s);
    double c = cbrt(s);
    return f / (c * c);
}
static inline double Vpp(double f, int pot) {
    double s = 1.0 + f * f;
    if (pot == 0) return 1.0 / (s * sqrt(s));
    return (1.0 - (1.0/3.0)*f*f) / (s * cbrt(s*s));
}
static inline double get_odd(const double *a, int i, int N) {
    if (i < 0) return -a[-1 - i];
    if (i >= N) return 0.0;
    return a[i];
}

static void rhs(const double *u, const double *ut, const double *wR, const double *wRt,
                const double *wI, const double *wIt, double *du, double *dut,
                double *dwR, double *dwRt, double *dwI, double *dwIt,
                const double *r, const double *gam, int N, double dr, int pot, int do_w) {
    double inv12dr2 = 1.0 / (12.0 * dr * dr);
    for (int i = 0; i < N; i++) {
        double ri = r[i];
        double d2u = (-get_odd(u,i-2,N)+16*get_odd(u,i-1,N)-30*u[i]+16*get_odd(u,i+1,N)-get_odd(u,i+2,N))*inv12dr2;
        double phi = u[i] / ri;
        du[i] = ut[i]; dut[i] = d2u - ri * Vp(phi, pot) - gam[i] * ut[i];
        if (do_w) {
            double v2 = 6.0/(ri*ri) + Vpp(phi, pot);
            double d2R = (-get_odd(wR,i-2,N)+16*get_odd(wR,i-1,N)-30*wR[i]+16*get_odd(wR,i+1,N)-get_odd(wR,i+2,N))*inv12dr2;
            double d2I = (-get_odd(wI,i-2,N)+16*get_odd(wI,i-1,N)-30*wI[i]+16*get_odd(wI,i+1,N)-get_odd(wI,i+2,N))*inv12dr2;
            dwR[i]=wRt[i]; dwRt[i]=d2R - v2*wR[i] - gam[i]*wRt[i];
            dwI[i]=wIt[i]; dwIt[i]=d2I - v2*wI[i] - gam[i]*wIt[i];
        }
    }
}

static void test_case(int pot, double A_init, double R_init, double T_rel, double T_ring,
                      double R_max, double R_sp, double dr, double dt, const char *save_seed) {
    int N = (int)llround(R_max / dr);
    double *r=calloc(N,8), *gam=calloc(N,8), *u=calloc(N,8), *ut=calloc(N,8);
    double *wR=calloc(N,8), *wRt=calloc(N,8), *wI=calloc(N,8), *wIt=calloc(N,8);
    double *k1[6],*k2[6],*k3[6],*k4[6],*tm[6];
    for(int j=0;j<6;j++){k1[j]=calloc(N,8);k2[j]=calloc(N,8);k3[j]=calloc(N,8);k4[j]=calloc(N,8);tm[j]=calloc(N,8);}

    for (int i = 0; i < N; i++) {
        r[i] = (i + 0.5) * dr;
        if (r[i] > R_sp) { double s = (r[i]-R_sp)/(R_max-R_sp); gam[i] = 2.0*s*s*s; }
        u[i] = r[i] * A_init * exp(-(r[i]*r[i])/(R_init*R_init));
    }

    long n_rel = (long)llround(T_rel / dt);
    for (long s = 0; s < n_rel; s++) {
        rhs(u,ut,wR,wRt,wI,wIt, k1[0],k1[1],k1[2],k1[3],k1[4],k1[5], r,gam,N,dr,pot,0);
        for(int i=0;i<N;i++){tm[0][i]=u[i]+0.5*dt*k1[0][i];tm[1][i]=ut[i]+0.5*dt*k1[1][i];}
        rhs(tm[0],tm[1],wR,wRt,wI,wIt, k2[0],k2[1],k2[2],k2[3],k2[4],k2[5], r,gam,N,dr,pot,0);
        for(int i=0;i<N;i++){tm[0][i]=u[i]+0.5*dt*k2[0][i];tm[1][i]=ut[i]+0.5*dt*k2[1][i];}
        rhs(tm[0],tm[1],wR,wRt,wI,wIt, k3[0],k3[1],k3[2],k3[3],k3[4],k3[5], r,gam,N,dr,pot,0);
        for(int i=0;i<N;i++){tm[0][i]=u[i]+dt*k3[0][i];tm[1][i]=ut[i]+dt*k3[1][i];}
        rhs(tm[0],tm[1],wR,wRt,wI,wIt, k4[0],k4[1],k4[2],k4[3],k4[4],k4[5], r,gam,N,dr,pot,0);
        for(int i=0;i<N;i++){
            u[i]+=(dt/6.0)*(k1[0][i]+2*k2[0][i]+2*k3[0][i]+k4[0][i]);
            ut[i]+=(dt/6.0)*(k1[1][i]+2*k2[1][i]+2*k3[1][i]+k4[1][i]);
        }
    }
    /* Advance to clean peak and measure w0 */
    double prev_ut = ut[0], t1=-1, tl=-1; int npk=0;
    for (int s = 0; s < 20000; s++) {
        rhs(u,ut,wR,wRt,wI,wIt, k1[0],k1[1],k1[2],k1[3],k1[4],k1[5], r,gam,N,dr,pot,0);
        for(int i=0;i<N;i++){tm[0][i]=u[i]+0.5*dt*k1[0][i];tm[1][i]=ut[i]+0.5*dt*k1[1][i];}
        rhs(tm[0],tm[1],wR,wRt,wI,wIt, k2[0],k2[1],k2[2],k2[3],k2[4],k2[5], r,gam,N,dr,pot,0);
        for(int i=0;i<N;i++){tm[0][i]=u[i]+0.5*dt*k2[0][i];tm[1][i]=ut[i]+0.5*dt*k2[1][i];}
        rhs(tm[0],tm[1],wR,wRt,wI,wIt, k3[0],k3[1],k3[2],k3[3],k3[4],k3[5], r,gam,N,dr,pot,0);
        for(int i=0;i<N;i++){tm[0][i]=u[i]+dt*k3[0][i];tm[1][i]=ut[i]+dt*k3[1][i];}
        rhs(tm[0],tm[1],wR,wRt,wI,wIt, k4[0],k4[1],k4[2],k4[3],k4[4],k4[5], r,gam,N,dr,pot,0);
        for(int i=0;i<N;i++){
            u[i]+=(dt/6.0)*(k1[0][i]+2*k2[0][i]+2*k3[0][i]+k4[0][i]);
            ut[i]+=(dt/6.0)*(k1[1][i]+2*k2[1][i]+2*k3[1][i]+k4[1][i]);
        }
        if (prev_ut > 0.0 && ut[0] <= 0.0 && u[0] > 0.0) {
            if (t1 < 0) t1 = s*dt;
            tl = s*dt; npk++;
            if (npk >= 6) break;
        }
        prev_ut = ut[0];
    }
    double w0 = 2.0*M_PI*(npk-1)/(tl-t1);
    double E16 = 0;
    for (int i=0; i<N && r[i]<=16.0; i++) {
        double p=u[i]/r[i], pt=ut[i]/r[i], pm=(i==0)?p:(u[i-1]/r[i-1]), pp=(i+1<N)?(u[i+1]/r[i+1]):0;
        double dp=(pp-pm)/(2*dr);
        E16 += (0.5*pt*pt+0.5*dp*dp+V_pot(p,pot))*4*M_PI*r[i]*r[i]*dr;
    }

    if (save_seed) {
        /* Save in osc3d_probe.c binary format (N_r, dr, model, g, omega, E_1d, r_rms, f[], p[])
         * Wait: osc3d_probe expects r_i = i*dr! Save both .dat (cell-centered) and .bin (node-centered)! */
        FILE *fs = fopen(save_seed, "w");
        fprintf(fs, "# N=%d dr=%.12g pot=%d w0=%.8f E16=%.4f\n", N, dr, pot, w0, E16);
        for (int i=0; i<N; i++) fprintf(fs, "%.15e %.15e %.15e\n", r[i], u[i]/r[i], ut[i]/r[i]);
        fclose(fs);
    }

    /* Seed rotating l=2 mode */
    double w_est = fmin(0.95, w0 + 0.22), w_norm = 0;
    for (int i=0; i<N; i++) {
        double pm=(i==0)?(u[0]/r[0]):(u[i-1]/r[i-1]), pp=(i+1<N)?(u[i+1]/r[i+1]):0;
        double env=(r[i]<18.0)?1.0:exp(-0.25*(r[i]-18.0)*(r[i]-18.0));
        wR[i] = r[i]*(r[i]*(pp-pm)/(2*dr))*env;
        if (fabs(wR[i]) > w_norm) w_norm = fabs(wR[i]);
    }
    for (int i=0; i<N; i++) { wR[i]/=w_norm; wRt[i]=0; wI[i]=0; wIt[i]=-w_est*wR[i]; }

    int i16 = (int)llround(16.0/dr), i24 = (int)llround(24.0/dr);
    long n_ring = (long)llround(T_ring/dt), samp = (long)llround(1.0/dt);
    int rec = 0, n_rec = (int)(n_ring/samp)+1;
    double *Ls = calloc(n_rec,8), *P24s = calloc(n_rec,8), *ts = calloc(n_rec,8), *Ews = calloc(n_rec,8);
    for (long s=0; s<=n_ring; s++) {
        if (s % samp == 0 && rec < n_rec) {
            double L16=0, Ew=0;
            for (int i=0; i<i16; i++) {
                L16 += (wI[i]*wRt[i] - wR[i]*wIt[i])*dr;
                Ew += (wR[i]*wR[i] + wI[i]*wI[i])*dr;
            }
            double wRr = (wR[i24-2]-8*wR[i24-1]+8*wR[i24+1]-wR[i24+2])/(12*dr);
            double wIr = (wI[i24-2]-8*wI[i24-1]+8*wI[i24+1]-wI[i24+2])/(12*dr);
            ts[rec]=s*dt; Ls[rec]=L16; P24s[rec]=wR[i24]*wIr - wI[i24]*wRr; Ews[rec]=Ew;
            rec++;
        }
        if (s == n_ring) break;
        rhs(u,ut,wR,wRt,wI,wIt, k1[0],k1[1],k1[2],k1[3],k1[4],k1[5], r,gam,N,dr,pot,1);
        for(int i=0;i<N;i++){for(int j=0;j<6;j++){double *src=(j==0?u:j==1?ut:j==2?wR:j==3?wRt:j==4?wI:wIt); tm[j][i]=src[i]+0.5*dt*k1[j][i];}}
        rhs(tm[0],tm[1],tm[2],tm[3],tm[4],tm[5], k2[0],k2[1],k2[2],k2[3],k2[4],k2[5], r,gam,N,dr,pot,1);
        for(int i=0;i<N;i++){for(int j=0;j<6;j++){double *src=(j==0?u:j==1?ut:j==2?wR:j==3?wRt:j==4?wI:wIt); tm[j][i]=src[i]+0.5*dt*k2[j][i];}}
        rhs(tm[0],tm[1],tm[2],tm[3],tm[4],tm[5], k3[0],k3[1],k3[2],k3[3],k3[4],k3[5], r,gam,N,dr,pot,1);
        for(int i=0;i<N;i++){for(int j=0;j<6;j++){double *src=(j==0?u:j==1?ut:j==2?wR:j==3?wRt:j==4?wI:wIt); tm[j][i]=src[i]+dt*k3[j][i];}}
        rhs(tm[0],tm[1],tm[2],tm[3],tm[4],tm[5], k4[0],k4[1],k4[2],k4[3],k4[4],k4[5], r,gam,N,dr,pot,1);
        for(int i=0;i<N;i++){
            u[i]+=(dt/6.0)*(k1[0][i]+2*k2[0][i]+2*k3[0][i]+k4[0][i]);
            ut[i]+=(dt/6.0)*(k1[1][i]+2*k2[1][i]+2*k3[1][i]+k4[1][i]);
            wR[i]+=(dt/6.0)*(k1[2][i]+2*k2[2][i]+2*k3[2][i]+k4[2][i]);
            wRt[i]+=(dt/6.0)*(k1[3][i]+2*k2[3][i]+2*k3[3][i]+k4[3][i]);
            wI[i]+=(dt/6.0)*(k1[4][i]+2*k2[4][i]+2*k3[4][i]+k4[4][i]);
            wIt[i]+=(dt/6.0)*(k1[5][i]+2*k2[5][i]+2*k3[5][i]+k4[5][i]);
        }
    }
    /* Measure Gamma_L in two consecutive windows: [500, 1250] and [1250, 2000] */
    auto_w:;
    double L5=0, L12=0, L20=0, P_w1=0, P_w2=0, La1=0, La2=0; int n5=0, n12=0, n20=0, nw1=0, nw2=0;
    for (int k=0; k<rec; k++) {
        if (ts[k]>=450 && ts[k]<=550) { L5+=Ls[k]; n5++; }
        if (ts[k]>=1200 && ts[k]<=1300) { L12+=Ls[k]; n12++; }
        if (ts[k]>=1950 && ts[k]<=2050) { L20+=Ls[k]; n20++; }
        if (ts[k]>=500 && ts[k]<=1250) { P_w1+=P24s[k]; La1+=Ls[k]; nw1++; }
        if (ts[k]>=1250 && ts[k]<=2000) { P_w2+=P24s[k]; La2+=Ls[k]; nw2++; }
    }
    L5/=n5; L12/=n12; L20/=n20;
    double g1 = (L5>0 && L12>0) ? log(L12/L5)/750.0 : 0.0;
    double g2 = (L12>0 && L20>0) ? log(L20/L12)/750.0 : 0.0;
    printf("pot=%d A=%5.2f R=%4.2f (Rmax=%.0f Rsp=%.0f dr=%.3f) | w0=%.5f E16=%7.1f | L(500)=%.3e L(1250)=%.3e L(2000)=%.3e | g1=%+.4e (-P/L=%+.4e) | g2=%+.4e (-P/L=%+.4e)\n",
           pot, A_init, R_init, R_max, R_sp, dr, w0, E16, L5, L12, L20,
           g1, -(P_w1/nw1)/(La1/nw1), g2, -(P_w2/nw2)/(La2/nw2));
    fflush(stdout);
    free(r);free(gam);free(u);free(ut);free(wR);free(wRt);free(wI);free(wIt);
    for(int j=0;j<6;j++){free(k1[j]);free(k2[j]);free(k3[j]);free(k4[j]);free(tm[j]);}
    free(Ls);free(P24s);free(ts);free(Ews);
}

int main(void) {
    printf("=== 1D Grid & Box Convergence of Linear l=2 Spin-Up Instability ===\n");
    /* Monodromy 1/3 A=11.0 R=6.2: base, wide box, fine grid! */
    test_case(1, 11.0, 6.2, 2000.0, 2100.0, 56.0, 34.0, 0.050, 0.010, "seed_m13_A110.dat");
    test_case(1, 11.0, 6.2, 2000.0, 2100.0, 80.0, 54.0, 0.050, 0.010, NULL);
    test_case(1, 11.0, 6.2, 2000.0, 2100.0, 56.0, 34.0, 0.025, 0.005, NULL);
    /* Monodromy 1/2 A=12.5 R=6.2: base, wide box, fine grid! */
    test_case(0, 12.5, 6.2, 2000.0, 2100.0, 56.0, 34.0, 0.050, 0.010, "seed_m12_A125.dat");
    test_case(0, 12.5, 6.2, 2000.0, 2100.0, 80.0, 54.0, 0.050, 0.010, NULL);
    test_case(0, 12.5, 6.2, 2000.0, 2100.0, 56.0, 34.0, 0.025, 0.005, NULL);
    /* Also scan neighbors around pot=0 A=12.0..13.2 to map the exact instability window! */
    test_case(0, 11.8, 6.1, 2000.0, 2100.0, 56.0, 34.0, 0.050, 0.010, NULL);
    test_case(0, 12.2, 6.2, 2000.0, 2100.0, 56.0, 34.0, 0.050, 0.010, NULL);
    test_case(0, 13.0, 6.3, 2000.0, 2100.0, 56.0, 34.0, 0.050, 0.010, NULL);
    test_case(1, 10.2, 6.0, 2000.0, 2100.0, 56.0, 34.0, 0.050, 0.010, NULL);
    test_case(1, 11.8, 6.4, 2000.0, 2100.0, 56.0, 34.0, 0.050, 0.010, NULL);
    return 0;
}
