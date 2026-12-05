/* Radial l=2 scattering on a real spherical background. Primary evolution by
 * Gemini 4 Neon (Google). Paired drives and wave-fit audit by GPT-6.2 (OpenAI).
 * Times and radii are simulation units. Send standard output to a fresh CSV.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

static inline double Vp(double f)  { return f / sqrt(1.0 + f*f); }
static inline double Vpp(double f) { double s = 1.0 + f*f; return 1.0 / (s * sqrt(s)); }
static inline double get_odd(const double *a, int i, int N) {
    if (i < 0) return -a[-1 - i];
    if (i >= N) return 0.0;
    return a[i];
}

static void rhs(const double *u, const double *ut,
                const double *wR, const double *wRt, const double *wI, const double *wIt,
                double *du, double *dut, double *dwR, double *dwRt, double *dwI, double *dwIt,
                const double *r, const double *gam, int N, double dr,
                int with_osc, double srcR, double srcI, int i_src, int half_source) {
    double inv12 = 1.0/(12.0*dr*dr);
    for (int i = 0; i < N; i++) {
        double ri = r[i];
        if (with_osc) {
            double d2u = (-get_odd(u,i-2,N)+16*get_odd(u,i-1,N)-30*u[i]+16*get_odd(u,i+1,N)-get_odd(u,i+2,N))*inv12;
            du[i] = ut[i]; dut[i] = d2u - ri*Vp(u[i]/ri) - gam[i]*ut[i];
        } else { du[i]=0; dut[i]=0; }
        double v2 = 6.0/(ri*ri) + (with_osc ? Vpp(u[i]/ri) : 1.0);
        double d2R = (-get_odd(wR,i-2,N)+16*get_odd(wR,i-1,N)-30*wR[i]+16*get_odd(wR,i+1,N)-get_odd(wR,i+2,N))*inv12;
        double d2I = (-get_odd(wI,i-2,N)+16*get_odd(wI,i-1,N)-30*wI[i]+16*get_odd(wI,i+1,N)-get_odd(wI,i+2,N))*inv12;
        dwR[i]=wRt[i]; dwRt[i]=d2R - v2*wR[i] - gam[i]*wRt[i];
        dwI[i]=wIt[i]; dwIt[i]=d2I - v2*wI[i] - gam[i]*wIt[i];
    }
    for (int i = i_src - half_source; i <= i_src + half_source; i++) {
        if (i >= 0 && i < N) {
            double d = r[i] - r[i_src], g = exp(-d*d / 0.5);
            dwRt[i] += srcR*g; dwIt[i] += srcI*g;
        }
    }
}

/* The legacy sign gives the original comparison on identical field samples. */
static void h2_plus(double x, int legacy, double *re, double *im) {
    double a = -3.0/x, b = legacy ? 3.0/(x*x)-1.0 : 1.0-3.0/(x*x), c = cos(x), s = sin(x);
    *re = a*c - b*s; *im = a*s + b*c;
}

static void fit_l2(const double *r, int i1, int i2, double k,
                   const double *yr, const double *yi, int legacy, double *mp, double *mm) {
    double M11=0,M22=0,M12r=0,M12i=0,b1r=0,b1i=0,b2r=0,b2i=0;
    for (int i = i1; i <= i2; i++) {
        double fr, fi; h2_plus(k*r[i], legacy, &fr, &fi);
        M11 += fr*fr+fi*fi; M22 += fr*fr+fi*fi;
        M12r += fr*fr-fi*fi; M12i += -2*fr*fi;
        b1r += fr*yr[i]+fi*yi[i]; b1i += fr*yi[i]-fi*yr[i];
        b2r += fr*yr[i]-fi*yi[i]; b2i += fr*yi[i]+fi*yr[i];
    }
    double det = M11*M22 - (M12r*M12r + M12i*M12i);
    double c1r=(M22*b1r-(M12r*b2r-M12i*b2i))/det, c1i=(M22*b1i-(M12r*b2i+M12i*b2r))/det;
    double c2r=(M11*b2r-(M12r*b1r+M12i*b1i))/det, c2i=(M11*b2i-(M12r*b1i-M12i*b1r))/det;
    *mp = hypot(c1r, c1i); *mm = hypot(c2r, c2i);
}

/* m_sign = -1 drives m=-2 (e^{+i w t}), m_sign = +1 drives m=+2 (e^{-i w t})! */
static void measure(const char *seed_path, const char *tag, double w_in, int m_sign,
                    double dr, double R_max, double R_sp, double T_tot, int half_source,
                    double partner) {
    int N = (int)llround(R_max / dr);
    double dt = (dr < 0.04) ? 0.006 : 0.012;
    double *r=calloc(N,8), *gam=calloc(N,8), *u0=calloc(N,8), *ut0=calloc(N,8);
    for (int i = 0; i < N; i++) {
        r[i] = (i + 0.5)*dr;
        if (r[i] > R_sp) { double s=(r[i]-R_sp)/(R_max-R_sp); gam[i]=2.0*s*s*s; }
    }
    FILE *fp = fopen(seed_path, "r");
    if (!fp) { perror(seed_path); exit(1); }
    double rs[4000], ps[4000], pts[4000]; int ns = 0; char line[256];
    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        if (ns >= 4000 || sscanf(line, "%lf %lf %lf", &rs[ns], &ps[ns], &pts[ns]) != 3) {
            fprintf(stderr, "Invalid radial seed row\n"); exit(1);
        }
        ns++;
    }
    fclose(fp);
    if (ns < 3 || !(rs[1] > rs[0])) { fprintf(stderr, "Invalid radial nodes\n"); exit(1); }
    for (int i = 0; i < N; i++) {
        if (r[i] >= rs[ns-1]) continue;
        int j = (int)((r[i]-rs[0])/(rs[1]-rs[0]));
        if (j<0) j=0; if (j>=ns-1) j=ns-2;
        double f = (r[i]-rs[j])/(rs[j+1]-rs[j]);
        u0[i] = r[i]*((1-f)*ps[j]+f*ps[j+1]); ut0[i] = r[i]*((1-f)*pts[j]+f*pts[j+1]);
    }
    int i_src = (int)llround(32.0/dr), i_flx = (int)llround(22.0/dr);
    int i1 = (int)llround(16.0/dr), i2 = (int)llround(27.0/dr);
    double *u=calloc(N,8), *ut=calloc(N,8), *wR=calloc(N,8), *wRt=calloc(N,8), *wI=calloc(N,8), *wIt=calloc(N,8);
    double *k1[6],*k2[6],*k3[6],*k4[6],*tmp[6];
    for(int j=0;j<6;j++){k1[j]=calloc(N,8);k2[j]=calloc(N,8);k3[j]=calloc(N,8);k4[j]=calloc(N,8);tmp[j]=calloc(N,8);}
    double *mr=calloc(N,8), *mi=calloc(N,8);
    double *pr=calloc(N,sizeof(double)), *pi=calloc(N,sizeof(double));
    double conversion[2][2] = {{0}};

    double T_dem = T_tot - 600.0;
    long steps = (long)llround(T_tot/dt), s_dem = (long)llround(T_dem/dt);
    double k_w = sqrt(w_in*w_in - 1.0);
    double amp[2][2], bulk[2]={0,0}, flux=0;

    for (int with_osc = 0; with_osc <= 1; with_osc++) {
        memcpy(u,u0,N*8); memcpy(ut,ut0,N*8);
        memset(wR,0,N*8); memset(wRt,0,N*8); memset(wI,0,N*8); memset(wIt,0,N*8);
        memset(mr,0,N*8); memset(mi,0,N*8);
        memset(pr,0,N*sizeof(double)); memset(pi,0,N*sizeof(double));
        double wsum=0, psum=0; int np=0;
        for (long s = 0; s < steps; s++) {
            double t0=s*dt, tm=t0+0.5*dt, t1=t0+dt;
            double r0=(t0<50)?0.5*(1-cos(M_PI*t0/50)):1.0, rm=(tm<50)?0.5*(1-cos(M_PI*tm/50)):1.0, r1=(t1<50)?0.5*(1-cos(M_PI*t1/50)):1.0;
            /* m_sign=-1 => e^{+i w t}; m_sign=+1 => e^{-i w t} */
            double sR0=r0*cos(w_in*t0), sI0=-m_sign*r0*sin(w_in*t0);
            double sRm=rm*cos(w_in*tm), sIm=-m_sign*rm*sin(w_in*tm);
            double sR1=r1*cos(w_in*t1), sI1=-m_sign*r1*sin(w_in*t1);
            rhs(u,ut,wR,wRt,wI,wIt, k1[0],k1[1],k1[2],k1[3],k1[4],k1[5], r,gam,N,dr,with_osc,sR0,sI0,i_src,half_source);
            for(int i=0;i<N;i++){tmp[0][i]=u[i]+0.5*dt*k1[0][i];tmp[1][i]=ut[i]+0.5*dt*k1[1][i];tmp[2][i]=wR[i]+0.5*dt*k1[2][i];tmp[3][i]=wRt[i]+0.5*dt*k1[3][i];tmp[4][i]=wI[i]+0.5*dt*k1[4][i];tmp[5][i]=wIt[i]+0.5*dt*k1[5][i];}
            rhs(tmp[0],tmp[1],tmp[2],tmp[3],tmp[4],tmp[5], k2[0],k2[1],k2[2],k2[3],k2[4],k2[5], r,gam,N,dr,with_osc,sRm,sIm,i_src,half_source);
            for(int i=0;i<N;i++){tmp[0][i]=u[i]+0.5*dt*k2[0][i];tmp[1][i]=ut[i]+0.5*dt*k2[1][i];tmp[2][i]=wR[i]+0.5*dt*k2[2][i];tmp[3][i]=wRt[i]+0.5*dt*k2[3][i];tmp[4][i]=wI[i]+0.5*dt*k2[4][i];tmp[5][i]=wIt[i]+0.5*dt*k2[5][i];}
            rhs(tmp[0],tmp[1],tmp[2],tmp[3],tmp[4],tmp[5], k3[0],k3[1],k3[2],k3[3],k3[4],k3[5], r,gam,N,dr,with_osc,sRm,sIm,i_src,half_source);
            for(int i=0;i<N;i++){tmp[0][i]=u[i]+dt*k3[0][i];tmp[1][i]=ut[i]+dt*k3[1][i];tmp[2][i]=wR[i]+dt*k3[2][i];tmp[3][i]=wRt[i]+dt*k3[3][i];tmp[4][i]=wI[i]+dt*k3[4][i];tmp[5][i]=wIt[i]+dt*k3[5][i];}
            rhs(tmp[0],tmp[1],tmp[2],tmp[3],tmp[4],tmp[5], k4[0],k4[1],k4[2],k4[3],k4[4],k4[5], r,gam,N,dr,with_osc,sR1,sI1,i_src,half_source);
            for(int i=0;i<N;i++){
                u[i]+=(dt/6.0)*(k1[0][i]+2*k2[0][i]+2*k3[0][i]+k4[0][i]); ut[i]+=(dt/6.0)*(k1[1][i]+2*k2[1][i]+2*k3[1][i]+k4[1][i]);
                wR[i]+=(dt/6.0)*(k1[2][i]+2*k2[2][i]+2*k3[2][i]+k4[2][i]); wRt[i]+=(dt/6.0)*(k1[3][i]+2*k2[3][i]+2*k3[3][i]+k4[3][i]);
                wI[i]+=(dt/6.0)*(k1[4][i]+2*k2[4][i]+2*k3[4][i]+k4[4][i]); wIt[i]+=(dt/6.0)*(k1[5][i]+2*k2[5][i]+2*k3[5][i]+k4[5][i]);
            }
            if (s >= s_dem && s % 4 == 0) {
                double win = 0.5*(1.0 - cos(2.0*M_PI*(t1-T_dem)/(T_tot-T_dem)));
                double c = cos(w_in*t1), sn = m_sign*sin(w_in*t1); /* multiply by e^{+i*m_sign*w_in*t} */
                for (int i = i1; i <= i2; i++) {
                    mr[i] += win*(wR[i]*c - wI[i]*sn);
                    mi[i] += win*(wI[i]*c + wR[i]*sn);
                }
                if (partner > 1) {
                    const double cp = cos(partner*t1), sp = -m_sign*sin(partner*t1);
                    for (int i=i1; i<=i2; ++i) {
                        pr[i] += win*(wR[i]*cp - wI[i]*sp);
                        pi[i] += win*(wI[i]*cp + wR[i]*sp);
                    }
                }
                wsum += win;
                double wRr=(wR[i_flx+1]-wR[i_flx-1])/(2*dr), wIr=(wI[i_flx+1]-wI[i_flx-1])/(2*dr);
                psum += (wR[i_flx]*wIr - wI[i_flx]*wRr); np++;
            }
        }
        for (int i = i1; i <= i2; i++) {
            mr[i]/=wsum; mi[i]/=wsum; pr[i]/=wsum; pi[i]/=wsum;
        }
        for (int legacy = 0; legacy <= 1; ++legacy) {
            double plus, minus;
            fit_l2(r, i1, i2, k_w, mr, mi, legacy, &plus, &minus);
            amp[legacy][with_osc] = m_sign < 0 ? minus/plus : plus/minus;
            if (partner > 1) {
                const double incoming = m_sign < 0 ? plus : minus;
                const double kp = sqrt(partner*partner - 1);
                double partner_plus, partner_minus;
                fit_l2(r,i1,i2,kp,pr,pi,legacy,&partner_plus,&partner_minus);
                const double outgoing = m_sign < 0 ? partner_plus : partner_minus;
                conversion[legacy][with_osc] = (kp/k_w)*pow(outgoing/incoming,2);
            }
        }
        for (int i = 0; i <= i_flx; i++)
            bulk[with_osc] += (wI[i]*wRt[i] - wR[i]*wIt[i])*dr;
        if (with_osc) flux = psum/np;
    }
    if (partner > 1) {
        printf("%s,%d,%.3f,%.3f,%.0f,%.0f,%.9f,%.9g,%.9g,%.9g\n",
               tag,2*m_sign,w_in,partner,T_dem,T_tot,amp[0][1]/amp[0][0],
               conversion[0][1],conversion[1][1],conversion[0][0]);
    } else printf("%s,%d,%.3f,%.0f,%.0f,%.9f,%.9f,%.9f,%.9f,%.7f,%.7f,%.7f\n",
           tag,2*m_sign,w_in,T_dem,T_tot,amp[0][1]/amp[0][0],amp[1][1]/amp[1][0],
           amp[0][0],amp[0][1],flux,bulk[0],bulk[1]);
    fflush(stdout);
    free(r);free(gam);free(u0);free(ut0);free(u);free(ut);free(wR);free(wRt);free(wI);free(wIt);free(mr);free(mi);
    free(pr); free(pi);
    for(int j=0;j<6;j++){free(k1[j]);free(k2[j]);free(k3[j]);free(k4[j]);free(tmp[j]);}
}

static void probe_one(const char *seed, const char *tag, double w, int m,
                      double dr, double extent, double absorber, double end, int half_source) {
    measure(seed,tag,w,m,dr,extent,absorber,end,half_source,0);
}

static void reciprocal_pair(const char *seed, const char *tag, double low,
                            double dr, double extent, double absorber, double end) {
    int half_source = (int)llround(1.25/dr);
    measure(seed,tag,1.547,-1,dr,extent,absorber,end,half_source,low);
    measure(seed,tag,low,1,dr,extent,absorber,end,half_source,1.547);
}

int main(int argc, char **argv) {
    if (argc == 3 && strcmp(argv[2],"--partners") == 0) {
        puts("grid,m,drive,partner,start,end,elastic_amplitude,converted_action_flux,legacy_action_flux,vacuum_action_flux");
        reciprocal_pair(argv[1],"base",1.049,.05,56,36,1200);
        reciprocal_pair(argv[1],"base",1.047,.05,56,36,1200);
        reciprocal_pair(argv[1],"base",1.051,.05,56,36,1200);
        reciprocal_pair(argv[1],"wide",1.049,.05,80,54,1200);
        reciprocal_pair(argv[1],"fine",1.049,.025,56,36,1200);
        reciprocal_pair(argv[1],"wide",1.047,.05,80,54,1200);
        reciprocal_pair(argv[1],"fine",1.047,.025,56,36,1200);
        reciprocal_pair(argv[1],"base",1.049,.05,56,36,2400);
        reciprocal_pair(argv[1],"base",1.049,.05,56,36,4800);
        measure(argv[1],"off",1.547,-1,.05,56,36,1200,25,1.965);
        measure(argv[1],"mirror",1.547,1,.05,56,36,1200,25,1.049);
        return 0;
    }
    if (argc != 2) {
        fprintf(stderr, "Usage: %s radial_profile.dat > paired.csv\n", argv[0]);
        return 1;
    }
    puts("grid,m,frequency,window_start,window_end,exact_fit,original_fit,vacuum_S,driven_S,flux,L_vacuum,L_driven");
    for (int sign = -1; sign <= 1; sign += 2) {
        probe_one(argv[1], "base", 1.547, sign, .05, 56, 36, 1200, 25);
        probe_one(argv[1], "base", 1.965, sign, .05, 56, 36, 1200, 25);
        probe_one(argv[1], "wide", 1.547, sign, .05, 80, 54, 1200, 25);
        probe_one(argv[1], "fine", 1.547, sign, .025, 56, 36, 1200, 25);
        probe_one(argv[1], "fine_equal_source", 1.547, sign, .025, 56, 36, 1200, 50);
        probe_one(argv[1], "base", 1.547, sign, .05, 56, 36, 2400, 25);
        probe_one(argv[1], "base", 1.547, sign, .05, 56, 36, 4800, 25);
    }
    return 0;
}
