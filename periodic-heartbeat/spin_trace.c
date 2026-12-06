/* Independent fourth-order integration of two real quadrupole amplitudes.
   All arrays come from the driver. No files or external libraries are needed. */
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

static double odd_value(const double *q, int j, int n) {
    if (j == -1 || j == n) return 0.0;
    if (j < -1) return -q[-j - 2];
    if (j > n) return -q[2*n - j];
    return q[j];
}

/* Layout: A, pA, B, pB. V includes the centrifugal term. */
static void rhs(const double *y, double *out, const double *v, const double *gamma,
                int n, double inv) {
    for (int lane = 0; lane < 2; lane++) {
        const double *q = y + 2*lane*n, *p = q + n;
        double *dq = out + 2*lane*n, *dp = dq + n;
        for (int i = 0; i < n; i++) {
            double lap = (-odd_value(q,i-2,n) + 16*odd_value(q,i-1,n) - 30*q[i]
                          + 16*odd_value(q,i+1,n) - odd_value(q,i+2,n))*inv;
            dq[i] = p[i];
            dp[i] = lap - v[i]*q[i] - gamma[i]*p[i];
        }
    }
}

static double wedge(const double *a, const double *b, int i, int j) {
    return a[i]*b[j] - b[i]*a[j];
}

static double face(const double *a, const double *b, int left, double h) {
    return (16*wedge(a,b,left,left+1) - wedge(a,b,left-1,left+1)
            - wedge(a,b,left,left+2))/(12*h);
}

static void observe(const double *y, int n, int j, double h, double *spin,
                    double *flux, double *point, double *deformation) {
    const double *a=y, *pa=y+n, *b=y+2*n, *pb=y+3*n;
    double l=0, q2=0;
    for (int i=0; i<=j; i++) {
        double w = i==j ? 0.5 : 1.0;
        l += w*(b[i]*pa[i] - a[i]*pb[i]);
        q2 += w*(a[i]*a[i] + b[i]*b[i]);
    }
    *spin=h*l;
    *deformation=h*q2;
    *flux=0.5*(face(a,b,j-1,h)+face(a,b,j,h));
    double da=(a[j-2]-8*a[j-1]+8*a[j+1]-a[j+2])/(12*h);
    double db=(b[j-2]-8*b[j-1]+8*b[j+1]-b[j+2])/(12*h);
    *point=a[j]*db-b[j]*da;
}

/* potential contains the beginning and midpoint of every step in T/2. */
int trace(int n, int steps, int beats, double h, double dt, const double *potential,
          const double *gamma, const double *initial, double *rows) {
    int len=4*n, count=2*steps;
    size_t bytes=(size_t)len*sizeof(double);
    double *base=calloc((size_t)len*6,sizeof(double));
    if (!base) return 1;
    double *y=base, *tmp=y+len, *k1=tmp+len, *k2=k1+len, *k3=k2+len, *k4=k3+len;
    memcpy(y,initial,bytes);
    double inv=1/(12*h*h), sums[2][2]={{0}}, prev[2][2]={{0}};
    int at[2]={(int)llround(15/h)-1,(int)llround(22/h)-1};
    for (int s=0; s<=beats*count; s++) {
        for (int j=0; j<2; j++) {
            double spin,flux,point,deformation;
            observe(y,n,at[j],h,&spin,&flux,&point,&deformation);
            if (s) {
                sums[j][0]+=0.5*dt*(prev[j][0]+flux);
                sums[j][1]+=0.5*dt*(prev[j][1]+point);
            }
            prev[j][0]=flux;
            prev[j][1]=point;
            if (s%count==0) {
                double *row=rows+8*(s/count)+4*j;
                row[0]=spin; row[1]=sums[j][0]; row[2]=sums[j][1]; row[3]=deformation;
            }
        }
        if (s==beats*count) break;
        int i=(s%steps)*2;
        const double *v0=potential+(size_t)i*n, *vm=v0+n;
        const double *v1=potential+(size_t)((i+2)%count)*n;
        rhs(y,k1,v0,gamma,n,inv);
        for (int j=0; j<len; j++) tmp[j]=y[j]+0.5*dt*k1[j];
        rhs(tmp,k2,vm,gamma,n,inv);
        for (int j=0; j<len; j++) tmp[j]=y[j]+0.5*dt*k2[j];
        rhs(tmp,k3,vm,gamma,n,inv);
        for (int j=0; j<len; j++) tmp[j]=y[j]+dt*k3[j];
        rhs(tmp,k4,v1,gamma,n,inv);
        for (int j=0; j<len; j++) y[j]+=dt*(k1[j]+2*k2[j]+2*k3[j]+k4[j])/6;
    }
    free(base);
    return 0;
}
