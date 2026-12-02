#include <math.h>
#include <stdint.h>
#include <stddef.h>

// Interpolate the synchronized midpoint field and its radial and azimuthal
// derivatives with the same tensor-product cubic Lagrange polynomial.
void surfaces(const double *a, const double *b, const int32_t *base,
              const int32_t *offset, const double *weights, int points,
              double *result) {
    for (int s = 0; s < points; ++s) {
        double f = 0, fr = 0, fphi = 0;
        const double *w = weights + (size_t)s * 64 * 3;
        for (int v = 0; v < 64; ++v) {
            int j = base[s] + offset[v];
            double mid = 0.5 * (a[j] + b[j]);
            f += w[3*v] * mid;
            fr += w[3*v+1] * mid;
            fphi += w[3*v+2] * mid;
        }
        result[3*s] = f;
        result[3*s+1] = fr;
        result[3*s+2] = fphi;
    }
}

// Fractional cut-cell weights are constructed independently from the shell mesh.
// Integrate around the simulation origin on full spheres, without recentering.
void interior(const double *a, const double *b, const int32_t *index,
              const double *cell, int count, int n, double dx, double dt,
              double *out) {
    double l15=0, l22=0, e15=0, e22=0, qc=0, qs=0, qt=0;
    const double scale = 0.25 / dx;
    const int slab = n*n;
    for (int i = 0; i < count; ++i) {
        int j = index[i];
        const double *w = cell + 4*(size_t)i;
        double x = w[0], y = w[1];
        double fx = scale*((a[j+1]-a[j-1]) + (b[j+1]-b[j-1]));
        double fy = scale*((a[j+n]-a[j-n]) + (b[j+n]-b[j-n]));
        double fz = scale*((a[j+slab]-a[j-slab]) + (b[j+slab]-b[j-slab]));
        double p = (a[j]-b[j])/dt;
        double f = 0.5*(a[j]+b[j]);
        double l = -p*(x*fy-y*fx);
        double e = 0.5*(p*p+fx*fx+fy*fy+fz*fz) + f*f/(sqrt(1.0+f*f)+1.0);
        l15 += w[2]*l; l22 += w[3]*l;
        e15 += w[2]*e; e22 += w[3]*e;
        qc += w[2]*e*(x*x-y*y);
        qs += w[2]*e*2*x*y;
        qt += w[2]*e*(x*x+y*y);
    }
    out[0]=l15; out[1]=l22; out[2]=e15; out[3]=e22;
    out[4]=qc; out[5]=qs; out[6]=qt;
}
