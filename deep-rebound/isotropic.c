#include <math.h>
#include <stddef.h>

// Second-order 19-point Laplacian on a cubic grid. Its leading error is
// dx^2 * Δ²/12. The timestep and pinned boundary match advance.c.
void advance_isotropic(double *now, double *before, const double *retention,
                       int n, int steps, double dx, double dt, int threads) {
    const size_t slab=(size_t)n*n;
    const double scale=1.0/(6*dx*dx), half_dt2=0.5*dt*dt;
    #pragma omp parallel num_threads(threads)
    {
        double *cur=now, *old=before;
        for (int step=0; step<steps; ++step) {
            #pragma omp for schedule(static)
            for (int k=1; k<n-1; ++k) {
                for (int j=1; j<n-1; ++j) {
                    size_t row=k*slab+(size_t)j*n;
                    for (int i=1; i<n-1; ++i) {
                        size_t h=row+i;
                        double f=cur[h];
                        double faces=cur[h-1]+cur[h+1]+cur[h-n]+cur[h+n]
                                     +cur[h-slab]+cur[h+slab];
                        double edges=cur[h-n-1]+cur[h-n+1]+cur[h+n-1]+cur[h+n+1]
                                    +cur[h-slab-1]+cur[h-slab+1]+cur[h+slab-1]+cur[h+slab+1]
                                    +cur[h-slab-n]+cur[h-slab+n]+cur[h+slab-n]+cur[h+slab+n];
                        double acc=(2*faces+edges-24*f)*scale-f/sqrt(1+f*f);
                        double keep=retention[h];
                        old[h]=f+keep*(f-old[h])+half_dt2*(1+keep)*acc;
                    }
                }
            }
            double *swap=cur; cur=old; old=swap;
        }
    }
}
