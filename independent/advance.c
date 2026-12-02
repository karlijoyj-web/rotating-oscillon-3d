#include <math.h>
#include <stddef.h>

// Independently discretized monodromy equation. The boundary cells stay zero.
// Both arrays return to their original roles after an even number of updates.
void advance(double *now, double *before, const double *retention, int n,
             int steps, double dx, double dt, int threads) {
    const size_t slab = (size_t)n * n;
    const double inverse_dx2 = 1.0 / (dx * dx);
    const double half_dt2 = 0.5 * dt * dt;
    #pragma omp parallel num_threads(threads)
    {
        double *current = now;
        double *previous = before;
        for (int step = 0; step < steps; ++step) {
            #pragma omp for schedule(static)
            for (int k = 1; k < n - 1; ++k) {
                for (int j = 1; j < n - 1; ++j) {
                    size_t row = (size_t)k * slab + (size_t)j * n;
                    for (int i = 1; i < n - 1; ++i) {
                        size_t h = row + i;
                        double f = current[h];
                        double lap = (current[h-1] + current[h+1]
                                    + current[h-n] + current[h+n]
                                    + current[h-slab] + current[h+slab] - 6.0*f) * inverse_dx2;
                        double acceleration = lap - f / sqrt(1.0 + f*f);
                        double keep = retention[h];
                        previous[h] = f + keep * (f - previous[h])
                                        + half_dt2 * (1.0 + keep) * acceleration;
                    }
                }
            }
            double *other = previous;
            previous = current;
            current = other;
        }
    }
}
