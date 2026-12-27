// Reuse the exact update and both ledgers of experiment 57.
#include "axial.cpp"

// Split the midplane gradient bond equally between the two half energies.
// Multiply the jump at n by one quarter of the sum of increments from n-1
// to n+1 on its endpoints. Positive flux increases the right half energy.
static double boundary(const double *cur, const double *neighbor,
                       int nr, int nz, double h) {
    double sum = 0.;
    for (int m=0; m<3; ++m) {
        for (int i=0; i<nr; ++i) {
            const int j = (m*nr+i)*nz+nz/2;
            sum += (i+.5)*(cur[j-1]-cur[j])*(neighbor[j-1]+neighbor[j]);
        }
    }
    return .25*6.283185307179586*h*sum;
}

extern "C" void flux(int nr, int nz, double h, double dt, int steps, double *cur,
                     double *old, const double *gamma, double *out) {
    if (!steps) {
        run<true>(nr, nz, h, dt, 0, cur, old, gamma, out);
        return;
    }
    for (int n=0; n<steps; ++n) {
        const double prev = boundary(cur, old, nr, nz, h);
        run<false>(nr, nz, h, dt, 1, cur, old, gamma, out);
        out[5] += boundary(cur, old, nr, nz, h)-prev;
        std::swap(cur, old);
    }
}
