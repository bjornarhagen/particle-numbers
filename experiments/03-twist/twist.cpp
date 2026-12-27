// A material wave with fixed reference mass, coupled to a single length.
// No winding counter or target radius appears in the evolution.
#include <cmath>
#include <vector>
#include <algorithm>

template<int dim>
int evolve(int n, double length, double tension, double dt,
                         int steps, int stride, const double* start,
                         const double* velocity, double* results,
                         double* final_field, double penalty) {
    const double reference = length, damping = .4, mobility = .5;
    const double a = damping * dt * .5;
    std::vector<double> u(start, start + dim*n), previous(dim*n), rhs(dim*n);
    int row = 0;
    for (int step = 0; step <= steps; ++step) {
        double grad = 0, potential = 0;
        const double lap = n * double(n) / (length * reference);
        for (int i = 0; i < n; i++) {
            const int j = i+1 == n ? 0 : i+1, k = i == 0 ? n-1 : i-1;
            const double z = dim == 3 ? u[i+2*n] : 0.;
            const double diff = 1 - u[i]*u[i] - u[i+n]*u[i+n] - z*z;
            potential += diff*diff + 2*penalty*z*z;
            for (int c = 0; c < dim*n; c += n) {
                const double right = u[j+c] - u[i+c];
                grad += right*right;
                rhs[i+c] = lap * (right + u[k+c] - u[i+c])
                         + (length / reference) * (diff - (c==2*n ? penalty : 0.)) * u[i+c];
            }
        }
        grad *= .5 * n / (length * length);
        potential *= .25 / n;
        const double pressure = grad - potential - tension;
        if (!std::isfinite(pressure) || !std::isfinite(length)) return -1;
        const bool stop = length <= 2.0 || step == steps;
        if (step % stride == 0 || stop) {
            double kinetic = 0, min_sq = 1e100, max_angle = 0, winding = 0;
            for (int i = 0; i < n; i++) {
                const int j = i+1 == n ? 0 : i+1;
                double angle = std::atan2(u[i]*u[j+n] - u[i+n]*u[j],
                                          u[i]*u[j] + u[i+n]*u[j+n]);
                winding += angle;
                max_angle = std::max(max_angle, std::abs(angle));
                min_sq = std::min(min_sq, u[i]*u[i]+u[i+n]*u[i+n]);
            }
            for (int i = 0; i < dim*n; i++) {
                double speed = step ? ((u[i]-previous[i])/dt + .5*dt*rhs[i])/(1+a)
                                    : velocity[i];
                kinetic += speed*speed;
            }
            kinetic *= .5 * reference / n;
            double *p = results + 8 * row++;
            p[0] = step * dt;
            p[1] = length;
            p[2] = winding / (2*std::acos(-1.));
            p[3] = std::sqrt(min_sq);
            p[4] = max_angle;
            p[5] = pressure;
            p[6] = kinetic;
            p[7] = length * (tension + grad + potential) + kinetic;
        }
        if (stop) break;
        if (step == 0) {
            for (int i = 0; i < dim*n; ++i)
                previous[i] = u[i] + dt*(1-a)*velocity[i] + .5*dt*dt*rhs[i];
        } else {
            for (int i = 0; i < dim*n; ++i)
                previous[i] = (2*u[i] - (1-a)*previous[i] + dt*dt*rhs[i])/(1+a);
        }
        u.swap(previous);
        length *= std::exp(dt * mobility * pressure);
    }
    std::copy(u.begin(),u.end(),final_field);
    return row;
}

extern "C" int evolution(int n, double length, double tension, double dt,
                         int steps, int stride, const double* start,
                         const double* velocity, double* results,
                         double* final_field, int dim, double penalty) {
    auto solve = dim == 2 ? evolve<2> : evolve<3>;
    return solve(n,length,tension,dt,steps,stride,start,velocity,results,final_field,penalty);
}
