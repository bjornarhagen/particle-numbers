// 378. Numerical screening only. A low computed energy is not a certificate.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

using C = std::complex<double>;
using Field = std::vector<C>;
const double pi = std::acos(-1.0);

double pulse_integral(double y) {
    if (y <= 0) return 0;
    if (y >= 1) return .5;
    double z = 2*std::min(y, 1-y);
    double partial = .5*z*z*z*z*(2.5-3*z+z*z);
    return y <= .5 ? partial : .5-partial;
}

// The two negative codes denote the one- and two-slot 351 controls.
std::vector<double> primitive(const std::string& word, int code, int q) {
    const int n = 72*q;
    const double H = pi/9;
    std::vector<double> P(6*n);
    double prefix = 0;
    assert(word.size() == 72);
    for (int j=0; j<72; ++j) {
        int bit = word[j]-'0';
        assert(bit == 0 || bit == 1);
        for (int i=0; i<2*q; ++i) {
            double y = double(i)/(2*q);
            double amount;
            if (code > 0) {
                amount = code*(4*bit*pulse_integral(2*y-.5)-y);
            } else {
                int slots = -code;
                int slot = int(slots*y);
                double area = (.5*slot+pulse_integral(slots*y-slot))/slots;
                amount = 27*bit*area-3*y;
            }
            int k = 2*q*j+i;
            P[k] = P[k+2*n] = P[k+4*n] = H*(prefix+amount);
        }
        prefix += code > 0 ? code*(2*bit-1) : 13.5*bit-3;
    }
    assert(prefix == 0);
    return P;
}

struct Final {
    Field left, wave, right;
    void keep(int tick, int end, const Field& u) {
        if (tick == end-2) left = u;
        if (tick == end) wave = u;
        if (tick == end+2) right = u;
    }
};

Final characteristic(const std::vector<double>& P, int q) {
    const int n = 72*q, end = 126*q;
    const double delta = pi/(18*q), rho = std::exp(-delta/4);
    const double a = 1+rho*rho, c = delta*delta*rho;
    Field even(n, 1), odd(n);
    for (int j=0; j<n; ++j)
        odd[j] = C(1, .5*rho*(P[2*j+2]-P[2*j]));
    Final result;
    for (int tick=2; tick<=end+2; tick+=2) {
        for (int j=0; j<n; ++j) {
            C m = .5*(odd[j]+odd[j ? j-1 : n-1]);
            even[j] = a*m-rho*rho*even[j]+c*(1-std::norm(m))*m;
        }
        result.keep(tick, end, even);
        if (tick == end+2) break;
        for (int j=0; j<n; ++j) {
            C m = .5*(even[j]+even[j+1 < n ? j+1 : 0]);
            odd[j] = a*m-rho*rho*odd[j]+c*(1-std::norm(m))*m;
        }
    }
    return result;
}

Final remainder_wave(const std::vector<double>& P, int q) {
    const int n = 72*q, end = 126*q;
    const double delta = pi/(18*q), g = delta/4;
    Field old(n), now(n), u(n);
    Final result;
    assert(end+2 < 2*n);
    for (int tick=0; tick<=end+2; ++tick) {
        double decay = .5*std::exp(-tick*g);
        for (int j=0; j<n; ++j) {
            int k = 2*n+2*j;
            C z(0, decay*(P[k+tick]-P[k-tick]));
            u[j] = 1.+z+now[j];
            if (tick == end+2) continue;
            C force = (1-std::norm(u[j]))*u[j]+z/16.;
            C lap = now[j ? j-1 : n-1]-2.*now[j]+now[j+1 < n ? j+1 : 0];
            old[j] = (2.*now[j]-(1-g)*old[j]+.25*lap+delta*delta*force)/(1+g);
        }
        result.keep(tick, end, u);
        old.swap(now);
    }
    return result;
}

void summarize(const Final& result, const Field& reference) {
    const int n = int(result.wave.size());
    assert(n && int(result.left.size()) == n && int(result.right.size()) == n);
    assert(reference.size() % n == 0);
    const double h = 8*pi/n;
    double radius = 1e100, energy = 0, distance = 0;
    int winding = 0;
    for (int j=0; j<n; ++j) {
        C x = result.wave[j], y = result.wave[(j+1)%n], d = y-x;
        double det = x.real()*y.imag()-y.real()*x.imag();
        if (x.imag() <= 0 && y.imag() > 0 && det > 0) ++winding;
        if (y.imag() <= 0 && x.imag() > 0 && det < 0) --winding;
        double len2 = std::norm(d);
        double t = len2 ? std::clamp(-std::real(std::conj(x)*d)/len2, 0., 1.) : 0;
        radius = std::min(radius, std::abs(x+t*d));
        C v = (result.right[j]-result.left[j])/(2*h);
        double potential = 1-std::norm(x);
        energy += .5*(std::norm(v)+len2/(h*h))+.25*potential*potential;
        if (!reference.empty())
            distance = std::max(distance, std::abs(x-reference[j*(reference.size()/n)]));
    }
    assert(std::isfinite(energy) && std::isfinite(radius) && radius > 1e-6);
    assert(std::isfinite(distance));
    std::cout << winding << ' ' << radius << ' ' << h*energy << ' ' << distance << '\n';
}

int main(int argc, char** argv) {
    assert(argc == 2);
    std::string phase = argv[1], word;
    assert(phase == "screen" || phase == "refine");
    std::cout << std::setprecision(17);
    int code;
    while (std::cin >> code >> word) {
        assert((3 <= code && code <= 6) || code == -1 || code == -2);
        if (phase == "screen") {
            for (int q : {8, 16})
                summarize(characteristic(primitive(word, code, q), q), {});
        } else {
            auto p32 = primitive(word, code, 32);
            auto p64 = primitive(word, code, 64);
            Final reference = characteristic(p64, 64);
            summarize(characteristic(p32, 32), reference.wave);
            summarize(reference, reference.wave);
            summarize(remainder_wave(p32, 32), reference.wave);
            summarize(remainder_wave(p64, 64), reference.wave);
        }
    }
    std::cout.flush();
    return std::cin.eof() && std::cout.good() ? 0 : 1;
}
