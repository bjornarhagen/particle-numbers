// Follow face-connected regions as the power cutoff falls. No periodic edges.
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

extern "C" void bridge(int n, const double *p, double h, double *out) {
    const int plane = n*n, size = plane*n;
    const int main = int(std::max_element(p, p+size)-p);
    const auto older = [&](int a, int b) {
        return p[a] > p[b] || (p[a] == p[b] && a < b);
    };
    std::vector<int> parent(size, -1), order(size);
    std::iota(order.begin(), order.end(), 0);
    auto root = [&](int i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    };

    int regions = 0, second = -1;
    double saddle = 0, bottleneck = -1, prominence = 0;
    auto activate = [&](int i) {
        parent[i] = i;
        ++regions;
        auto join = [&](int j) {
            if (parent[j] == -1) return;
            int a = root(i), b = root(j);
            if (a == b) return;
            if (older(b, a)) std::swap(a, b);
            parent[b] = a;
            --regions;
            // b first joins an older region at the newly added cell's level.
            const double drop = p[b]-p[i];
            if (drop > prominence ||
                (drop == prominence && second >= 0 && older(b, second))) {
                second = b;
                saddle = p[i];
                prominence = drop;
                bottleneck = -1;
            }
            // The first connection to the global peak maximizes the minimum
            // power along a path. This can occur after a peak's first merge.
            if (a == main && second >= 0 && bottleneck < 0 && root(second) == main)
                bottleneck = p[i];
        };
        const int x = i/plane, y = (i/n)%n, z = i%n;
        if (x > 0) join(i-plane);
        if (x+1 < n) join(i+plane);
        if (y > 0) join(i-n);
        if (y+1 < n) join(i+n);
        if (z > 0) join(i-1);
        if (z+1 < n) join(i+1);
    };

    // Sort only the next band. Include the entire plateau at each cutoff.
    int begin = 0, oldest = 1, count = 3;
    for (double fraction : {.75, .50, .25, .10, .05, .025, .01, .0025, 0.}) {
        const double level = fraction*p[main];
        auto end = std::partition(order.begin()+begin, order.end(),
                                  [&](int i) { return p[i] >= level; });
        std::sort(order.begin()+begin, end, older);
        while (order.begin()+begin != end) activate(order[begin++]);
        if (count >= 0) out[count--] = regions;

        // Unseen peaks and surviving secondary peaks both need upper bounds.
        // An already bright peak can still join the main one at a faint level.
        if (count < 0 && level <= prominence && bottleneck >= 0) {
            while (oldest < begin && parent[order[oldest]] != order[oldest]) ++oldest;
            if (oldest == begin || p[order[oldest]] < prominence) break;
        }
    }
    std::fill(out+4, out+9, 0.);
    if (second < 0) return;
    out[4] = p[second]/p[main];
    out[5] = saddle/p[main];
    out[6] = bottleneck/p[main];
    out[7] = prominence/p[main];
    const double dx = second/plane-main/plane;
    const double dy = (second/n)%n-(main/n)%n;
    const double dz = second%n-main%n;
    out[8] = h*std::sqrt(dx*dx+dy*dy+dz*dz);
}
