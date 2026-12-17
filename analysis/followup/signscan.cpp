// Exact bounding scan for the conditional block-sign test. Double precision.
// Input grids are taken from the published ranking statistic. No fold.cpp calls here.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <vector>
using namespace std;
constexpr int MAXG = 36;
using Vec = array<double, MAXG>;
struct Point {
    double t, w, wf;
    int group;
};
struct Bin {
    Vec v;
    double weight;
};
extern "C" int scan(int n, const double *t, const double *w, const double *v, const int *g, int nf,
                    const double *freq, const int *nb, const int *lengths, int offset,
                    double threshold, const char *outname, double *observed, double *inverted,
                    double *bound, int64_t *checked) {
    vector<Point> p(n);
    double sw = 0;
    Vec tot{};
    for (int i = 0; i < n; i++) {
        if (g[i] >= MAXG || g[i] < 0)
            return -1;
        sw += w[i];
        tot[g[i]] += w[i] * v[i];
        p[i] = {t[i] - t[0], w[i], w[i] * v[i], g[i]};
    }
    int sz = *max_element(nb, nb + nf) * 2 + 3;
    vector<Bin> h(sz);
    ofstream out(outname);
    out << setprecision(17);
    if (!out)
        return -2;
    // For each frequency, fold weighted flux into phase bins by observing block.
    for (int k = 0; k < nf; k++) {
        int b = nb[k], mx = lengths[5 * k + 4];
        const double a = freq[k] * b;
        fill(h.begin(), h.begin() + b, Bin{});
        double hi = b, prev = 0;
        for (const auto &x : p) {
            double u = x.t * a;
            if (u >= hi) {
                prev = hi;
                hi += b;
                if (u >= hi) {
                    prev = floor(u / b) * b;
                    hi = prev + b;
                }
            }
            int q = int(u - prev);
            if (q < 0 || q >= b)
                return -3;
            h[q].v[x.group] += x.wf;
            h[q].weight += x.w;
        }
        // Wrap the phase series and convert it to exclusive prefix sums.
        copy_n(h.begin(), mx, h.begin() + b);
        Bin acc{};
        for (int i = 0; i < b + mx; i++) {
            Bin tmp = h[i];
            h[i] = acc;
            for (int j = 0; j < MAXG; j++)
                acc.v[j] += tmp.v[j];
            acc.weight += tmp.weight;
        }
        double best = 0, neg = 0, upper = 0;
        int64_t tested = 0;
        for (int d = 0; d < 5; d++) {
            int width = lengths[5 * k + d];
            if (width < 1 || (d > 0 && width == lengths[5 * k + d - 1]))
                continue;
            double minwt = .23 * sw * width / b;
            for (int i = 0; i < b; i++) {
                const Bin &a0 = h[i];
                const Bin &a1 = h[i + width];
                double W = a1.weight - a0.weight;
                if (W <= minwt || W >= sw)
                    continue;
                ++tested;
                double f = W / sw, den = sqrt(W * (1 - f)), sigma = 0, mag = 0;
                // Recentering after sign changes gives each block a term
                // (W / sw) * block_total - in_box_total.
                Vec c;
                for (int j = 0; j < MAXG; j++) {
                    double z = f * tot[j] - (a1.v[j] - a0.v[j]);
                    c[j] = z;
                    sigma += z;
                    mag += abs(z);
                }
                best = max(best, sigma / den);
                neg = max(neg, -sigma / den);
                upper = max(upper, mag / den);
                // For any assignment of signs, even grouped signs, dot(c,sign)<=sum(|c|).
                if (mag >= threshold * den) {
                    out << k + offset << ',' << i << ',' << width << ',' << b << ',' << sigma / den
                        << ',' << mag / den;
                    for (double z : c)
                        out << ',' << z / den;
                    out << '\n';
                }
            }
        }
        observed[k] = best;
        inverted[k] = neg;
        bound[k] = upper;
        checked[k] = tested;
    }
    return 0;
}
