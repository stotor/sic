// fields.cu - the vertex push, the Yee field update and the diagnostics.
#include "sic.hpp"
#include <thrust/copy.h>
#include <thrust/functional.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/transform.h>
#include <thrust/transform_reduce.h>
#include <algorithm>
#include <random>
#include <vector>

namespace sic {
namespace {
template<int D, int N>
__global__ void k_push(Vertex<D>* vertices, int count, Grid g, FieldPtr fields, Real qm, int* status) {
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= count) return;
    Vertex<D> v = vertices[k];
    if (!push<D, N>(v, g, fields, qm)) atomicOr(status, BAD_VALUE);
    vertices[k] = v;
}
// Yee grid: rho on the nodes, J_d and E_d half a cell along d, B_d half a cell along the other two axes. E and B at
// integer times: B -= dt/2 curl E; E += dt (curl B - J); B -= dt/2 curl E. Derivatives along inactive axes vanish.
struct Node {
    int i[3], up[3], down[3];  // grid indices along each axis; the neighbouring nodes (inactive axes: itself)
    __device__ Node(const Grid& g, int k) {
        i[0] = k % g.n[0];
        i[1] = k / g.n[0] % g.n[1];
        i[2] = k / (g.n[0] * g.n[1]);
        for (int d = 0, stride = 1; d < 3; stride *= g.n[d], ++d) {
            up[d] = i[d] + 1 == g.n[d] ? k - i[d] * stride : k + stride;
            down[d] = i[d] == 0 ? k + (g.n[d] - 1) * stride : k - stride;
        }
    }
};
struct FieldRW { Real *e[3], *b[3]; };
struct Steady { const Real* b[3]; };  // a field held by a steady current (a star's; null: none)
__global__ void k_magnetic(FieldRW f, Grid g) {
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= g.cells()) return;
    const Node n(g, k);
    const Real h = g.dt / 2;
    auto dE = [&](int c, int d) { return f.e[c][n.up[d]] - f.e[c][k]; };
    f.b[0][k] -= h * (dE(2, 1) - dE(1, 2));
    f.b[1][k] -= h * (dE(0, 2) - dE(2, 0));
    f.b[2][k] -= h * (dE(1, 0) - dE(0, 1));
}
// Also applies the conducting walls: zero tangential E on node 0 (normal B there then keeps its initial value: its
// curl E is made of tangential E on the wall). The curl of a steady field is balanced by the current that holds it.
__global__ void k_electric(FieldRW f, Steady s, Grid g, double* jx, double* jy, double* jz) {
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= g.cells()) return;
    const Node n(g, k);
    auto dB = [&](int c, int d) {
        return f.b[c][k] - f.b[c][n.down[d]] - (s.b[c] ? s.b[c][k] - s.b[c][n.down[d]] : Real(0));
    };
    double* j[3] = {jx, jy, jz};
    const Real curl[3] = {dB(2, 1) - dB(1, 2), dB(0, 2) - dB(2, 0), dB(1, 0) - dB(0, 1)};
    for (int c = 0; c < 3; ++c) f.e[c][k] += g.dt * (curl[c] - Real(j[c][k]));
    for (int d = 0; d < 3; ++d)
        if (g.wall[d] && n.i[d] == 0)
            for (int c = 0; c < 3; ++c)
                if (c != d) f.e[c][k] = 0;
}
// The quake, after E's step. In the star E = -v x B: the ground moves along the radius (v: a Gaussian patch around +x,
// up and down once, a sine in time) through the dipole field; `swing` = v B at the patch's centre now. In the layer at
// the box's faces E and what B differs from the star's own field fade: waves leave instead of coming back.
__global__ void k_quake(FieldRW f, Steady s, Grid g, Quake q, double swing) {
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= g.cells()) return;
    const Node n(g, k);
    double fade = 0;
    for (int d = 0; d < 3; ++d) {
        const double depth = 1 - fmin(double(n.i[d]), double(g.n[d] - n.i[d])) * q.cell / q.edge;
        if (depth > 0) fade += depth * depth * depth;
    }
    if (fade > 0) {
        const Real keep = Real(exp(-15 * double(g.dt) * q.cell / q.edge * fade));
        for (int c = 0; c < 3; ++c) {
            f.e[c][k] *= keep;
            f.b[c][k] = s.b[c][k] + keep * (f.b[c][k] - s.b[c][k]);
        }
        return;
    }
    for (int c = 0; c < 3; ++c) {
        double x[3], r2 = 0;  // where E_c sits, from the star's centre
        for (int d = 0; d < 3; ++d) {
            x[d] = (n.i[d] + (d == c ? .5 : 0)) * q.cell - q.center[d];
            r2 += x[d] * x[d];
        }
        const double r = fmax(sqrt(r2), 1e-9), angle = atan2(sqrt(x[1] * x[1] + x[2] * x[2]), x[0]) * 57.29577951308232;
        if (r >= q.star) continue;
        const double v = exp(-angle * angle / (2 * q.patch * q.patch)) * ease(2 * r / q.star - .8);
        const double b = fmin(pow(q.star / r, 3), 2.0);  // (the dipole along +y: r^ x B = b (z, 0, -x) / r)
        f.e[c][k] = Real(c == 1 ? 0 : swing * v * b * (c == 0 ? -x[2] : x[0]) / r);
    }
}
// div E on node k (inside units)
struct DivE {
    const Real* e[3];
    __device__ double operator()(const Node& n, int k) const {
        return double(e[0][k] - e[0][n.down[0]]) + double(e[1][k] - e[1][n.down[1]]) + double(e[2][k] - e[2][n.down[2]]);
    }
};
DivE div_e(const Fields& f) { return {{ptr(f.e[0]), ptr(f.e[1]), ptr(f.e[2])}}; }
__global__ void k_smooth(const double* from, double* to, Grid g, int axis) {
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= g.cells()) return;
    const Node n(g, k);
    to[k] = from[k] / 2 + (from[n.up[axis]] + from[n.down[axis]]) / 4;
}
// (gamma - 1) for a momentum u
__device__ inline Real excess(const Real* u) {
    const Real u2 = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
    return u2 / (sqrt(1 + u2) + 1);
}
}  // namespace

template<int D> void push_vertices(Mesh<D>& m, const Grid& g, const Fields& f, Work& w) {
    const int n = int(m.vertex.size());
    with_order<D>(g.order, [&](auto order) {
        k_push<D, decltype(order)::value><<<blocks(n), threads>>>(ptr(m.vertex), n, g, pointers(f), m.qm, ptr(w.status));
    });
    check(cudaGetLastError());
}
void advance_fields(Fields& f, const Grid& g, const Quake& q) {
    FieldRW p{{ptr(f.e[0]), ptr(f.e[1]), ptr(f.e[2])}, {ptr(f.b[0]), ptr(f.b[1]), ptr(f.b[2])}};
    const Steady s = f.b0[0].empty() ? Steady{} : Steady{{ptr(f.b0[0]), ptr(f.b0[1]), ptr(f.b0[2])}};
    k_magnetic<<<blocks(g.cells()), threads>>>(p, g);
    k_electric<<<blocks(g.cells()), threads>>>(p, s, g, ptr(f.j[0]), ptr(f.j[1]), ptr(f.j[2]));
    if (q.cell > 0) {
        f.time += g.dt * q.cell;
        const double phase = f.time < q.wave ? 2 * M_PI * f.time / q.wave : 0;
        k_quake<<<blocks(g.cells()), threads>>>(p, s, g, q, q.amp * std::sqrt(q.sigma) / q.star * q.cell * q.r * std::sin(phase));
    }
    k_magnetic<<<blocks(g.cells()), threads>>>(p, g);
    check(cudaGetLastError());
}
// The current smoothed on the grid (--smooth) still conserves charge, for the charge density smoothed the same way.
void smooth(Device<double>& a, const Grid& g, int passes, Work& w) {
    w.line.resize(a.size());
    for (int p = 0; p < passes * g.dim; ++p) {
        k_smooth<<<blocks(g.cells()), threads>>>(ptr(a), ptr(w.line), g, p % g.dim);
        a.swap(w.line);
    }
    check(cudaGetLastError());
}
Device<double> fixed_charge(const Fields& f, const Grid& grid) {
    const Grid g = grid;
    const DivE div = div_e(f);
    const double* rho = ptr(f.rho);
    Device<double> fixed(g.cells());
    auto first = thrust::make_counting_iterator(0);
    thrust::transform(first, first + g.cells(), fixed.begin(),
                      [=] __device__(int k) -> double { return rho[k] - div(Node(g, k), k); });
    return fixed;
}
// max |div E - (rho - background)|, without the wall nodes (the conductor's surface charge is not evolved) and the
// quake's star and edges.
double gauss_error(const Fields& f, const Grid& g, const Device<double>& background, const Quake& quake) {
    const Quake q = quake;
    const DivE div = div_e(f);
    const double *rho = ptr(f.rho), *bg = ptr(background);
    auto first = thrust::make_counting_iterator(0);
    return thrust::transform_reduce(first, first + g.cells(), [=] __device__(int k) -> double {
        const Node n(g, k);
        for (int d = 0; d < 3; ++d)
            if (g.wall[d] && n.i[d] == 0) return 0;
        if (q.cell > 0 && q.vacuum(n.i, g)) return 0;
        const double r = fabs(div(n, k) - (rho[k] - bg[k]));
        return isfinite(r) ? r : INFINITY;
    }, 0.0, thrust::maximum<double>());
}
double field_energy(const Fields& f, bool magnetic) {  // sum of E^2 / 2 or B^2 / 2
    const Device<Real>* F = magnetic ? f.b : f.e;
    const Real *x = ptr(F[0]), *y = ptr(F[1]), *z = ptr(F[2]);
    auto first = thrust::make_counting_iterator(0);
    return thrust::transform_reduce(first, first + int(F[0].size()), [=] __device__(int k) -> double {
        const double a[3] = {x[k], y[k], z[k]};
        return (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]) / 2;
    }, 0.0, thrust::plus<double>());
}
// Kinetic energy, sum of (gamma - 1) m, and momentum, sum of m u, in one pass (they read the same vertices). An element
// averages gamma - 1 over quadrature points of its interpolated momentum (the degree-2 rule with D + 1 points; curved
// 1D: the quadratic through the midpoint): a diagnostic, the deposit is exact. Its momentum is q / qm times its mean u,
// the mean of its corners' (curved: (u0 + u1 + 4 u_mid) / 6, the quadratic's), exact. The energy of an element in
// Real, the sums in double (in double precision, double arithmetic on a GeForce GPU is 1/64 of the float rate: in a
// single-precision run this reduction cost twice the current deposit). The momenta are the leapfrog's, at the half
// step before the positions.
// The momentum at point p of element e's rule: weight a on corner p, b on the others.
template<int D>
__device__ inline void rule_u(const Vertex<D>* v, const Element<D>& e, int mid, bool curved, int p, Real (&u)[3]) {
    const Real a = Real(rule_a(D)), b = (1 - a) / D;
    for (int c = 0; c < 3; ++c) {
        u[c] = 0;
        if (D == 1 && curved) {  // the quadratic at s = the weight of corner 1
            const Real u0 = v[e.v[0]].u[c], u1 = v[e.v[1]].u[c], um = v[mid].u[c];
            u[c] = quadratic(u0, u1, um, p == 1 ? a : b);
        } else {
            for (int k = 0; k <= D; ++k) u[c] += (k == p ? a : b) * v[e.v[k]].u[c];
        }
    }
}
struct AddKinetic {
    __host__ __device__ Kinetic operator()(Kinetic a, const Kinetic& b) const {
        a.energy += b.energy;
        for (int c = 0; c < 3; ++c) a.momentum[c] += b.momentum[c];
        return a;
    }
};
template<int D> Kinetic kinetic(const Mesh<D>& m, bool curved) {
    const Vertex<D>* v = ptr(m.vertex);
    const Element<D>* el = ptr(m.element);
    const int* mid = ptr(m.mid);
    const double qm = m.qm;
    const bool pic = m.element.empty();
    auto first = thrust::make_counting_iterator(0);
    const int count = int(pic ? m.vertex.size() : m.element.size());
    return thrust::transform_reduce(first, first + count, [=] __device__(int i) -> Kinetic {
        Kinetic k{};
        if (pic) {
            const double mass = double(v[i].q) / qm;
            k.energy = mass * double(excess(v[i].u));
            for (int c = 0; c < 3; ++c) k.momentum[c] = mass * double(v[i].u[c]);
            return k;
        }
        const double mass = double(el[i].q) / qm;
        Real sum = 0;
        for (int p = 0; p <= D; ++p) {
            Real u[3];
            rule_u(v, el[i], curved ? mid[i] : 0, curved, p, u);
            sum += excess(u);
        }
        k.energy = mass * double(sum) / (D + 1);
        for (int c = 0; c < 3; ++c) {
            double u = 0;
            if (D == 1 && curved) u = (double(v[el[i].v[0]].u[c]) + v[el[i].v[1]].u[c] + 4.0 * v[mid[i]].u[c]) / 6;
            else {
                for (int j = 0; j <= D; ++j) u += v[el[i].v[j]].u[c];
                u /= D + 1;
            }
            k.momentum[c] = mass * u;
        }
        return k;
    }, Kinetic{}, AddKinetic());
}
// The spectrum: per block a histogram in shared memory, then added to the bins.
__device__ inline int spectrum_bin(Real e) {
    const int k = e > 0 ? int(floor((log10(double(e)) - spectrum_log0) * spectrum_per_decade)) : 0;
    return k < 0 ? 0 : k >= spectrum_bins ? spectrum_bins - 1 : k;
}
template<int D>
__global__ void k_spectrum(const Vertex<D>* v, const Element<D>* el, const int* mid, int count, bool curved,
                           double scale, double* bins) {
    __shared__ double h[spectrum_bins];
    for (int k = threadIdx.x; k < spectrum_bins; k += blockDim.x) h[k] = 0;
    __syncthreads();
    for (int i = blockIdx.x * blockDim.x + threadIdx.x; i < count; i += gridDim.x * blockDim.x) {
        if (!el) { atomicAdd(h + spectrum_bin(excess(v[i].u)), double(v[i].q) * scale); continue; }  // PIC
        for (int p = 0; p <= D; ++p) {
            Real u[3];
            rule_u(v, el[i], curved ? mid[i] : 0, curved, p, u);
            atomicAdd(h + spectrum_bin(excess(u)), double(el[i].q) * scale / (D + 1));
        }
    }
    __syncthreads();
    for (int k = threadIdx.x; k < spectrum_bins; k += blockDim.x)
        if (h[k] != 0) atomicAdd(bins + k, h[k]);
}
template<int D> void spectrum(const Mesh<D>& m, bool curved, double scale, double* bins) {
    const bool pic = m.element.empty();
    const int count = int(pic ? m.vertex.size() : m.element.size());
    if (!count) return;
    k_spectrum<D><<<std::min(loop_blocks(), blocks(count)), threads>>>(ptr(m.vertex), pic ? nullptr : ptr(m.element),
                                                                       curved ? ptr(m.mid) : nullptr, count, curved,
                                                                       scale, bins);
    check(cudaGetLastError());
}

// ---- the problems' initial magnetic field ---------------------------------------------------------------------------
// Fadeev field: the discrete curl of A_z on the nodes (div B = 0 to round-off; in 3D, where y is periodic, up to the
// ~1e-6 B0 of the five-image sum at the y seam, ly >= 2 pi lambda), plus a uniform guide field B_z. 2D (P22, the
// full code's make_fadeev.py): one chain at Ly/2 between the walls, with the merger kick
// dA_z = kick B0 lam cos(x / 2 lam) cos(pi (y - Ly/2) / Ly), a field-only perturbation (its current is not carried).
// 3D (R3D, the full code's fadeev_Az): mirror chains at Ly/4 (+J_z) and 3 Ly/4 (-J_z), periodic in y.
namespace {
double ln_cosh(double z) { const double a = std::fabs(z); return a + std::log1p(std::exp(-2 * a)) - M_LN2; }
double fadeev_Az(const Options& o, double x, double y) {
    const Fadeev& p = o.fadeev;
    const double lam = p.lambda, B0 = p.b0, Ly = o.L[1], kick = p.kick * B0 * lam * std::cos(x / (2 * lam));
    if (o.g.dim == 2)
        return -B0 * lam * std::log(std::cosh((y - Ly / 2) / lam) + p.eps * std::cos(x / lam)) +
               kick * std::cos(M_PI * (y - Ly / 2) / Ly);
    // the y-only part makes B_x a double Harris profile; the x-dependent tails decay only as e^(-|y'|/lam): their
    // periodic images are summed (else B_y jumps at the y seam)
    const double y1 = Ly / 4, y2 = 3 * Ly / 4;
    auto tail = [&](double yp) { return std::log1p(p.eps * std::cos(x / lam) / std::cosh(yp / lam)); };
    double A = -B0 * lam * (ln_cosh((y - y1) / lam) - ln_cosh((y - y2) / lam)) + B0 * y;
    for (int n = -2; n <= 2; ++n) A -= B0 * lam * (tail(y - y1 - n * Ly) - tail(y - y2 - n * Ly));
    return A + kick * std::sin(2 * M_PI * y / Ly);
}
// b += the discrete curl of a (a_c half a cell along c): B_x at (i, j+1/2, k+1/2), B_y at (i+1/2, j, k+1/2), B_z at
// (i+1/2, j+1/2, k).
void add_curl(const Options& o, const std::vector<double> (&a)[3], std::vector<double> (&b)[3]) {
    const int n[3] = {o.g.n[0], o.g.n[1], o.g.n[2]};
    const double h[3] = {o.L[0] / n[0], o.L[1] / n[1], o.L[2] / n[2]};
    for (int id = 0; id < o.g.cells(); ++id) {
        const int q[3] = {id % n[0], id / n[0] % n[1], id / (n[0] * n[1])};
        int next[3];
        for (int d = 0, stride = 1; d < 3; stride *= n[d], ++d) next[d] = q[d] + 1 < n[d] ? id + stride : id - q[d] * stride;
        b[0][id] += (a[2][next[1]] - a[2][id]) / h[1] - (a[1][next[2]] - a[1][id]) / h[2];
        b[1][id] += (a[0][next[2]] - a[0][id]) / h[2] - (a[2][next[0]] - a[2][id]) / h[0];
        b[2][id] += (a[1][next[0]] - a[1][id]) / h[0] - (a[0][next[1]] - a[0][id]) / h[1];
    }
}
// Random seed modes, the full code's draws (the same field in every run with the same rng). 1D (sic_seed_bz): B_z
// modes m = 1..M along x with random phases. 2D and 3D (sic_seed_b): M modes with integer wave numbers in [-K, K]
// along the active axes (not all zero; K = L / shortest per axis if the seed sets its shortest wave), random unit
// directions e of the vector potential a = A / |k| e cos(k.x + ph), so a mode's B = curl a has amplitude
// A |sin(e, k)|; B is the discrete curl of a on the cell edges (div B = 0).
void seed_modes(const Options& o, std::vector<double> (&b)[3]) {
    const Seed& s = o.seed;
    const int D = o.g.dim, n[3] = {o.g.n[0], o.g.n[1], o.g.n[2]};
    const double A = s.amplitude, h[3] = {o.L[0] / n[0], o.L[1] / n[1], o.L[2] / n[2]};
    if (A == 0 || s.modes <= 0) return;
    std::mt19937_64 rng((unsigned long long)s.rng);
    if (D == 1) {
        std::uniform_real_distribution<double> u(0, 2 * M_PI);
        std::vector<double> phase(s.modes + 1);
        for (int m = 1; m <= s.modes; ++m) phase[m] = u(rng);
        for (int i = 0; i < n[0]; ++i)
            for (int m = 1; m <= s.modes; ++m)
                b[2][i] += A * std::cos(2 * M_PI * m * ((i + .5) * h[0]) / o.L[0] + phase[m]);  // (half a cell up)
        return;
    }
    int K[3] = {s.kmax, s.kmax, s.kmax};
    for (int d = 0; d < D && s.shortest > 0; ++d) K[d] = int(o.L[d] / s.shortest * (1 + 1e-9));
    std::uniform_real_distribution<double> u(0, 1);
    struct Mode { double k[3], e[3], a, phase; };
    std::vector<Mode> modes(s.modes);
    for (Mode& m : modes) {
        int k[3] = {0, 0, 0};
        while (k[0] == 0 && k[1] == 0 && k[2] == 0)
            for (int d = 0; d < D; ++d) k[d] = std::uniform_int_distribution<int>(-K[d], K[d])(rng);
        double kk = 0;
        for (int d = 0; d < 3; ++d) {
            m.k[d] = 2 * M_PI * k[d] / o.L[d];
            kk += m.k[d] * m.k[d];
        }
        const double cz = 2 * u(rng) - 1, phi = 2 * M_PI * u(rng), sz = std::sqrt(std::max(0.0, 1 - cz * cz));
        m.e[0] = sz * std::cos(phi), m.e[1] = sz * std::sin(phi), m.e[2] = cz;
        m.a = A / std::sqrt(kk);
        m.phase = 2 * M_PI * u(rng);
    }
    const int cells = n[0] * n[1] * n[2];
    std::vector<double> a[3];
    for (auto& v : a) v.assign(cells, 0.0);
    for (int id = 0; id < cells; ++id) {  // a_c on the edge of cell id along c: half a cell along c
        const int q[3] = {id % n[0], id / n[0] % n[1], id / (n[0] * n[1])};
        for (int c = 0; c < 3; ++c) {
            double x[3] = {q[0] * h[0], q[1] * h[1], q[2] * h[2]}, sum = 0;
            x[c] += .5 * h[c];
            for (const Mode& m : modes) sum += m.a * m.e[c] * std::cos(m.k[0] * x[0] + m.k[1] * x[1] + m.k[2] * x[2] + m.phase);
            a[c][id] = sum;
        }
    }
    add_curl(o, a, b);
}
}  // namespace
void initial_fields(const Options& o, Fields& f) {
    const int nx = o.g.n[0], ny = o.g.n[1], nz = o.g.n[2], cells = o.g.cells();
    const double h = o.dx;
    std::vector<double> b[3];
    for (auto& v : b) v.assign(cells, 0.0);
    auto inside = [&](int c) {
        std::vector<Real> v(cells);
        for (int id = 0; id < cells; ++id) v[id] = Real(b[c][id] * h);
        return v;
    };
    if (o.problem == "fadeev")
        for (int k = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i) {  // B_x at (i, j+1/2), B_y at (i+1/2, j); the y wall is node 0
                    const int id = i + nx * (j + ny * k);
                    const double x = i * h, y = j * h, A = fadeev_Az(o, x, y);
                    b[0][id] = (fadeev_Az(o, x, y + h) - A) / h;
                    b[1][id] = -(fadeev_Az(o, x + h, y) - A) / h;
                    b[2][id] = o.fadeev.guide * o.fadeev.b0;
                }
    if (o.problem == "quake") {  // a dipole along y around a uniformly magnetized ball: A = G (z, 0, -x), G = sqrt(sigma) /
        const Quake& q = o.quake;  // max(r, star)^3 (div B = 0, except across the box's faces, in the absorbing layer)
        auto A = [&](int c, double i, double j, double k) {  // A_c on the edge of cell i, j, k along c; lengths in r
            const double x = (i + (c == 0 ? .5 : 0)) * q.cell - q.center[0], y = j * q.cell - q.center[1];
            const double z = (k + (c == 2 ? .5 : 0)) * q.cell - q.center[2], s = std::sqrt(x * x + y * y + z * z);
            return std::sqrt(q.sigma) / std::pow(std::max(s, q.star), 3) * (c == 0 ? z : -x) / q.cell;
        };
        for (int k = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i) {
                    const int id = i + nx * (j + ny * k);
                    const double ax = A(0, i, j, k), az = A(2, i, j, k);
                    b[0][id] = A(2, i, j + 1, k) - az;
                    b[1][id] = A(0, i, j, k + 1) - ax - (A(2, i + 1, j, k) - az);
                    b[2][id] = -(A(0, i, j + 1, k) - ax);
                }
        for (int c = 0; c < 3; ++c) f.b0[c] = inside(c);
    }
    if (o.problem == "wind") {  // the star's dipole along y, curl A, in the wind's uniform field (div B = 0, also at the seam)
        const Wind w = o.wind;
        const Grid g = o.g;
        std::vector<double> a[3];
        for (int c = 0; c < 3; ++c) {
            Device<double> at(cells);
            auto first = thrust::make_counting_iterator(0);
            thrust::transform(first, first + cells, at.begin(), [=] __device__(int id) -> double {
                const double q[3] = {double(id % g.n[0]), double(id / g.n[0] % g.n[1]), double(id / (g.n[0] * g.n[1]))};
                double x[3];
                for (int d = 0; d < 3; ++d) x[d] = d < w.dim ? (q[d] + (d == c ? .5 : 0)) * w.cell - w.center[d] : 0;
                return w.potential(c, x) * w.r;
            });
            a[c].resize(cells);
            thrust::copy(at.begin(), at.end(), a[c].begin());
        }
        add_curl(o, a, b);
        for (int c = 0; c < 3; ++c) f.b0[c] = inside(c);
        for (double& y : b[1]) y += w.b0;
    }
    seed_modes(o, b);
    for (int c = 0; c < 3; ++c) f.b[c] = inside(c);
    if (o.problem == "wind") {  // E = -v x B: E_y = v B_z at (i, j+1/2, k), E_z = -v B_y at (i, j, k+1/2), v there;
        Work scratch;           // smoothed as the current and the charge will be (--smooth)
        const Wind& w = o.wind;
        std::vector<double> e[2];
        for (auto& v : e) v.resize(cells);
        for (int id = 0; id < cells; ++id) {
            const int i = id % nx, before = i ? id - 1 : id + nx - 1;
            const double q[3] = {double(i), double(id / nx % ny), double(id / (nx * ny))};
            for (int c = 1; c < 3; ++c) {
                double at[3] = {q[0], q[1], q[2]}, x[3];
                at[c] += .5;
                const double v = w.speed() * w.flow(w.from_star(at, x)), *B = b[3 - c].data();
                e[c - 1][id] = (c == 1 ? v : -v) * (B[id] + B[before]) / 2 * h;
            }
        }
        for (int c = 1; c < 3; ++c) {
            Device<double> start(e[c - 1].begin(), e[c - 1].end());
            smooth(start, o.g, o.smooth, scratch);
            thrust::copy(start.begin(), start.end(), f.e[c].begin());
        }
    }
}

#define SIC_INSTANTIATE(D)                                                               \
    template void push_vertices<D>(Mesh<D>&, const Grid&, const Fields&, Work&);         \
    template Kinetic kinetic<D>(const Mesh<D>&, bool);                                   \
    template void spectrum<D>(const Mesh<D>&, bool, double, double*);
SIC_INSTANTIATE(1)
SIC_INSTANTIATE(2)
SIC_INSTANTIATE(3)
}  // namespace sic
