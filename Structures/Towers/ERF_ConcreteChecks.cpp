// The bending strength of a prestressed concrete pole's section, whole or heated, and the check of its members.

#include "ERF_ConcreteChecks.H"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include <AMReX_BLassert.H>

namespace erf_towers {

namespace {

constexpr double pi = 3.14159265358979323846;
constexpr double psi = 6894.757293168;   // Pa

/** The part of a disc of radius r above the chord at y: its area, and its first moment about the centre. */
void disc_above (double r, double y, double& area, double& first)
{
    area = 0.0; first = 0.0;
    if (!(r > 0.0)) { return; }
    const double h = std::min(std::max(y, -r), r);
    const double a = std::acos(h / r);
    area = r * r * (a - std::sin(a) * std::cos(a));
    first = 2.0 / 3.0 * std::pow(std::max(0.0, r * r - h * h), 1.5);
}

/** The rings of a section: outer radius, inner radius, fraction of f'c. */
struct Ring { double ro, ri, k; };

std::vector<Ring> rings (const ConcreteSection& s, const ConcreteDamage& d)
{
    const double R = 0.5 * s.diameter;
    if (d.factor.empty()) { return {Ring{R, R - s.wall, 1.0}}; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(d.depth.size() == d.factor.size() + 1, "ConcreteDamage: one more depth than factors");
    std::vector<Ring> r;
    const std::size_t n = d.factor.size();
    for (std::size_t j = 0; j < n; ++j) {
        const double outer = std::min(d.depth[j], s.wall), inner = (j + 1 == n) ? s.wall : std::min(d.depth[j+1], s.wall);
        if (inner > outer) { r.push_back(Ring{R - outer, R - inner, d.factor[j]}); }
    }
    return r;
}

double spalled (const ConcreteDamage& d) { return d.depth.empty() ? 0.0 : d.depth.front(); }

/**
 * A strand's strain before the section bends: the prestress and the concrete's own compression under it. A strand that
 * yielded while hot has lost the prestress over what it could hold then, and does not get it back on cooling.
 */
double initial_strain (const ConcreteMaterial& m, const ConcreteSection& s, const ConcreteDamage& d)
{
    const double prestress = std::min(m.prestress, strand_yield_ratio * d.strand_hottest * m.strand_strength);
    return prestress / strand_modulus + m.strands * m.strand_area * prestress / (s.area() * m.modulus);
}

double strand_stress (const ConcreteMaterial& m, double strain, double factor)
{
    const double top = strand_yield_ratio * factor * m.strand_strength;
    return std::min(std::max(strand_modulus * strain, -top), top);
}

} // namespace

std::string ConcreteMaterial::validate () const
{
    auto positive = [] (double x) { return std::isfinite(x) && x > 0.0; };
    if (!(positive(strength) && positive(modulus))) { return "the concrete's strength and modulus must be finite and positive (Pa)"; }
    if (strands < 4) { return "the shaft needs at least 4 strands"; }
    if (!(positive(strand_area) && positive(strand_strength))) { return "the strands' area and strength must be finite and positive"; }
    if (!(positive(prestress) && prestress < strand_yield_ratio * strand_strength)) { return "the effective prestress must be positive and under 0.9 of the strands' strength (Pa)"; }
    if (!positive(strand_depth)) { return "the strands' depth must be finite and positive (m)"; }
    return std::string();
}

double ConcreteSection::area () const
{
    const double ri = 0.5 * diameter - wall;
    return pi * (0.25 * diameter * diameter - ri * ri);
}

double ConcreteSection::inertia () const
{
    return 0.25 * pi * (std::pow(0.5 * diameter, 4) - std::pow(0.5 * diameter - wall, 4));
}

double concrete_block_ratio (double strength)
{
    return std::min(0.85, std::max(0.65, 0.85 - 0.05 * (strength / psi - 4000.0) / 1000.0));
}

double concrete_moment_capacity (const ConcreteMaterial& m, const ConcreteSection& s, const ConcreteDamage& d, double* neutral_axis)
{
    const std::vector<Ring> wall = rings(s, d);
    const double face = 0.5 * s.diameter - spalled(d);          // the compression face's distance from the centre
    const double rs = 0.5 * s.diameter - m.strand_depth;
    const double beta = concrete_block_ratio(m.strength), e0 = initial_strain(m, s, d);
    double least = std::numeric_limits<double>::infinity();
    for (const double turn : {0.0, 0.5}) {
        double moment = 0.0;
        // the compression in the block less the strands' pull, for the neutral axis at c from the face; its moment too
        auto excess = [&] (double c) {
            const double y = face - beta * c;
            double C = 0.0, T = 0.0;
            moment = 0.0;
            for (const Ring& r : wall) {
                double ao = 0.0, so = 0.0, ai = 0.0, si = 0.0;
                disc_above(r.ro, y, ao, so);
                disc_above(r.ri, y, ai, si);
                C += 0.85 * m.strength * r.k * (ao - ai);
                moment += 0.85 * m.strength * r.k * (so - si);
            }
            for (int i = 0; i < m.strands; ++i) {
                const double ys = rs * std::cos(2.0 * pi * (i + turn) / m.strands);
                const double f = m.strand_area * strand_stress(m, e0 + concrete_crushing_strain * ((face - ys) - c) / c, d.strand_factor);
                T += f;
                moment -= f * ys;
            }
            return C - T;
        };
        // the compression rises with c and the pull falls, but for strands that spalling has bared outside the face. Past
        // the far face only the strands still change
        double lo = 1.0e-6 * s.diameter, hi = s.diameter;
        while (excess(hi) < 0.0 && hi < 1.0e3 * s.diameter) { hi *= 2.0; }
        for (int it = 0; it < 200 && hi - lo > 1.0e-13 * s.diameter; ++it) {
            const double mid = 0.5 * (lo + hi);
            if (excess(mid) < 0.0) { lo = mid; } else { hi = mid; }
        }
        (void) excess(0.5 * (lo + hi));
        if (moment < least) {
            least = moment;
            if (neutral_axis != nullptr) { *neutral_axis = 0.5 * (lo + hi); }
        }
    }
    // positive, as the compression capacity: with no concrete strength left the balance has no root and the moment is round-off
    return std::max(least, 1.0e-6 * m.strength * s.inertia() / (0.5 * s.diameter));
}

double concrete_cracking_moment (const ConcreteMaterial& m, const ConcreteSection& s)
{
    const double fr = 7.5 * std::sqrt(m.strength / psi) * psi;
    return (fr + m.strands * m.strand_area * m.prestress / s.area()) * s.inertia() / (0.5 * s.diameter);
}

double concrete_compression_capacity (const ConcreteMaterial& m, const ConcreteSection& s, const ConcreteDamage& d)
{
    double C = 0.0;
    for (const Ring& r : rings(s, d)) { C += 0.85 * m.strength * r.k * pi * (r.ro * r.ro - r.ri * r.ri); }
    const double f = strand_stress(m, initial_strain(m, s, d) - concrete_crushing_strain, d.strand_factor);
    C -= m.strands * m.strand_area * std::max(0.0, f);
    // the capacity stays positive, so that a member with nothing left has a large utilisation and not an undefined one
    return std::max(C, 1.0e-6 * m.strength * s.area());
}

double strand_tension_capacity (const ConcreteMaterial& m, double strand_factor)
{
    return m.strands * m.strand_area * strand_yield_ratio * strand_factor * m.strand_strength;
}

double concrete_strength_factor (double T)
{
    if (T <= 50.0) { return 1.0; }
    if (T <= 100.0) { return 1.28 - 0.0056 * T; }
    if (T <= 350.0) { return 0.72; }
    // the report's rounded coefficients leave a step of 0.002 at 350 C and a remainder of 0.003 at 778 C
    if (T < 778.0) { return std::min(0.72, 1.31 - 0.00168 * T); }
    return 0.0;
}

double strand_strength_factor (double T)
{
    // at 200, 300, ... 1400 F
    constexpr std::array<double,13> k{{1.0, 0.983, 0.94, 0.865, 0.76, 0.64, 0.50, 0.375, 0.273, 0.185, 0.116, 0.069, 0.036}};
    const double x = (1.8 * T + 32.0 - 200.0) / 100.0;
    if (x <= 0.0) { return k.front(); }
    const std::size_t i = static_cast<std::size_t>(x);
    if (i + 1 >= k.size()) { return k.back(); }
    return k[i] + (x - static_cast<double>(i)) * (k[i+1] - k[i]);
}

double strand_residual_factor (double peak)
{
    if (1.8 * peak + 32.0 <= 200.0) { return 1.0; }
    return 0.25 + 0.75 / (1.0 + std::pow(peak / 550.0, 6.5));
}

double strand_factor (double theta, double peak)
{
    return std::min(strand_strength_factor(theta), strand_residual_factor(std::max(theta, peak)));
}

ConcreteCapacity concrete_capacity (const ConcreteMaterial& m, const ConcreteSection& below, const ConcreteSection& above, const ConcreteDamage& d)
{
    ConcreteCapacity c;
    c.moment = concrete_moment_capacity(m, below, d);
    c.moment_top = (above.diameter == below.diameter && above.wall == below.wall) ? c.moment : concrete_moment_capacity(m, above, d);
    c.tension = strand_tension_capacity(m, d.strand_factor);
    // the narrower end's
    c.compression = std::min(concrete_compression_capacity(m, below, d), concrete_compression_capacity(m, above, d));
    return c;
}

MemberCheck check_concrete_member (const MemberDesign& d, double length, double r, double E, const ConcreteCapacity* heated,
                                   const std::vector<ConcreteForces>& sections)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(d.role == MemberRole::Concrete, "check_concrete_member: the member is not concrete");
    ConcreteCapacity cap{d.concrete_moment, d.concrete_moment_top, d.concrete_tension, d.concrete_compression};
    if (heated != nullptr) { cap = *heated; }
    MemberCheck c;
    c.member = d.member;
    c.role = d.role;
    c.length = length;
    c.r = r;
    c.slenderness = length / r;
    c.effective = c.slenderness;
    c.yield = d.yield;
    c.E = E;
    c.compression_stress = 0.85 * d.yield;
    c.tension_capacity = cap.tension;
    c.compression_capacity = cap.compression;
    auto ratio = [] (double x, double most) {
        if (!(x > 0.0)) { return 0.0; }
        return most > 0.0 ? x / most : std::numeric_limits<double>::infinity();
    };
    for (std::size_t i = 0; i < sections.size(); ++i) {
        const ConcreteForces& f = sections[i];
        if (!(std::isfinite(f.axial) && std::isfinite(f.moment))) {
            // forces that are not finite give a utilisation that is not: the caller stops on it
            c.utilisation = std::numeric_limits<double>::quiet_NaN();
            return c;
        }
        c.tension = std::max(c.tension, f.axial);
        c.compression = std::max(c.compression, -f.axial);
        // the ends are checked on their own sections, a point between them on the weaker end's strength
        const bool first = (i == 0), last = (i + 1 == sections.size());
        const double M = last ? cap.moment_top : first ? cap.moment : std::min(cap.moment, cap.moment_top);
        const double crack = last ? d.concrete_cracking_top : first ? d.concrete_cracking : std::min(d.concrete_cracking, d.concrete_cracking_top);
        c.utilisation = std::max(c.utilisation, ratio(f.moment, M) + ratio(f.axial, cap.tension) + ratio(-f.axial, cap.compression));
        c.thin = c.thin || f.moment > crack;
    }
    return c;
}

} // namespace erf_towers
