// The strength checks of a tubular steel pole's members (ASCE/SEI 48-19 Section 5.2 and Appendix B).

#include "ERF_PoleChecks.H"

#include <algorithm>
#include <cmath>
#include <limits>

#include <AMReX_BLassert.H>

namespace erf_towers {

namespace {

constexpr double pi = 3.14159265358979323846;

/** Eq (5.2-7)'s family: Fy up to lambda_1, then c1 Fy (1 - c2 lambda) up to lambda_2, then the commentary's 3.62 E / (w/t)^2. */
struct PolygonCurve
{
    double lambda_1, lambda_2, c1, c2;
};

/** The curve of a polygon by Table 5-1: 8 sides with f_a <= 1 ksi (6.9 MPa) eqs (5.2-6, 7); 8 sides above it and 12 sides (5.2-8, 9); 16 sides (5.2-10, 11). */
PolygonCurve polygon_curve (int sides, double axial_stress)
{
    constexpr double one_ksi = 6.9e6;
    if (sides == 8 && axial_stress <= one_ksi) { return {1.53, 2.06, 1.42, 0.194}; }
    if (sides == 8 || sides == 12) { return {1.41, 2.20, 1.45, 0.220}; }
    return {1.26, 2.42, 1.42, 0.233};
}

} // namespace

std::string PoleSection::validate (const std::string& what) const
{
    if (!(sides == 0 || sides == 8 || sides == 12 || sides == 16)) {
        return what + " must have 0 (round), 8, 12 or 16 sides, the sections of ASCE/SEI 48-19 eqs (5.2-6) to (5.2-16)";
    }
    if (!(std::isfinite(diameter) && diameter > 0.0)) { return what + " needs a finite, positive outside diameter (m)"; }
    if (!(std::isfinite(wall) && wall > 0.0 && wall < 0.25 * diameter)) {
        return what + " needs a wall thickness above 0 and under a quarter of the outside diameter (m): the properties are a thin wall's";
    }
    if (!(std::isfinite(bend_radius) && bend_radius >= 0.0 && bend_radius <= 4.0 * wall)) {
        return what + " needs an inside bend radius in [0, 4 t] (m; ASCE/SEI 48-19 takes at most 4 t)";
    }
    if (sides == 0 && bend_radius != 0.0) { return what + " is round: it has no bend radius"; }
    if (sides != 0 && !(diameter - 2.0 * wall - 2.0 * bend_radius > 0.0)) {
        return what + " has no flat between its bends: the outside diameter must exceed twice the wall plus twice the bend radius";
    }
    return std::string();
}

PoleProperties pole_properties (const PoleSection& s)
{
    PoleProperties p;
    const double D = s.diameter - s.wall, t = s.wall;
    if (s.sides == 0) {
        p.A = pi * D * t;
        p.I = pi * D * D * D * t / 8.0;
        p.J = pi * D * D * D * t / 4.0;
        p.c = 0.5 * s.diameter;
        p.flat = 0.0;
        // the largest flexural shear stress of a thin ring is 2 V / A
        p.shear = 2.0 / p.A;
        p.perimeter = pi * s.diameter;
    } else {
        const double n = static_cast<double>(s.sides);
        const double tn = std::tan(pi / n), cs = std::cos(pi / n);
        // the mid-line: n sides of length D tan(pi/n) at the apothem D / 2
        p.A = n * tn * D * t;
        p.I = n * tn * D * D * D * t * (1.0 / 8.0 + tn * tn / 24.0);
        // Bredt: 4 A_e^2 t / p, with A_e = n tan(pi/n) D^2 / 4 and p = n tan(pi/n) D
        p.J = n * tn * D * D * D * t / 4.0;
        p.c = 0.5 * s.diameter / cs;
        p.flat = tn * (s.diameter - 2.0 * t - 2.0 * s.bend_radius);
        // Q of half the wall about an axis through the middle of two flats, the larger of the two symmetric cuts:
        // t D^2 (2 + tan^2(pi/n)) / 4, over I b with b = 2 t
        p.shear = D * D * (2.0 + tn * tn) / (8.0 * p.I);
        p.perimeter = n * tn * s.diameter;
    }
    p.r = std::sqrt(p.I / p.A);
    // Appendix B writes the torsional stress at the outer wall: (D + t) / 2 over J
    p.torsion = 0.5 * s.diameter / p.J;
    return p;
}

double pole_shape_factor (int sides)
{
    if (sides == 0 || sides == 12) { return 1.0; }
    if (sides == 8) { return 1.4; }
    return 0.0;
}

double pole_compression_stress (const PoleSection& s, double axial_stress, double yield, double E, bool& thin)
{
    thin = false;
    if (!(yield > 0.0 && E > 0.0)) { return 0.0; }
    if (s.sides == 0) {
        const double x = s.diameter / s.wall, e = E / yield;
        if (x <= 0.131 * e) { return yield; }
        if (x <= 0.414 * e) { return 0.75 * yield + 0.0328 * E / x; }
        // beyond the equations (a heated tube): the value at their limit, falling as E t / D_o as an elastic
        // buckling stress does; eq (5.2-14) itself tends to 0.75 Fy however thin the wall
        thin = true;
        return (0.75 * yield + 0.0328 * E / (0.414 * e)) * (0.414 * e) / x;
    }
    const PolygonCurve k = polygon_curve(s.sides, axial_stress);
    const double w_t = pole_properties(s).flat / s.wall;
    const double lambda = w_t * std::sqrt(yield / E);
    if (lambda <= k.lambda_1) { return yield; }
    if (lambda <= k.lambda_2) { return k.c1 * yield * (1.0 - k.c2 * lambda); }
    thin = true;
    return 3.62 * E / (w_t * w_t);
}

double pole_bending_stress (const PoleSection& s, double yield, double E, bool& thin)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(s.sides == 0, "pole_bending_stress: F_b is a round tube's; a polygon's bending is held to F_a");
    thin = false;
    if (!(yield > 0.0 && E > 0.0)) { return 0.0; }
    const double x = s.diameter / s.wall, e = E / yield;
    if (x <= 0.207 * e) { return yield; }
    if (x <= 0.414 * e) { return 0.70 * yield + 0.0621 * E / x; }
    // beyond the equations: as F_a, the value at the limit falling as E t / D_o
    thin = true;
    return (0.70 * yield + 0.0621 * E / (0.414 * e)) * (0.414 * e) / x;
}

bool pole_within_equations (const PoleSection& s, double yield, double E)
{
    bool thin = false;
    // an octagon is held to the narrower of its two ranges, eq (5.2-7)'s: either curve may apply in a run
    (void) pole_compression_stress(s, 0.0, yield, E, thin);
    return !thin;
}

double pole_utilisation (const PoleSection& s, const PoleProperties& p, const PoleForces& f, double yield, double E, double& Fa, bool& thin)
{
    const double fa = f.axial / p.A;                   // tension positive
    const double fb = f.moment * p.c / p.I;
    const double tv = f.shear * p.shear;
    const double tt = std::abs(f.torque) * p.torsion;
    const double compression = std::max(0.0, -fa);
    bool thin_a = false, thin_b = false;
    Fa = pole_compression_stress(s, compression, yield, E, thin_a);
    const double Fb = (s.sides == 0) ? pole_bending_stress(s, yield, E, thin_b) : Fa;
    thin = thin_a || thin_b;
    auto ratio = [] (double stress, double permitted) {
        if (!(stress > 0.0)) { return 0.0; }
        return permitted > 0.0 ? stress / permitted : std::numeric_limits<double>::infinity();
    };
    // The shear and the moment come as magnitudes, without the angle between them: the flexural shear is largest
    // on the neutral axis of the shear, which is the extreme fibre of the bending when the two are at right angles.
    // Each fibre is therefore checked with the flexural and the torsional shear, which bounds eqs (5.2-20) and
    // (5.2-21) at every point of the wall for any directions (by at most sqrt(2), where sqrt(3) tau_v = f_b; by
    // D/(2 h) or so on a shaft of height h).
    const double tau = tv + tt;
    // the compression fibre: bending less the axial tension
    const double sc = std::max(0.0, fb - fa);
    // (a fibre that the axial tension keeps out of compression is held to Fy)
    double u = ratio(std::sqrt(sc * sc + 3.0 * tau * tau), (sc > 0.0 || fa < 0.0) ? Fb : yield);
    if (s.sides == 0 && compression > 0.0) { u = std::max(u, ratio(compression, Fa) + ratio(fb, Fb)); }
    // the tension fibre
    const double st = std::max(0.0, fb + fa);
    u = std::max(u, ratio(std::sqrt(st * st + 3.0 * tau * tau), yield));
    // the neutral axis: the axial stress with the shear; beside it the wall is in compression whenever the member bends
    u = std::max(u, ratio(std::sqrt(fa * fa + 3.0 * tau * tau), (fa < 0.0 || fb > 0.0) ? Fa : yield));
    return u;
}

MemberCheck check_pole_member (const MemberDesign& d, double length, double E, double theta, const std::vector<PoleForces>& sections)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(d.role == MemberRole::Pole && d.pole_diameter > 0.0, "check_pole_member: the member is not a pole's");
    const PoleSection s{d.pole_diameter, d.pole_wall, d.pole_sides, d.pole_bend_radius};
    const PoleProperties p = pole_properties(s);
    MemberCheck c;
    c.member = d.member;
    c.role = d.role;
    c.length = length;
    double k_y = 1.0, k_E = 1.0;
    steel_reduction(theta, k_y, k_E);
    c.yield = k_y * d.yield;
    c.E = k_E * E;
    c.r = p.r;
    c.slenderness = length / p.r;
    c.effective = c.slenderness;
    // ASCE/SEI 48 sets no slenderness limit for a pole's shaft: its stability is the analysis's to show
    c.limit = 0.0;
    c.slender = false;
    c.w_t = (s.sides == 0) ? s.diameter / s.wall : p.flat / s.wall;
    bool thin = false;
    c.compression_stress = pole_compression_stress(s, 0.0, c.yield, c.E, thin);
    c.thin = thin;
    // the upper end of a tapered shaft's segment is narrower than the section its stiffness is found from
    const bool tapered = d.pole_diameter_top > 0.0 && d.pole_diameter_top != d.pole_diameter;
    const PoleSection s_top{tapered ? d.pole_diameter_top : d.pole_diameter, d.pole_wall, d.pole_sides, d.pole_bend_radius};
    const PoleProperties p_top = tapered ? pole_properties(s_top) : p;
    for (std::size_t q = 0; q < sections.size(); ++q) {
        const PoleForces& f = sections[q];
        const bool top = tapered && q + 1 == sections.size();
        c.tension = std::max(c.tension, f.axial);
        c.compression = std::max(c.compression, -f.axial);
        double Fa = 0.0;
        bool thin_here = false;
        // forces that are not finite give a utilisation that is not: the caller stops on it
        const bool finite = std::isfinite(f.axial) && std::isfinite(f.shear) && std::isfinite(f.moment) && std::isfinite(f.torque);
        const double u = finite ? pole_utilisation(top ? s_top : s, top ? p_top : p, f, c.yield, c.E, Fa, thin_here) : std::numeric_limits<double>::quiet_NaN();
        c.thin = c.thin || thin_here;
        if (!finite) {
            c.utilisation = u;
            break;
        }
        if (u > c.utilisation) {
            c.utilisation = u;
            c.compression_stress = Fa;
        }
    }
    c.tension_capacity = c.yield * p.A;
    c.compression_capacity = c.compression_stress * p.A;
    return c;
}

} // namespace erf_towers
