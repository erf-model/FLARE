// A tubular steel pole as a tower (conductors.<type>.structure = pole): its section properties and
// strength checks (ERF_PoleChecks.H), its generated frame (ERF_PoleFrame.H), its drag nodes, and its
// one foundation.
//
// PoleChecks.ItsSectionPropertiesAreAppendixBs: the area, second moment, radius of gyration, largest
//   flexural shear, torsional shear, extreme fibre and flat width of a round, 16-, 12- and 8-sided tube are
//   the coefficients ASCE/SEI 48-19 prints in Appendix B (three figures), and the outside perimeter is the
//   polygon's.
// PoleChecks.ThePermittedStressesAreSection52s: F_a of the polygons at chosen (w/t) sqrt(Fy/E) and of a
//   round tube at chosen D_o/t, and F_b of a round tube, are the values of eqs (5.2-6) to (5.2-16); an
//   octagon changes curve at 6.9 MPa of axial stress (Table 5-1); the bend radius narrows the flat; above
//   the equations' range the section is flagged thin.
// PoleChecks.TheUtilisationIsTheCombinedStressOverThePermittedOne: a round tube in bending, tension,
//   compression with bending (eq 5.2-12), torsion and shear alone, and a 12-sided tube in bending with
//   torsion (eq 5.2-20), give the hand values; at 500 C the yield strength is 0.78 of its cold value.
// PoleChecks.RefusesSectionsItDoesNotCover: sides other than 0, 8, 12 and 16, a wall of a quarter of the
//   diameter, a bend radius above 4 t, a round tube with a bend radius.
// PoleFrame.ASteppedCantileverDeflectsAsItsSectionsSay: a tapered 12-sided pole under a tip load deflects
//   by the sum over its segments of the integral of (L - z)^2 / (E I_i), I_i the section at the segment's
//   mid-height; its one support takes the load, the load's moment and, under gravity, the whole weight.
// PoleFrame.TheRUSExamplesWireLoadsGiveItsGroundlineShearAndMoment: the seven wire loads of RUS Bulletin
//   1724E-205 Example 1 (a 97 ft pole above ground) tied to the pole's shaft give the base shear of
//   16.99 kips and the groundline moment of 1373 ft-kips the bulletin prints.
// PoleFrame.RefusesDimensionsThatAreNotAPole: a top wider than the base, an arm inside the shaft, no segment.
// PoleTower.ItsDragNodesCarryTheShaftsFaceAndTheArmTube: the shaft's nodes carry the projected area of the
//   RUS example's pole (12 in to 30 in over 97 ft: 1.70 kips and 71 ft-kips at 10 psf), with the shape
//   factor of the section, no diagonal gain, and the cross-arm's nodes its tube outside the shaft.
// PoleTower.ItStandsOnOneFoundation: a pole tower's foundation carries the loads, their moment about the
//   base and the weight less the vertical load, at rest and once settled; it has no leg forces; its
//   overturning moment is held against allowable_overturning.
// PoleTower.ALoadOffItsAxesKeepsItsWholeMoment: a load beside the shaft, on the cross-arm near the shaft and
//   off the cross-arm along the line reaches the foundation with its whole moment, with 10 and with 80
//   segments; a point on the cross-arm is tied to the arm's member; the link does no work.
// PoleTower.ItsMembersAreCheckedInBending: the member checks of a pole tower are those of the frame's
//   static solution, the base segment governs under a horizontal pull, and its utilisation is the hand
//   value M c / (I F_a) to within the axial and shear terms.
// PoleTower.RefusesAFrameThatIsNotAPolesAndAPoleForALattice: a four-legged frame under a pole type and a
//   pole's frame under a lattice type abort.
// TowerType.APolesKeysAreChecked: a valid pole type passes; each lattice-only key, a missing wall or arm
//   tube, a wall too thin for ASCE/SEI 48-19's equations, 16 sides without a drag coefficient, and a pole
//   key on a lattice type are refused, naming the key.
// PoleThermal.ItsHeatedSectionIsTheTubes: the steel heating model takes a polygonal pole member's area,
//   outside perimeter and mean projected width (the perimeter over pi) from its design data.
// PoleCapacity.TheOverturningKindIsTheLastOne: footing_overturning is kind 6, after the six earlier kinds.

#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

#include <gtest/gtest.h>

#include "ERF_Capacities.H"
#include "ERF_FrameTower.H"
#include "ERF_LatticeFrame.H"
#include "ERF_PoleChecks.H"
#include "ERF_PoleFrame.H"
#include "ERF_TowerThermal.H"
#include "ERF_GTestThrowOnAbort.H"

using amrex::Real;
using namespace erf_towers;
using P3 = std::array<Real,3>;

namespace {

constexpr double g = 9.80665;
constexpr double pi = 3.14159265358979323846;
constexpr double foot = 0.3048, kip = 4448.2216152605, psf = 47.88025898;
constexpr double E = 2.0e11, Fy = 4.48e8;   // 65 ksi, the steel of most poles (ASCE/SEI 48-19 commentary)
constexpr double tol = (std::is_same<Real, float>::value) ? 2.0e-5 : 1.0e-9;

/** A polygon (or round tube, n = 0) of wall t whose (w/t) sqrt(Fy/E), or D_o/t over E/Fy for a round tube, is x. */
PoleSection section_at (int n, double x, double t = 0.01)
{
    if (n == 0) { return PoleSection{x * (E / Fy) * t, t, 0, 0.0}; }
    const double w = x * t * std::sqrt(E / Fy);
    return PoleSection{w / std::tan(pi / n) + 2.0 * t, t, n, 0.0};
}

/** The pole of RUS Bulletin 1724E-205 Example 1 above the ground: 97 ft, 30 in at the groundline, 12 in at the top. */
PoleSpec rus_pole (int sides = 12, int segments = 20)
{
    PoleSpec s;
    s.base_diameter = 30.0 * foot / 12.0; s.top_diameter = 12.0 * foot / 12.0; s.wall = 0.008; s.sides = sides;
    s.arm_height = 97.0 * foot; s.arm_length = 4.0; s.arm_diameter = 0.2; s.arm_wall = 0.006; s.peak = 0.0; s.segments = segments;
    s.yield = Fy;
    return s;
}

TowerType pole_type (double zeta = 0.3)
{
    TowerType t;
    t.name = "pole";
    t.structure = "pole";
    t.base_width = Real(0.9); t.top_width = Real(0.4); t.pole_wall = Real(0.01); t.pole_sides = 12;
    t.arm_length = Real(6.0); t.arm_tube = {Real(0.25), Real(0.008)}; t.peak = Real(2.0);
    t.segments = 10;
    t.damping_ratio = static_cast<Real>(zeta);
    t.yield_strength = Real(Fy);
    return t;
}

struct Built
{
    std::shared_ptr<const Frame> frame;
    std::shared_ptr<const std::vector<MemberDesign>> designs;
    std::vector<std::size_t> links;
    FrameInputs in;
};

Built build (const PoleSpec& s)
{
    Built b;
    std::vector<MemberDesign> d;
    std::vector<int> joints;
    const std::string gerr = pole_frame(s, b.in, d, &joints);
    EXPECT_TRUE(gerr.empty()) << gerr;
    std::string err;
    b.frame = Frame::create(b.in, err);
    EXPECT_TRUE(b.frame) << err;
    b.designs = std::make_shared<const std::vector<MemberDesign>>(d);
    for (const int id : joints) { b.links.push_back(b.frame->node_of_joint(id)); }
    return b;
}

PoleSpec spec_of (const TowerType& t, double arm_height)
{
    PoleSpec s;
    s.base_diameter = static_cast<double>(t.base_width); s.top_diameter = static_cast<double>(t.top_width);
    s.wall = static_cast<double>(t.pole_wall); s.sides = t.pole_sides; s.bend_radius = static_cast<double>(t.pole_bend_radius);
    s.arm_height = arm_height; s.arm_length = static_cast<double>(t.arm_length);
    s.arm_diameter = static_cast<double>(t.arm_tube[0]); s.arm_wall = static_cast<double>(t.arm_tube[1]);
    s.peak = static_cast<double>(t.peak); s.segments = t.segments; s.yield = static_cast<double>(t.yield());
    return s;
}

/** A pole tower at (100, 200, 50), its cross-arm along y, a line at each tip of the cross-arm. */
Tower standing (const TowerType& t, Real arm_height = 24.0)
{
    Tower tw("p1", t, P3{{100.0, 200.0, 50.0}}, arm_height, P3{{0.0, 1.0, 0.0}});
    tw.add_attachment(P3{{100.0, static_cast<Real>(200.0 - 0.5 * t.arm_length), static_cast<Real>(50.0 + arm_height)}});
    tw.add_attachment(P3{{100.0, static_cast<Real>(200.0 + 0.5 * t.arm_length), static_cast<Real>(50.0 + arm_height)}});
    return tw;
}

const std::vector<std::array<Real,3>> pulls{{{Real(4.0e3), Real(-1.0e3), Real(-6.0e3)}}, {{Real(5.0e3), Real(2.0e3), Real(-9.0e3)}}};

std::vector<Real> steady_drag (const Tower& tw)
{
    std::vector<Real> f(3 * tw.nodes().size());
    for (std::size_t i = 0; i < tw.nodes().size(); ++i) { f[3 * i] = 120.0; f[3 * i + 1] = -40.0; f[3 * i + 2] = 0.0; }
    return f;
}

} // namespace

TEST(PoleChecks, ItsSectionPropertiesAreAppendixBs)
{
    // n, A/(D t), I/(D^3 t), r/D, Q/(I b) (D t), (c/J) D^3 t/(D + t), c/(D + t), w/(D - t - 2 BR)
    struct Row { int n; double A, I, r, q, cj, c, w; };
    const Row rows[] = {{0, 3.14, 0.393, 0.354, 0.637, 0.637, 0.500, 0.0},
                        {16, 3.19, 0.403, 0.356, 0.634, 0.628, 0.510, 0.199},
                        {12, 3.22, 0.411, 0.358, 0.631, 0.622, 0.518, 0.268},
                        {8, 3.32, 0.438, 0.364, 0.618, 0.603, 0.541, 0.414}};
    const double Do = 0.80, t = 0.008, BR = 0.02;
    const double D = Do - t;
    for (const Row& k : rows) {
        const PoleSection s{Do, t, k.n, k.n == 0 ? 0.0 : BR};
        ASSERT_TRUE(s.validate("s").empty()) << s.validate("s");
        const PoleProperties p = pole_properties(s);
        // the printed coefficients have three figures; the mid-line values are within 0.4 % of them (the largest gaps:
        // the areas 3.183 and 3.314 against 3.19 and 3.32, the shear coefficients 0.6199, 0.6293 and 0.6325 against
        // 0.618, 0.631 and 0.634)
        const double rel = 0.004;
        EXPECT_NEAR(p.A / (D * t), k.A, rel * k.A) << k.n;
        EXPECT_NEAR(p.I / (D * D * D * t), k.I, rel * k.I) << k.n;
        EXPECT_NEAR(p.r / D, k.r, rel * k.r) << k.n;
        EXPECT_NEAR(p.shear * D * t, k.q, rel * k.q) << k.n;
        EXPECT_NEAR(p.torsion * D * D * D * t / (D + t), k.cj, rel * k.cj) << k.n;
        EXPECT_NEAR(p.c / (D + t), k.c, rel * k.c) << k.n;
        if (k.n > 0) {
            EXPECT_NEAR(p.flat / (D - t - 2.0 * BR), k.w, rel * k.w) << k.n;
            EXPECT_NEAR(p.perimeter, k.n * Do * std::tan(pi / k.n), 1e-12) << k.n;
        } else {
            EXPECT_EQ(p.flat, 0.0);
            EXPECT_NEAR(p.perimeter, pi * Do, 1e-12);
        }
        EXPECT_NEAR(p.J, 0.5 * Do / p.torsion, 1e-15);
    }
    // the shape factors of RUS Bulletin 1724E-204
    EXPECT_EQ(pole_shape_factor(0), 1.0);
    EXPECT_EQ(pole_shape_factor(12), 1.0);
    EXPECT_NEAR(pole_shape_factor(8), 1.4, 1e-15);
    EXPECT_EQ(pole_shape_factor(16), 0.0);
}

TEST(PoleChecks, ThePermittedStressesAreSection52s)
{
    bool thin = true;
    auto Fa = [&] (int n, double x, double fa = 0.0) { return pole_compression_stress(section_at(n, x), fa, Fy, E, thin) / Fy; };
    // 8 sides at 1 ksi of axial stress or less: eqs (5.2-6) and (5.2-7)
    EXPECT_NEAR(Fa(8, 1.50), 1.0, 1e-12);
    EXPECT_FALSE(thin);
    EXPECT_NEAR(Fa(8, 1.80), 1.42 * (1.0 - 0.194 * 1.80), 1e-9);
    EXPECT_NEAR(Fa(8, 1.80), 0.924136, 1e-6);
    EXPECT_NEAR(Fa(8, 2.05), 1.42 * (1.0 - 0.194 * 2.05), 1e-9);
    EXPECT_FALSE(thin);
    // above 6.9 MPa an octagon follows the 12-sided curve (Table 5-1)
    EXPECT_NEAR(Fa(8, 1.50, 6.9e6), 1.0, 1e-12);
    EXPECT_NEAR(Fa(8, 1.50, 6.91e6), 1.45 * (1.0 - 0.220 * 1.50), 1e-9);
    EXPECT_NEAR(Fa(8, 1.50, 6.91e6), 0.9715, 1e-9);
    // 12 sides: eqs (5.2-8) and (5.2-9)
    EXPECT_NEAR(Fa(12, 1.40), 1.0, 1e-12);
    EXPECT_NEAR(Fa(12, 1.80), 0.8758, 1e-9);
    EXPECT_NEAR(Fa(12, 2.19), 1.45 * (1.0 - 0.220 * 2.19), 1e-9);
    EXPECT_FALSE(thin);
    // 16 sides: eqs (5.2-10) and (5.2-11)
    EXPECT_NEAR(Fa(16, 1.25), 1.0, 1e-12);
    EXPECT_NEAR(Fa(16, 2.00), 1.42 * (1.0 - 0.233 * 2.00), 1e-9);
    EXPECT_NEAR(Fa(16, 2.00), 0.75828, 1e-9);
    EXPECT_FALSE(thin);
    // above the equations' range: the commentary's elastic stress 3.62 E / (w/t)^2, flagged
    EXPECT_NEAR(Fa(12, 2.50), 3.62 / (2.50 * 2.50), 1e-9);
    EXPECT_TRUE(thin);
    EXPECT_NEAR(Fa(8, 2.07), 3.62 / (2.07 * 2.07), 1e-9);
    EXPECT_TRUE(thin);
    EXPECT_NEAR(Fa(16, 2.43), 3.62 / (2.43 * 2.43), 1e-9);
    EXPECT_TRUE(thin);
    // the bend radius narrows the flat: w = tan(pi/n) (Do - 2 t - 2 BR)
    {
        PoleSection s = section_at(12, 1.80);
        const double F0 = pole_compression_stress(s, 0.0, Fy, E, thin);
        s.bend_radius = 4.0 * s.wall;
        const double w_t = std::tan(pi / 12.0) * (s.diameter - 2.0 * s.wall - 8.0 * s.wall) / s.wall;
        const double F4 = pole_compression_stress(s, 0.0, Fy, E, thin);
        EXPECT_NEAR(F4 / Fy, std::min(1.0, 1.45 * (1.0 - 0.220 * w_t * std::sqrt(Fy / E))), 1e-9);
        EXPECT_GT(F4, F0);
    }
    // a round tube in compression: eqs (5.2-13) and (5.2-14)
    EXPECT_NEAR(Fa(0, 0.130), 1.0, 1e-12);
    EXPECT_NEAR(Fa(0, 0.300), 0.75 + 0.0328 / 0.300, 1e-9);
    EXPECT_NEAR(Fa(0, 0.300), 0.859333333, 1e-8);
    EXPECT_FALSE(thin);
    // beyond 0.414 E/Fy (a heated tube): the value at the limit, 0.8292 Fy, falling as E t / D_o
    EXPECT_NEAR(Fa(0, 0.414), 0.75 + 0.0328 / 0.414, 1e-9);
    EXPECT_NEAR(Fa(0, 0.500), (0.75 + 0.0328 / 0.414) * 0.414 / 0.500, 1e-9);
    EXPECT_NEAR(Fa(0, 0.500), 0.68660, 1e-5);
    EXPECT_TRUE(thin);
    EXPECT_NEAR(Fa(0, 0.828), 0.5 * (0.75 + 0.0328 / 0.414), 1e-9);
    // and in bending: eqs (5.2-15) and (5.2-16)
    auto Fb = [&] (double x) { return pole_bending_stress(section_at(0, x), Fy, E, thin) / Fy; };
    EXPECT_NEAR(Fb(0.200), 1.0, 1e-12);
    EXPECT_NEAR(Fb(0.300), 0.70 + 0.0621 / 0.300, 1e-9);
    EXPECT_NEAR(Fb(0.300), 0.907, 1e-9);
    EXPECT_FALSE(thin);
    EXPECT_NEAR(Fb(0.414), 0.85, 1e-9);
    EXPECT_NEAR(Fb(0.450), 0.85 * 0.414 / 0.450, 1e-9);
    EXPECT_NEAR(Fb(0.450), 0.782, 1e-9);
    EXPECT_TRUE(thin);
    // the range the inputs accept
    EXPECT_TRUE(pole_within_equations(section_at(8, 2.05), Fy, E));
    EXPECT_FALSE(pole_within_equations(section_at(8, 2.07), Fy, E));
    EXPECT_TRUE(pole_within_equations(section_at(12, 2.19), Fy, E));
    EXPECT_FALSE(pole_within_equations(section_at(12, 2.21), Fy, E));
    EXPECT_TRUE(pole_within_equations(section_at(16, 2.41), Fy, E));
    EXPECT_FALSE(pole_within_equations(section_at(16, 2.43), Fy, E));
    EXPECT_TRUE(pole_within_equations(section_at(0, 0.413), Fy, E));
    EXPECT_FALSE(pole_within_equations(section_at(0, 0.415), Fy, E));
    // no strength left: nothing is permitted
    EXPECT_EQ(pole_compression_stress(section_at(12, 1.8), 0.0, 0.0, E, thin), 0.0);
}

TEST(PoleChecks, TheUtilisationIsTheCombinedStressOverThePermittedOne)
{
    // a round tube 0.5 m by 10 mm: Do/t = 50 is under 0.131 E/Fy = 58.5, so F_a = F_b = Fy
    const PoleSection s{0.5, 0.01, 0, 0.0};
    const PoleProperties p = pole_properties(s);
    const double D = 0.49;
    EXPECT_NEAR(p.A, pi * D * 0.01, 1e-15);
    EXPECT_NEAR(p.I, pi * D * D * D * 0.01 / 8.0, 1e-15);
    double Fa = 0.0;
    bool thin = true;
    auto u = [&] (const PoleSection& sec, const PoleForces& f) { return pole_utilisation(sec, pole_properties(sec), f, Fy, E, Fa, thin); };
    const double M = 4.0e5, P = 1.0e6, T = 2.0e5, V = 3.0e5;
    const double fb = M * 0.25 / p.I, fa = P / p.A;
    EXPECT_NEAR(fb, 216.5e6, 0.1e6);     // hand: 4e5 * 0.25 / 4.6198e-4
    EXPECT_NEAR(u(s, {0.0, 0.0, M, 0.0}), fb / Fy, 1e-12);
    EXPECT_FALSE(thin);
    EXPECT_EQ(Fa, Fy);
    EXPECT_NEAR(u(s, {P, 0.0, 0.0, 0.0}), fa / Fy, 1e-12);
    EXPECT_NEAR(u(s, {-P, 0.0, 0.0, 0.0}), fa / Fy, 1e-12);
    // compression with bending, eq (5.2-12); tension with bending on the tension fibre
    EXPECT_NEAR(u(s, {-P, 0.0, M, 0.0}), (fa + fb) / Fy, 1e-12);
    EXPECT_NEAR(u(s, {P, 0.0, M, 0.0}), (fa + fb) / Fy, 1e-12);
    // torsion alone: sqrt(3) T c / J; shear alone: sqrt(3) 2 V / A at the neutral axis
    const double tt = T * 0.25 / p.J, tv = 2.0 * V / p.A;
    EXPECT_NEAR(u(s, {0.0, 0.0, 0.0, T}), std::sqrt(3.0) * tt / Fy, 1e-12);
    EXPECT_NEAR(u(s, {0.0, 0.0, 0.0, -T}), std::sqrt(3.0) * tt / Fy, 1e-12);
    EXPECT_NEAR(u(s, {0.0, V, 0.0, 0.0}), std::sqrt(3.0) * tv / Fy, 1e-12);
    // bending with torsion: eq (5.2-21) at the extreme fibre
    EXPECT_NEAR(u(s, {0.0, 0.0, M, T}), std::sqrt(fb * fb + 3.0 * tt * tt) / Fy, 1e-12);
    // shear with torsion at the neutral axis, where the two shear stresses add
    EXPECT_NEAR(u(s, {0.0, V, 0.0, T}), std::sqrt(3.0) * (tv + tt) / Fy, 1e-12);
    // the shear and the moment come as magnitudes: the flexural shear is taken at the bending's extreme fibre too,
    // where it peaks when the shear is at right angles to the plane of bending
    EXPECT_NEAR(u(s, {0.0, V, M, 0.0}), std::sqrt(fb * fb + 3.0 * tv * tv) / Fy, 1e-12);
    EXPECT_NEAR(u(s, {0.0, V, M, T}), std::sqrt(fb * fb + 3.0 * (tv + tt) * (tv + tt)) / Fy, 1e-12);
    EXPECT_GT(std::sqrt(fb * fb + 3.0 * tv * tv) / fb, 1.04) << "the shear must matter here";
    // a thinner round tube: F_a and F_b differ, eq (5.2-12) adds the two ratios
    {
        const PoleSection thin_tube = section_at(0, 0.30);
        const PoleProperties q = pole_properties(thin_tube);
        const double m = 0.3 * Fy * q.I / q.c, n = 0.2 * Fy * q.A;
        EXPECT_NEAR(u(thin_tube, {-n, 0.0, m, 0.0}), 0.2 / (0.75 + 0.0328 / 0.30) + 0.3 / 0.907, 1e-9);
        EXPECT_NEAR(Fa / Fy, 0.75 + 0.0328 / 0.30, 1e-9);
    }
    // a 12-sided tube at lambda = 1.8: bending with torsion against F_a = 0.8758 Fy, eq (5.2-20)
    {
        const PoleSection poly = section_at(12, 1.80);
        const PoleProperties q = pole_properties(poly);
        const double m = 0.5 * Fy * q.I / q.c, tq = 0.1 * Fy / q.torsion;
        EXPECT_NEAR(u(poly, {0.0, 0.0, m, tq}), std::sqrt(0.25 + 3.0 * 0.01) / 0.8758, 1e-9);
        // tension relieves the compression fibre and loads the tension fibre, which is held to Fy
        const double n = 0.2 * Fy * q.A;
        EXPECT_NEAR(u(poly, {n, 0.0, m, 0.0}), std::max(0.3 / 0.8758, 0.7), 1e-9);
        // shear on a bending member in net tension: beside the neutral axis the wall is in compression, so F_a holds
        const double v = 0.45 * Fy / q.shear, small = 0.01 * Fy * q.I / q.c;
        EXPECT_NEAR(u(poly, {0.0, v, small, 0.0}), std::sqrt(1e-4 + 3.0 * 0.45 * 0.45) / 0.8758, 1e-9);
        EXPECT_NEAR(u(poly, {n, v, small, 0.0}), std::sqrt(0.04 + 3.0 * 0.45 * 0.45) / 0.8758, 1e-9);
        // pure tension with shear: Fy
        EXPECT_NEAR(u(poly, {n, v, 0.0, 0.0}), std::sqrt(0.04 + 3.0 * 0.45 * 0.45), 1e-9);
    }
    // a member at 500 C: Fy falls to 0.78 Fy (EN 1993-1-2), E to 0.6 E, so Do/t = 50 is still under 0.131 E/Fy = 45?
    // 0.131 * 0.6 E / (0.78 Fy) = 44.99 < 50: F_a = 0.75 Fy' + 0.0328 E'/50, F_b = Fy' (0.207 E'/Fy' = 71)
    {
        MemberDesign d;
        d.member = 7; d.role = MemberRole::Pole; d.yield = Fy;
        d.pole_diameter = 0.5; d.pole_wall = 0.01; d.pole_sides = 0;
        const std::vector<PoleForces> f{{0.0, 0.0, M, 0.0}, {-P, 0.0, 0.0, 0.0}};
        const MemberCheck cold = check_pole_member(d, 3.0, E, 20.0, f);
        EXPECT_NEAR(cold.utilisation, std::max(fb, fa) / Fy, 1e-12);
        EXPECT_EQ(cold.member, 7);
        EXPECT_NEAR(cold.w_t, 50.0, 1e-12);
        EXPECT_NEAR(cold.tension_capacity, Fy * p.A, 1e-6);
        EXPECT_NEAR(cold.compression, P, 1e-9);
        EXPECT_NEAR(cold.slenderness, 3.0 / p.r, 1e-12);
        EXPECT_FALSE(cold.slender);
        const MemberCheck hot = check_pole_member(d, 3.0, E, 500.0, f);
        const double Fyh = 0.78 * Fy, Eh = 0.6 * E;
        EXPECT_NEAR(hot.yield, Fyh, 1e-3);
        EXPECT_NEAR(hot.E, Eh, 1.0);
        const double Fah = 0.75 * Fyh + 0.0328 * Eh / 50.0;
        EXPECT_NEAR(hot.utilisation, std::max(fb / Fyh, fa / Fah), 1e-9);
        EXPECT_FALSE(hot.thin);
        // a tapered segment: its second end is checked on the narrower diameter there
        {
            MemberDesign taper = d;
            taper.pole_diameter_top = 0.4;
            const PoleProperties narrow = pole_properties(PoleSection{0.4, 0.01, 0, 0.0});
            const std::vector<PoleForces> ends{{0.0, 0.0, M, 0.0}, {0.0, 0.0, 0.9 * M, 0.0}};
            const double top = 0.9 * M * 0.2 / narrow.I / Fy;
            ASSERT_GT(top, fb / Fy) << "the narrower end must govern";
            EXPECT_NEAR(check_pole_member(taper, 3.0, E, 20.0, ends).utilisation, top, 1e-12);
            EXPECT_NEAR(check_pole_member(d, 3.0, E, 20.0, ends).utilisation, fb / Fy, 1e-12);
            // the first end keeps the member's own section
            const std::vector<PoleForces> swapped{{0.0, 0.0, 0.5 * M, 0.0}, {0.0, 0.0, 0.1 * M, 0.0}};
            EXPECT_NEAR(check_pole_member(taper, 3.0, E, 20.0, swapped).utilisation, 0.5 * fb / Fy, 1e-12);
        }
        // forces that are not finite give a utilisation that is not, for the caller to stop on
        {
            const std::vector<PoleForces> lost{{0.0, 0.0, std::numeric_limits<double>::quiet_NaN(), 0.0}, {-P, 0.0, 0.0, 0.0}};
            EXPECT_TRUE(std::isnan(check_pole_member(d, 3.0, E, 20.0, lost).utilisation));
        }
        // no strength left at 1200 C: a loaded member's utilisation is infinite
        const MemberCheck gone = check_pole_member(d, 3.0, E, 1200.0, f);
        EXPECT_TRUE(std::isinf(gone.utilisation));
    }
}

TEST(PoleChecks, RefusesSectionsItDoesNotCover)
{
    auto refused = [] (const PoleSection& s, const std::string& part) {
        const std::string e = s.validate("the tube");
        EXPECT_NE(e.find(part), std::string::npos) << "expected '" << part << "' in: " << e;
    };
    EXPECT_TRUE((PoleSection{0.5, 0.01, 12, 0.04}).validate("the tube").empty());
    refused({0.5, 0.01, 6, 0.0}, "0 (round), 8, 12 or 16 sides");
    refused({0.5, 0.01, -1, 0.0}, "0 (round), 8, 12 or 16 sides");
    refused({0.0, 0.01, 12, 0.0}, "positive outside diameter");
    refused({0.5, 0.0, 12, 0.0}, "wall thickness above 0");
    refused({0.5, 0.125, 12, 0.0}, "under a quarter of the outside diameter");
    refused({0.5, std::numeric_limits<double>::quiet_NaN(), 12, 0.0}, "wall thickness above 0");
    refused({0.5, 0.01, 12, 0.041}, "bend radius in [0, 4 t]");
    refused({0.5, 0.01, 12, -0.001}, "bend radius in [0, 4 t]");
    refused({0.5, 0.01, 0, 0.01}, "is round: it has no bend radius");
    // 0.1 - 2 (0.02) - 2 (0.031) < 0: the bends meet
    refused({0.1, 0.02, 12, 0.031}, "has no flat between its bends");
    EXPECT_TRUE((PoleSection{0.1, 0.02, 12, 0.029}).validate("the tube").empty());
}

TEST(PoleFrame, ASteppedCantileverDeflectsAsItsSectionsSay)
{
    const PoleSpec s = rus_pole(12, 8);
    const Built b = build(s);
    ASSERT_TRUE(b.frame);
    // one support, at the base; the interface joint at the cross-arm; 8 shaft members and 4 arm members, all pole members
    ASSERT_EQ(b.in.supports.size(), 1u);
    ASSERT_EQ(b.in.interface_joints.size(), 1u);
    EXPECT_EQ(b.in.members.size(), 12u);
    for (const auto& d : *b.designs) { EXPECT_EQ(d.role, MemberRole::Pole); }
    const double L = s.arm_height, dz = L / 8.0, P = 2.0e4;
    const std::size_t top = b.frame->node_of_joint(b.in.interface_joints[0]);
    EXPECT_NEAR(b.frame->node_position(top)[2], L, 1e-12);
    std::vector<double> loads(b.frame->num_dofs(), 0.0);
    loads[6 * top] = P;
    const FrameSolution st = b.frame->solve(loads, 0.0);
    // unit load: the sum over the segments of the integral of (L - z)^2 / (E I_i) dz
    double expected = 0.0, mass = 0.0;
    for (int i = 0; i < 8; ++i) {
        const double Do = s.base_diameter + (s.top_diameter - s.base_diameter) * (i + 0.5) / 8.0;
        const PoleProperties p = pole_properties(PoleSection{Do, s.wall, 12, 0.0});
        const double a = L - i * dz, c = L - (i + 1) * dz;
        expected += P * (a * a * a - c * c * c) / (3.0 * E * p.I);
        mass += s.rho * p.A * dz;
        EXPECT_NEAR((*b.designs)[static_cast<std::size_t>(i)].pole_diameter, Do, 1e-12) << i;
        // and its upper end's diameter, for the stresses there (the last segment's is the top's)
        EXPECT_NEAR((*b.designs)[static_cast<std::size_t>(i)].pole_diameter_top,
                    s.base_diameter + (s.top_diameter - s.base_diameter) * (i + 1.0) / s.segments, 1e-12) << i;
    }
    EXPECT_GT(expected, 0.05);
    EXPECT_NEAR(st.displacement[6 * top], expected, 1e-8 * expected);
    // the support takes the load and its moment about the base (the force ON the frame BY the ground)
    EXPECT_NEAR(st.reaction[0][0], -P, 1e-8 * P);
    EXPECT_NEAR(st.reaction[0][4], -P * L, 1e-8 * P * L);
    // under gravity, the one support carries the whole weight: the shaft's and the round cross-arm's, whose members
    // run from the shaft's axis to the tips
    const PoleProperties arm = pole_properties(PoleSection{s.arm_diameter, s.arm_wall, 0, 0.0});
    const double arm_mass = s.rho * (0.25 * pi * (s.arm_diameter * s.arm_diameter - std::pow(s.arm_diameter - 2.0 * s.arm_wall, 2))) *
                            s.arm_length;
    EXPECT_NEAR(arm_mass, s.rho * arm.A * s.arm_length, 1e-9 * arm_mass);
    EXPECT_NEAR(b.frame->total_mass(), mass + arm_mass, 1e-9 * mass);
    const FrameSolution w = b.frame->solve(std::vector<double>(b.frame->num_dofs(), 0.0), g);
    EXPECT_NEAR(w.reaction[0][2], (mass + arm_mass) * g, 1e-8 * mass * g);
    // a round pole uses the frame's circular section: its tip deflection is within (t/D)^2 of the mid-line value
    const PoleSpec r = rus_pole(0, 8);
    const Built rb = build(r);
    std::vector<double> rl(rb.frame->num_dofs(), 0.0);
    const std::size_t rtop = rb.frame->node_of_joint(rb.in.interface_joints[0]);
    rl[6 * rtop] = P;
    double round = 0.0;
    for (int i = 0; i < 8; ++i) {
        const double Do = r.base_diameter + (r.top_diameter - r.base_diameter) * (i + 0.5) / 8.0;
        const double a = L - i * dz, c = L - (i + 1) * dz;
        round += P * (a * a * a - c * c * c) / (3.0 * E * pole_properties(PoleSection{Do, r.wall, 0, 0.0}).I);
    }
    EXPECT_NEAR(rb.frame->solve(rl, 0.0).displacement[6 * rtop], round, 1e-3 * round);
}

TEST(PoleFrame, TheRUSExamplesWireLoadsGiveItsGroundlineShearAndMoment)
{
    // RUS Bulletin 1724E-205, Section 5, Example 1 (structure TUS-1): the transverse wire loads (kips) and their
    // heights above the groundline (ft); the bulletin totals them to 16.99 kips and 1373 ft-kips
    const double load[7] = {1.27, 3.28, 3.28, 3.28, 1.96, 1.96, 1.96};
    const double arm[7] = {96.75, 89.50, 79.50, 69.50, 89.50, 79.50, 69.50};
    const Built b = build(rus_pole());
    ASSERT_TRUE(b.frame);
    std::vector<double> loads(b.frame->num_dofs(), 0.0);
    for (int i = 0; i < 7; ++i) {
        // tied to the two shaft joints the height lies between, as FrameTower ties a pole's loads
        RigidLink(*b.frame, {{0.0, 0.0, arm[i] * foot}}, 2, &b.links).add_load({{0.0, load[i] * kip, 0.0}}, loads);
    }
    const FrameSolution st = b.frame->solve(loads, 0.0);
    EXPECT_NEAR(-st.reaction[0][1] / kip, 16.99, 0.005);
    // the moment about x of a force along y at height z is -z F: the ground returns +z F
    EXPECT_NEAR(st.reaction[0][3] / (kip * foot), 1373.0, 0.5);
    EXPECT_NEAR(st.reaction[0][0], 0.0, 1e-6);
    EXPECT_NEAR(st.reaction[0][4], 0.0, 1e-6);
    // and the base member's end forces are the same shear and moment
    const auto& f = st.element_force[0];
    EXPECT_NEAR(std::hypot(f[0], f[1]) / kip, 16.99, 0.005);
    EXPECT_NEAR(std::hypot(f[3], f[4]) / (kip * foot), 1373.0, 0.5);
}

TEST(PoleFrame, RefusesDimensionsThatAreNotAPole)
{
    FrameInputs in;
    std::vector<MemberDesign> d;
    auto refused = [&] (const PoleSpec& s, const std::string& part) {
        const std::string e = pole_frame(s, in, d);
        EXPECT_NE(e.find(part), std::string::npos) << "expected '" << part << "' in: " << e;
    };
    EXPECT_TRUE(pole_frame(rus_pole(), in, d).empty());
    { PoleSpec s = rus_pole(); s.top_diameter = 1.0; s.base_diameter = 0.5; refused(s, "at most the base diameter"); }
    { PoleSpec s = rus_pole(); s.arm_length = 0.2; refused(s, "must exceed the shaft's top diameter"); }
    { PoleSpec s = rus_pole(); s.segments = 0; refused(s, "at least one segment"); }
    { PoleSpec s = rus_pole(); s.sides = 6; refused(s, "8, 12 or 16 sides"); }
    { PoleSpec s = rus_pole(); s.arm_wall = 0.0; refused(s, "the cross-arm's tube"); }
    { PoleSpec s = rus_pole(); s.peak = -1.0; refused(s, "peak must be finite and >= 0"); }
    // a peak adds members at the top diameter
    PoleSpec p = rus_pole(12, 10);
    p.peak = 0.25 * p.arm_height;
    ASSERT_TRUE(pole_frame(p, in, d).empty());
    EXPECT_EQ(in.members.size(), 10u + 3u + 4u);
    EXPECT_NEAR(d[11].pole_diameter, p.top_diameter, 1e-15);
}

TEST(PoleTower, ItsDragNodesCarryTheShaftsFaceAndTheArmTube)
{
    TowerType t = pole_type();
    t.base_width = static_cast<Real>(30.0 * foot / 12.0); t.top_width = static_cast<Real>(12.0 * foot / 12.0);
    t.pole_wall = Real(0.008); t.peak = Real(0.0); t.segments = 40; t.arm_length = Real(4.0); t.arm_tube = {Real(0.2), Real(0.006)};
    ASSERT_TRUE(t.validate().empty()) << t.validate();
    const Real H = static_cast<Real>(97.0 * foot);
    const Tower tw("p", t, P3{{0.0, 0.0, 0.0}}, H, P3{{0.0, 1.0, 0.0}});
    ASSERT_EQ(tw.nodes().size(), 40u + static_cast<std::size_t>(TowerType::arm_segments));
    // RUS Bulletin 1724E-205 Example 1: the wind on the pole is 1.70 kips and 71 ft-kips, which is 10 psf on its face
    double force = 0.0, moment = 0.0;
    for (std::size_t i = 0; i < 40; ++i) {
        const MemberNode& n = tw.nodes()[i];
        EXPECT_EQ(n.diagonal_gain, Real(0.0));
        EXPECT_EQ(n.drag_coefficient, Real(1.0)) << "12 sides: shape factor 1.0";
        const double f = 10.0 * psf * static_cast<double>(n.drag_width) * static_cast<double>(n.length);
        force += f;
        moment += f * static_cast<double>(n.pos[2]);
    }
    EXPECT_NEAR(force / kip, 1.70, 0.005);
    EXPECT_NEAR(moment / (kip * foot), 71.0, 0.5);
    // the cross-arm: a round tube, its two parts outside the shaft, on the arm's axis
    double arm = 0.0;
    for (std::size_t i = 40; i < tw.nodes().size(); ++i) {
        const MemberNode& n = tw.nodes()[i];
        EXPECT_EQ(n.drag_width, Real(0.2));
        EXPECT_EQ(n.drag_coefficient, Real(1.0));
        EXPECT_NEAR(static_cast<double>(n.pos[2]), static_cast<double>(H), 1e-5);
        EXPECT_GT(std::abs(static_cast<double>(n.pos[1])), 0.5 * static_cast<double>(t.top_width));
        EXPECT_LT(std::abs(static_cast<double>(n.pos[1])), 2.0);
        EXPECT_EQ(n.axis[1], Real(1.0));
        arm += static_cast<double>(n.length);
    }
    EXPECT_NEAR(arm, 4.0 - static_cast<double>(t.top_width), 1e-5);
    EXPECT_LT(tw.nodes()[40].pos[1], tw.nodes().back().pos[1]) << "from one tip to the other";
    // an 8-sided shaft has the shape factor 1.4; a given drag_coefficient replaces it
    t.pole_sides = 8; t.pole_wall = Real(0.012);
    ASSERT_TRUE(t.validate().empty()) << t.validate();
    EXPECT_NEAR(static_cast<double>(Tower("p", t, P3{{0.0, 0.0, 0.0}}, H, P3{{0.0, 1.0, 0.0}}).nodes()[0].drag_coefficient), 1.4, 1e-6);
    t.drag_coefficient = Real(1.1);
    EXPECT_NEAR(static_cast<double>(Tower("p", t, P3{{0.0, 0.0, 0.0}}, H, P3{{0.0, 1.0, 0.0}}).nodes()[0].drag_coefficient), 1.1, 1e-6);
}

TEST(PoleTower, ItStandsOnOneFoundation)
{
    TowerType type = pole_type();
    ASSERT_TRUE(type.validate().empty()) << type.validate();
    Tower tw = standing(type);
    const Built b = build(spec_of(type, 24.0));
    FrameTower ft(tw, b.frame, g, b.designs, "the pole", b.links);
    const std::vector<Real> fd = steady_drag(tw);
    tw.set_loads(fd);
    tw.set_line_loads(pulls, tw.attachments());
    // the applied loads and their moment about the base centre
    std::array<double,3> F{{0, 0, 0}}, M{{0, 0, 0}};
    auto add = [&] (const std::array<double,3>& r, const std::array<double,3>& f) {
        for (std::size_t d = 0; d < 3; ++d) { F[d] += f[d]; }
        M[0] += r[1] * f[2] - r[2] * f[1];
        M[1] += r[2] * f[0] - r[0] * f[2];
        M[2] += r[0] * f[1] - r[1] * f[0];
    };
    for (std::size_t i = 0; i < tw.nodes().size(); ++i) {
        const auto& p = tw.nodes()[i].pos;
        add({{p[0] - 100.0, p[1] - 200.0, p[2] - 50.0}}, {{fd[3 * i], fd[3 * i + 1], fd[3 * i + 2]}});
    }
    for (std::size_t a = 0; a < 2; ++a) {
        const auto& p = tw.attachments()[a];
        add({{p[0] - 100.0, p[1] - 200.0, p[2] - 50.0}}, {{pulls[a][0], pulls[a][1], pulls[a][2]}});
    }
    const double weight = ft.mass() * g;
    ASSERT_GT(weight, 1.0e4);
    auto expect_loads = [&] (const FoundationLoad& L, double rel) {
        for (std::size_t d = 0; d < 3; ++d) {
            EXPECT_NEAR(static_cast<double>(L.force[d]), F[d], rel * 2.0e4 + tol * 2.0e4) << d;
            EXPECT_NEAR(static_cast<double>(L.moment[d]), M[d], rel * 3.0e5 + tol * 3.0e5) << d;
        }
        EXPECT_TRUE(L.single_base);
        // one foundation under the whole weight (four times this would be a lattice's legs summed)
        EXPECT_NEAR(static_cast<double>(L.vertical), weight - F[2], rel * weight + tol * weight);
        EXPECT_NEAR(static_cast<double>(L.max_compression), weight - F[2], rel * weight + tol * weight);
        EXPECT_EQ(L.max_uplift, Real(0.0));
        for (const Real leg : L.legs) { EXPECT_EQ(leg, Real(0.0)); }
        EXPECT_NEAR(static_cast<double>(L.overturning), std::hypot(M[0], M[1]), rel * 3.0e5 + tol * 3.0e5);
        EXPECT_NEAR(static_cast<double>(L.shear), std::hypot(F[0], F[1]), rel * 2.0e4 + tol * 2.0e4);
    };
    FoundationLoad L;
    ASSERT_TRUE(ft.foundation(tw, L));
    ASSERT_GT(std::hypot(M[0], M[1]), 1.0e5) << "the loads must overturn the pole: the check is not vacuous";
    expect_loads(L, 1e-9);
    EXPECT_FALSE(L.over_allowable) << "no allowable is given";
    // settled under the same loads
    const double h = 1.0 / (20.0 * static_cast<double>(ft.frequency()));
    for (int n = 0; n < 2000; ++n) { ft.step(static_cast<Real>(h), fd, pulls); }
    ASSERT_TRUE(ft.foundation(tw, L));
    expect_loads(L, 1e-5);
    // the overturning moment against its allowable
    for (const double factor : {0.99, 1.01}) {
        TowerType held = type;
        held.allowable_overturning = static_cast<Real>(factor * std::hypot(M[0], M[1]));
        Tower hw = standing(held);
        hw.set_loads(fd);
        hw.set_line_loads(pulls, hw.attachments());
        const FrameTower hf(hw, b.frame, g, b.designs, "the pole", b.links);
        FoundationLoad H;
        ASSERT_TRUE(hf.foundation(hw, H));
        EXPECT_EQ(H.over_allowable, factor < 1.0) << factor;
    }
}

TEST(PoleTower, ALoadOffItsAxesKeepsItsWholeMoment)
{
    // another line's attachments on the pole (conductors.share_towers): on the cross-arm near the shaft, beside the
    // shaft below the cross-arm, and off the cross-arm along the line. Two joints carry no moment about their own
    // line as forces: without the joints' moments the first loses the shaft's torsion with fine segments (its
    // nearest joints are then the shaft's), the second all of it and the third its moment about the cross-arm
    const std::vector<std::array<double,3>> at{{{0.0, 0.5, 24.0}}, {{0.0, 2.0, 19.0}}, {{1.0, 0.0, 24.0}}};
    const std::array<double,3> F{{1.0e4, 2.0e3, -8.0e3}};
    for (const int segments : {10, 80}) {
        TowerType type = pole_type();
        type.segments = segments;
        ASSERT_TRUE(type.validate().empty()) << type.validate();
        const Built b = build(spec_of(type, 24.0));
        for (std::size_t q = 0; q < at.size(); ++q) {
            Tower tw("p1", type, P3{{100.0, 200.0, 50.0}}, Real(24.0), P3{{0.0, 1.0, 0.0}});
            tw.add_attachment(P3{{static_cast<Real>(100.0 + at[q][0]), static_cast<Real>(200.0 + at[q][1]), static_cast<Real>(50.0 + at[q][2])}});
            FrameTower model(tw, b.frame, g, b.designs, "the pole", b.links);
            tw.set_loads(std::vector<Real>(3 * tw.nodes().size(), Real(0.0)));
            tw.set_line_loads({{{static_cast<Real>(F[0]), static_cast<Real>(F[1]), static_cast<Real>(F[2])}}}, tw.attachments());
            FoundationLoad L;
            ASSERT_TRUE(model.foundation(tw, L));
            const std::array<double,3> M{{at[q][1] * F[2] - at[q][2] * F[1], at[q][2] * F[0] - at[q][0] * F[2], at[q][0] * F[1] - at[q][1] * F[0]}};
            for (std::size_t d = 0; d < 3; ++d) {
                EXPECT_NEAR(static_cast<double>(L.force[d]), F[d], (1e-9 + tol) * 1.0e4) << segments << " " << q << " " << d;
                EXPECT_NEAR(static_cast<double>(L.moment[d]), M[d], (1e-9 + tol) * 2.4e5) << segments << " " << q << " " << d;
            }
            if (q == 0) {
                // the load on the cross-arm, 0.5 m from the shaft, bends the arm at its root: 0.5 m times the force
                // across the arm, hypot(1e4, 8e3) N, on the tube 0.25 m by 8 mm (I = pi D^3 t / 8, D = 0.242 m)
                const double I_arm = pi * 0.242 * 0.242 * 0.242 * 0.008 / 8.0;
                const double hand = 0.5 * std::hypot(F[0], F[2]) * 0.125 / I_arm / Fy;
                EXPECT_NEAR(hand, 0.0401, 0.0005);
                double arm = 0.0;
                const auto checks = model.member_checks(tw);
                for (std::size_t m = 0; m < checks.size(); ++m) {
                    if ((*b.designs)[m].pole_diameter == 0.25) { arm = std::max(arm, checks[m].utilisation); }
                }
                // (with the arm's own weight, which alone gives a third of this)
                EXPECT_GT(arm, 0.9 * hand) << segments;
                EXPECT_LT(arm, 1.5 * hand) << segments;
            }
        }
        // the point on the cross-arm is tied to the ends of the arm's member, so the arm carries its load
        const std::vector<std::size_t> ends = nearest_member_nodes(*b.frame, at[0]);
        ASSERT_EQ(ends.size(), 2u);
        for (const std::size_t n : ends) {
            EXPECT_NEAR(b.frame->node_position(n)[2], 24.0, 1e-12) << segments;
            EXPECT_NEAR(b.frame->node_position(n)[0], 0.0, 1e-12) << segments;
        }
        // the link does no work: the force times the point's motion is the nodes' loads times theirs, for any motion
        for (std::size_t q = 0; q < at.size(); ++q) {
            const std::vector<std::size_t> tie = nearest_member_nodes(*b.frame, at[q]);
            const RigidLink link(*b.frame, at[q], 2, &tie, true);
            std::vector<double> loads(b.frame->num_dofs(), 0.0), u(b.frame->num_dofs(), 0.0);
            link.add_load(F, loads);
            for (std::size_t i = 0; i < u.size(); ++i) { u[i] = 1.0e-3 * std::sin(1.7 * static_cast<double>(i) + 0.3 * static_cast<double>(q)); }
            const std::array<double,3> x = link.motion(u);
            double work = 0.0;
            for (std::size_t i = 0; i < u.size(); ++i) { work += loads[i] * u[i]; }
            EXPECT_NEAR(F[0] * x[0] + F[1] * x[1] + F[2] * x[2], work, 1e-9) << segments << " " << q;
            // without the joints' moments the same two joints lose a part of the moment (the check is not vacuous);
            // the point on the cross-arm's axis has none about that axis to lose
            std::vector<double> bare(b.frame->num_dofs(), 0.0);
            RigidLink(*b.frame, at[q], 2, &tie).add_load(F, bare);
            double lost = 0.0;
            for (std::size_t i = 0; i < bare.size(); ++i) { lost = std::max(lost, std::abs(bare[i] - loads[i])); }
            if (q > 0) { EXPECT_GT(lost, 100.0) << segments << " " << q; }
            else { EXPECT_LT(lost, 1e-9) << segments; }
        }
    }
}

TEST(PoleTower, ItsMembersAreCheckedInBending)
{
    const TowerType type = pole_type();
    Tower tw = standing(type);
    const Built b = build(spec_of(type, 24.0));
    FrameTower ft(tw, b.frame, g, b.designs, "the pole", b.links);
    ASSERT_TRUE(ft.has_member_checks());
    // a horizontal pull along the line at each tip of the cross-arm: the shaft bends, the arm's two sides bend alike
    const std::vector<std::array<Real,3>> pull{{{Real(2.0e4), 0.0, 0.0}}, {{Real(2.0e4), 0.0, 0.0}}};
    tw.set_loads(std::vector<Real>(3 * tw.nodes().size(), Real(0.0)));
    tw.set_line_loads(pull, tw.attachments());
    const auto checks = ft.member_checks(tw);
    ASSERT_EQ(checks.size(), b.designs->size());
    // the frame's static solution under the same loads and the weight
    std::vector<double> loads(b.frame->num_dofs(), 0.0);
    for (const double y : {-3.0, 3.0}) { RigidLink(*b.frame, {{0.0, y, 24.0}}, 2, &b.links).add_load({{2.0e4, 0.0, 0.0}}, loads); }
    const FrameSolution st = b.frame->solve(loads, g);
    const auto expected = check_members(*b.frame, *b.designs, st.element_force, {});
    std::size_t worst = 0;
    for (std::size_t m = 0; m < checks.size(); ++m) {
        EXPECT_NEAR(checks[m].utilisation, expected[m].utilisation, tol + 1e-9) << m;
        EXPECT_EQ(checks[m].role, MemberRole::Pole);
        if (checks[m].utilisation > checks[worst].utilisation) { worst = m; }
    }
    // the hand value at the base: M = 4e4 N x 24 m on the section at the first segment's mid-height
    const PoleSection base{(*b.designs)[0].pole_diameter, 0.01, 12, 0.0};
    const PoleProperties p = pole_properties(base);
    EXPECT_NEAR(base.diameter, 0.9 - 0.5 * 0.05, 1e-6);
    bool thin = false;
    const double Fa = pole_compression_stress(base, 0.0, Fy, E, thin);
    const double bending = 4.0e4 * 24.0 * p.c / p.I / Fa;
    const double axial = ft.mass() * g / p.A / Fa;
    EXPECT_GT(bending, 0.2);
    EXPECT_NEAR(checks[0].utilisation, bending + axial, 1e-3 * bending) << "bending with the weight's compression";
    // a tapered shaft need not govern at its base; the arm's inner members carry 2e4 N x 3 m less the shaft's half width
    const std::size_t inner = checks.size() - 4;
    const PoleProperties a = pole_properties(PoleSection{0.25, 0.008, 0, 0.0});
    const double arm_bending = 2.0e4 * (3.0 - 0.0) * a.c / a.I / Fy;
    EXPECT_NEAR(checks[inner].utilisation, arm_bending, 0.03 * arm_bending) << "the arm bends about z; its own weight bends it about x";
    EXPECT_GT(checks[worst].utilisation, 0.2);
    // heated to 600 C the same loads use more of the weaker steel
    ft.set_temperature(std::vector<double>(b.designs->size(), 600.0));
    const auto hot = ft.member_checks(tw);
    EXPECT_GT(hot[0].utilisation, checks[0].utilisation / 0.47 - 1e-6);
}

TEST(PoleTower, RefusesAFrameThatIsNotAPolesAndAPoleForALattice)
{
    const TowerType type = pole_type();
    const Tower tw = standing(type);
    // a four-legged frame of the same height under a pole type
    LatticeSpec s;
    s.base_width = 0.9; s.top_width = 0.4; s.arm_height = 24.0; s.arm_length = 6.0; s.arm_depth = 0.25; s.peak = 2.0;
    s.panels = 12; s.leg_b = 0.1; s.leg_t = 0.01; s.brace_b = 0.06; s.brace_t = 0.006;
    FrameInputs in;
    std::vector<MemberDesign> d;
    ASSERT_TRUE(lattice_frame(s, in, d).empty());
    std::string err;
    const std::shared_ptr<const Frame> lattice = Frame::create(in, err);
    ASSERT_TRUE(lattice) << err;
    const std::string four = erf_gtest::abort_message([&] { FrameTower ft(tw, lattice, g); });
    EXPECT_NE(four.find("has 4 supports; a pole stands on one"), std::string::npos) << four;
    // a pole's frame under a lattice type
    TowerType lt;
    lt.name = "lattice";
    lt.base_width = 3.0; lt.top_width = 0.4; lt.solidity = 0.2; lt.arm_length = 6.0; lt.arm_depth = 0.25; lt.peak = 2.0;
    lt.frame_panels = 12; lt.leg_angle = {Real(0.1), Real(0.01)}; lt.brace_angle = {Real(0.06), Real(0.006)};
    const Tower lw = standing(lt);
    const Built b = build(spec_of(type, 24.0));
    const std::string one = erf_gtest::abort_message([&] { FrameTower ft(lw, b.frame, g); });
    EXPECT_NE(one.find("has 1 supports; a lattice tower stands on four legs"), std::string::npos) << one;
    // a pole whose one support is not fixed in every direction
    FrameInputs loose = b.in;
    loose.supports[0].fixed[4] = false;
    const std::shared_ptr<const Frame> pinned = Frame::create(loose, err);
    // (a pole free to turn at its one support is a mechanism: the frame itself refuses it where its factorisation
    // finds that, and the tower refuses it by name where round-off lets the frame through)
    if (pinned) {
        const std::string pin = erf_gtest::abort_message([&] { FrameTower ft(tw, pinned, g); });
        EXPECT_NE(pin.find("fixed in all six directions"), std::string::npos) << pin;
    } else {
        EXPECT_NE(err.find("the frame is a mechanism"), std::string::npos) << err;
    }
}

TEST(TowerType, APolesKeysAreChecked)
{
    auto refused = [] (const TowerType& t, const std::string& part) {
        const std::string e = t.validate();
        EXPECT_NE(e.find(part), std::string::npos) << "expected '" << part << "' in: " << e;
    };
    const TowerType ok = pole_type();
    EXPECT_TRUE(ok.validate().empty()) << ok.validate();
    EXPECT_TRUE(ok.is_pole());
    EXPECT_TRUE(ok.has_frame());
    EXPECT_TRUE(ok.moves());
    EXPECT_EQ(ok.arm_face(), Real(0.25));
    EXPECT_EQ(ok.force_coefficient(), Real(1.0));
    // one section per segment: (0.9 - 0.4) / segments must be at most 0.3 x 0.4, so 5 segments and no fewer
    { TowerType t = ok; t.segments = 4; refused(t, "conductors.pole.segments = 4 is too few for the shaft's taper"); refused(t, "give at least 5 segments"); }
    { TowerType t = ok; t.segments = 5; EXPECT_TRUE(t.validate().empty()) << t.validate(); }
    { TowerType t = ok; t.segments = 1; t.base_width = t.top_width; EXPECT_TRUE(t.validate().empty()) << t.validate(); }
    { TowerType t = ok; t.structure = "tube"; refused(t, "structure must be lattice, pole, concrete_pole, wood_pole or wood_h_frame, not 'tube'"); }
    // the keys of a lattice tower and of a one-mode tower
    { TowerType t = ok; t.solidity = Real(0.2); refused(t, "conductors.pole.solidity is not given with conductors.pole.structure = pole"); }
    { TowerType t = ok; t.frame_panels = 6; refused(t, "frame_panels is not given with"); }
    { TowerType t = ok; t.frame_file = "f.dat"; refused(t, "frame_file is not given with"); }
    { TowerType t = ok; t.member_file = "m.dat"; refused(t, "member_file is not given with"); }
    { TowerType t = ok; t.leg_angle = {Real(0.1), Real(0.01)}; refused(t, "leg_angle is not given with"); }
    { TowerType t = ok; t.brace_angle = {Real(0.1), Real(0.01)}; refused(t, "brace_angle is not given with"); }
    { TowerType t = ok; t.bracing = "single"; refused(t, "bracing is not given with"); }
    { TowerType t = ok; t.leg_spacing = Real(1.0); refused(t, "leg_spacing is not given with"); }
    { TowerType t = ok; t.allowable_uplift = Real(1.0e5); refused(t, "allowable_uplift is not given with"); }
    { TowerType t = ok; t.allowable_compression = Real(1.0e5); refused(t, "allowable_compression is not given with"); }
    { TowerType t = ok; t.frequency = Real(1.0); refused(t, "frequency is not given with"); }
    { TowerType t = ok; t.frequency_given = true; refused(t, "frequency is not given with"); }
    { TowerType t = ok; t.weight = Real(1.0e4); refused(t, "weight is not given with"); }
    { TowerType t = ok; t.foundation_rotational_stiffness = Real(1.0e9); refused(t, "foundation_rotational_stiffness is not given with"); }
    { TowerType t = ok; t.foundation_lateral_stiffness = Real(1.0e8); refused(t, "foundation_lateral_stiffness is not given with"); }
    { TowerType t = ok; t.angle_axes_given = true; refused(t, "angle_principal_axes is not given with"); }
    { TowerType t = ok; t.diagonal_given = true; refused(t, "diagonal_wind_factor is not given with"); }
    { TowerType t = ok; t.arm_depth = Real(0.3); refused(t, "arm_depth is not given with"); }
    { TowerType t = ok; t.arm_outside_shaft = false; refused(t, "arm_outside_shaft = false is not given with"); }
    // the pole's own keys
    { TowerType t = ok; t.pole_wall = Real(0.0); refused(t, "pole_wall must be finite and positive"); }
    { TowerType t = ok; t.pole_sides = 6; refused(t, "0 (round), 8, 12 or 16 sides"); }
    { TowerType t = ok; t.pole_bend_radius = Real(0.05); refused(t, "bend radius in [0, 4 t]"); }
    { TowerType t = ok; t.pole_bend_radius = Real(-0.01); refused(t, "pole_bend_radius must be finite and >= 0"); }
    { TowerType t = ok; t.top_width = Real(1.0); refused(t, "top_width must be finite, positive and at most base_width"); }
    { TowerType t = ok; t.arm_tube.clear(); refused(t, "arm_tube needs two values"); }
    { TowerType t = ok; t.arm_tube = {Real(0.25)}; refused(t, "arm_tube needs two values"); }
    { TowerType t = ok; t.arm_tube = {Real(0.25), Real(0.0)}; refused(t, "conductors.pole.arm_tube needs a wall thickness"); }
    { TowerType t = ok; t.arm_tube = {Real(0.5), Real(0.008)}; refused(t, "arm_tube's diameter must be at most top_width"); }
    { TowerType t = ok; t.arm_tube = {Real(0.25), Real(0.001)}; refused(t, "arm_tube's wall is too thin"); }
    { TowerType t = ok; t.arm_length = Real(0.3); refused(t, "arm_length must be finite and exceed top_width"); }
    { TowerType t = ok; t.segments = 0; refused(t, "segments must be in [1, 200]"); }
    { TowerType t = ok; t.damping_ratio = Real(0.0); refused(t, "damping_ratio must be in (0, 1)"); }
    { TowerType t = ok; t.allowable_overturning = Real(-1.0); refused(t, "allowable_overturning must be finite and >= 0"); }
    { TowerType t = ok; t.steel_temperature = Real(1200.0); refused(t, "below 1200"); }
    // 12 sides, 0.9 m, 10 mm: (w/t) sqrt(Fy/E) = 0.268 * 88 * 0.0473 = 1.12; at 3 mm it is 3.8, beyond eq (5.2-9)'s 2.20
    { TowerType t = ok; t.pole_wall = Real(0.003); refused(t, "pole_wall is too thin for the shaft's diameter"); }
    // a round shaft of 0.9 m needs D/t <= 0.414 E/Fy = 185: 4 mm gives 225
    { TowerType t = ok; t.pole_sides = 0; t.pole_wall = Real(0.004); refused(t, "a round tube up to D/t = 0.414 E/Fy"); }
    { TowerType t = ok; t.pole_sides = 0; t.pole_wall = Real(0.006); EXPECT_TRUE(t.validate().empty()) << t.validate(); }
    // 16 sides have no shape factor in RUS Bulletin 1724E-204
    { TowerType t = ok; t.pole_sides = 16; refused(t, "drag_coefficient is needed with conductors.pole.pole_sides = 16"); }
    { TowerType t = ok; t.pole_sides = 16; t.drag_coefficient = Real(0.9); EXPECT_TRUE(t.validate().empty()) << t.validate(); }
    // a pole's keys on a lattice tower
    TowerType lattice;
    lattice.name = "lat";
    lattice.base_width = 6.0; lattice.top_width = 1.5; lattice.solidity = 0.2; lattice.arm_length = 12.0;
    ASSERT_TRUE(lattice.validate().empty()) << lattice.validate();
    EXPECT_FALSE(lattice.is_pole());
    { TowerType t = lattice; t.pole_wall = Real(0.01); refused(t, "pole_wall needs conductors.lat.structure = pole"); }
    { TowerType t = lattice; t.pole_sides = 12; refused(t, "pole_sides needs conductors.lat.structure = pole"); }
    { TowerType t = lattice; t.pole_bend_radius = Real(0.01); refused(t, "pole_bend_radius needs conductors.lat.structure = pole"); }
    { TowerType t = lattice; t.arm_tube = {Real(0.2), Real(0.01)}; refused(t, "arm_tube needs conductors.lat.structure = pole"); }
    { TowerType t = lattice; t.allowable_overturning = Real(1.0e6); refused(t, "allowable_overturning needs conductors.lat.structure = pole"); }
    { TowerType t = lattice; t.structure = "lattice"; EXPECT_TRUE(t.validate().empty()) << t.validate(); }
}

TEST(PoleThermal, ItsHeatedSectionIsTheTubes)
{
    const PoleSpec s = rus_pole(12, 4);
    const Built b = build(s);
    erf_conductors::MemberSection sec;
    std::string err;
    ASSERT_TRUE(erf_conductors::member_section(b.in, b.designs.get(), 0, sec, err)) << err;
    const double Do = (*b.designs)[0].pole_diameter;
    const PoleProperties p = pole_properties(PoleSection{Do, s.wall, 12, 0.0});
    EXPECT_NEAR(sec.area, p.A, 1e-15);
    EXPECT_NEAR(sec.perimeter, 12.0 * Do * std::tan(pi / 12.0), 1e-12);
    // the mean projected width of the outline: its perimeter over pi, 2.35 % above the width across the flats
    EXPECT_NEAR(sec.width, 12.0 * Do * std::tan(pi / 12.0) / pi, 1e-12);
    EXPECT_NEAR(sec.width, 1.0235 * Do, 1e-4 * Do);
    // the section factor of a thin tube heated from outside is close to 1 / t
    EXPECT_NEAR(sec.perimeter / sec.area, 1.0 / s.wall, 0.02 / s.wall);
    // the round cross-arm
    const std::size_t arm = b.in.members.size() - 1;
    ASSERT_TRUE(erf_conductors::member_section(b.in, b.designs.get(), arm, sec, err)) << err;
    EXPECT_NEAR(sec.perimeter, pi * s.arm_diameter, 1e-12);
    EXPECT_NEAR(sec.width, s.arm_diameter, 1e-12);
    EXPECT_NEAR(sec.area, pi * (s.arm_diameter - s.arm_wall) * s.arm_wall, 1e-12);
    // without the design data a polygon's frame section is arbitrary, which has no perimeter
    EXPECT_FALSE(erf_conductors::member_section(b.in, nullptr, 0, sec, err));
}

TEST(PoleCapacity, TheOverturningKindIsTheLastOne)
{
    using erf_conductors::ComponentKind;
    EXPECT_STREQ(erf_conductors::kind_name(ComponentKind::FootingOverturning), "footing_overturning");
    // checkpoints hold the kinds as numbers: the earlier six keep theirs
    EXPECT_EQ(static_cast<int>(ComponentKind::Conductor), 0);
    EXPECT_EQ(static_cast<int>(ComponentKind::Member), 5);
    EXPECT_EQ(static_cast<int>(ComponentKind::FootingOverturning), 6);
}
