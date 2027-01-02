// A prestressed concrete pole as a tower (conductors.<type>.structure = concrete_pole): its section's strength, whole
// and heated (ERF_ConcreteChecks.H), its generated frame (ERF_ConcretePoleFrame.H), the frame after spalling and
// the heating of its wall (ERF_ConcreteHeat.H).
//
// ConcreteChecks.TheMomentsAreThePCIGuides: the ultimate moments (times the guide's factor of 0.90) and the cracking
//   moments of Example 1 in Appendix G of the PCI guide for prestressed concrete poles (PCI Journal 42(6), 1997) at
//   twelve heights, within 9 % and 6 %. The guide does not give the strands' depth; 1.2 in is taken.
// ConcreteChecks.AHeatedSectionIsTheStripSum: cold and with a spalled, unevenly heated wall, the ultimate moment is
//   the one of an independent strip integration in Python.
// ConcreteChecks.TheStrengthCurves: points of NIST TN 1681's Fig. 4.13 (equations) and Fig. 4.15 (read values), and the strands'
//   strength after cooling against the mean losses Myers and Bailey (2009) measured.
// ConcreteChecks.TheUtilisationAddsBendingAndAxialForce: M / M_n + N / N_n at each end's own strength; over the cracking
//   moment the member is flagged; forces that are not finite give a utilisation that is not.
// ConcretePoleFrame.ItIsAHollowCantilever: tip deflection, mass, members' roles, ultimate and cracking moments and the refusals.
// ConcretePoleTower.ASpalledFrameIsSofterAndAsHeavy: set_reduction() takes the depth off the outer face.
// ConcreteWall.ItFollowsTheReferenceSolution: 100 kW/m^2 for 120 s and cooling to 1200 s, against a fine-mesh BDF solution.
// ConcreteWall.ItConservesHeat: the wall's heat content rises by what the face takes in.
// ConcreteWall.ItSpallsOnce: at the trigger temperature the cover goes, the strands are bared, and nothing more falls.
// ConcreteHeat.ItChecksTheHeatedPole: the class steps the walls and the cross-arm, hands the checks the heated strength,
//   rebuilds the spalled frame, and comes back from a checkpoint to the bit; a damaged checkpoint is refused.
// ConcreteHeat.TheStrandsRecoverInPart: bared strands are weakest while hot; cooled, they keep their peak's residual strength,
//   the concrete stays as weak as at its peak, and a restart from the cooling gives the same.
// ConcreteHeat.ASlimPoleDoesNotFailByCooling: the prestress the strands lost while hot does not come back.
// ConcreteHeat.AShorterFireCanLeaveAWeakerPole: the strength left after 5 and 15 minutes of fire and cooling, against a separate
//   Python calculation.
// TowerType.AConcretePolesKeysAreChecked: every key out of range and every other structure's key.

#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

#include <gtest/gtest.h>

#include "ERF_ConcreteChecks.H"
#include "ERF_ConcreteHeat.H"
#include "ERF_ConcretePoleFrame.H"
#include "ERF_FrameTower.H"
#include "ERF_GTestTempDir.H"
#include "ERF_GTestThrowOnAbort.H"

using amrex::Real;
using namespace erf_towers;
using namespace erf_conductors;
using P3 = std::array<Real,3>;

namespace {

constexpr double g = 9.80665;
constexpr double pi = 3.14159265358979323846;
constexpr double inch = 0.0254, psi = 6894.757293168, lb = 4.4482216152605, ftkip = 1355.8179483;
constexpr double held = (std::is_same<Real, float>::value) ? 1.0e-5 : 0.0;

/** The PCI guide's Example 1: 9000 psi, 16 half-inch 270 ksi strands at 14,272 lb each. */
ConcreteMaterial pci ()
{
    ConcreteMaterial m;
    m.strength = 9000.0 * psi; m.modulus = 3.73e10;
    m.strands = 16; m.strand_area = 0.153 * inch * inch; m.strand_strength = 270.0e3 * psi;
    m.prestress = 14272.0 * lb / m.strand_area; m.strand_depth = 1.2 * inch;
    return m;
}

ConcreteMaterial si ()
{
    ConcreteMaterial m;
    m.strength = 62.05e6; m.modulus = 3.73e10;
    m.strands = 16; m.strand_area = 9.871e-5; m.strand_strength = 1.862e9; m.prestress = 6.43e8; m.strand_depth = 0.03048;
    return m;
}

ConcreteHeatSettings heating (double spall_depth, double spall_temperature)
{
    ConcreteHeatSettings h;
    h.material = si();
    h.material.strand_depth = 0.025;
    h.spall_depth = spall_depth;
    h.spall_temperature = spall_temperature;
    return h;
}

TowerType concrete_type ()
{
    TowerType t;
    t.name = "spun";
    t.structure = "concrete_pole";
    t.base_width = Real(0.40); t.top_width = Real(0.22);
    t.arm_length = Real(3.0); t.arm_tube = {Real(0.15), Real(0.006)}; t.peak = Real(0.5);
    t.segments = 10;
    t.damping_ratio = Real(0.05);
    t.concrete_strength = Real(6.2e7); t.concrete_modulus = Real(3.7e10);
    t.concrete_wall = {Real(0.07), Real(0.06)};
    t.strand_count = 12; t.strand_area = Real(5.484e-5); t.strand_strength = Real(1.862e9);
    t.strand_prestress = Real(1.0e9); t.strand_depth = Real(0.03);
    return t;
}

ConcretePoleSpec spec_of (const TowerType& t, double H)
{
    ConcretePoleSpec s;
    s.base_diameter = static_cast<double>(t.base_width); s.top_diameter = static_cast<double>(t.top_width);
    s.base_wall = static_cast<double>(t.wall_base()); s.top_wall = static_cast<double>(t.wall_top());
    s.arm_height = H; s.arm_length = static_cast<double>(t.arm_length);
    s.arm_diameter = static_cast<double>(t.arm_tube[0]); s.arm_wall = static_cast<double>(t.arm_tube[1]);
    s.arm_yield = 3.45e8; s.peak = static_cast<double>(t.peak); s.segments = t.segments;
    s.density = static_cast<double>(t.concrete_density);
    s.material.strength = static_cast<double>(t.concrete_strength); s.material.modulus = static_cast<double>(t.concrete_modulus);
    s.material.strands = t.strand_count; s.material.strand_area = static_cast<double>(t.strand_area);
    s.material.strand_strength = static_cast<double>(t.strand_strength); s.material.prestress = static_cast<double>(t.strand_prestress);
    s.material.strand_depth = static_cast<double>(t.strand_depth);
    return s;
}

struct Built
{
    std::shared_ptr<const Frame> frame;
    std::shared_ptr<const std::vector<MemberDesign>> designs;
    std::vector<std::size_t> links;
};

Built build (const ConcretePoleSpec& s)
{
    Built b;
    FrameInputs in;
    std::vector<MemberDesign> d;
    std::vector<int> joints;
    std::string err = concrete_pole_frame(s, in, d, &joints);
    EXPECT_TRUE(err.empty()) << err;
    b.frame = Frame::create(in, err);
    EXPECT_TRUE(b.frame) << err;
    b.designs = std::make_shared<const std::vector<MemberDesign>>(d);
    for (const int id : joints) { b.links.push_back(b.frame->node_of_joint(id)); }
    return b;
}

Tower standing (const TowerType& t, Real H)
{
    Tower tw("c1", t, P3{{100.0, 200.0, 50.0}}, H, P3{{0.0, 1.0, 0.0}});
    tw.add_attachment(P3{{100.0, static_cast<Real>(200.0 - 0.5 * t.arm_length), static_cast<Real>(50.0 + H)}});
    tw.add_attachment(P3{{100.0, static_cast<Real>(200.0 + 0.5 * t.arm_length), static_cast<Real>(50.0 + H)}});
    return tw;
}

double content (const ConcreteWall& w)
{
    double H = 0.0;
    for (std::size_t i = 0; i < w.kept; ++i) { H += pi * (w.edge[i+1] * w.edge[i+1] - w.edge[i] * w.edge[i]) * concrete_enthalpy(w.T[i]); }
    return H;
}

} // namespace

TEST(ConcreteChecks, TheMomentsAreThePCIGuides)
{
    // height is not needed: outside and inside diameter (in), cracking and ultimate moment (ft-kips)
    const double rows[12][4] = {{11.2, 6.2, 43, 76}, {12.9, 7.7, 53, 100}, {14.9, 9.4, 68, 142}, {16.8, 11.1, 83, 184},
                                {18.6, 12.7, 96, 222}, {19.2, 13.2, 103, 245}, {19.9, 13.8, 109, 261}, {20.4, 14.3, 114, 276},
                                {20.7, 14.6, 115, 279}, {22.9, 16.5, 140, 347}, {25.0, 18.4, 164, 406}, {27.2, 20.3, 191, 466}};
    const ConcreteMaterial m = pci();
    ASSERT_TRUE(m.validate().empty()) << m.validate();
    double sum = 0.0;
    for (const auto& r : rows) {
        const ConcreteSection s{r[0] * inch, 0.5 * (r[0] - r[1]) * inch};
        const double ratio = 0.90 * concrete_moment_capacity(m, s, ConcreteDamage()) / (r[3] * ftkip);
        EXPECT_GT(ratio, 0.98) << r[0];
        EXPECT_LT(ratio, 1.09) << r[0];
        sum += ratio / 12.0;
        const double crack = concrete_cracking_moment(m, s) / (r[2] * ftkip);
        EXPECT_GT(crack, 0.94) << r[0];
        EXPECT_LT(crack, 1.0) << r[0];
    }
    EXPECT_NEAR(sum, 1.04, 0.01);
    EXPECT_NEAR(concrete_block_ratio(4000.0 * psi), 0.85, 1e-12);
    EXPECT_NEAR(concrete_block_ratio(6000.0 * psi), 0.75, 1e-12);
    EXPECT_NEAR(concrete_block_ratio(9000.0 * psi), 0.65, 1e-12);
    EXPECT_NEAR(concrete_block_ratio(3000.0 * psi), 0.85, 1e-12);
}

TEST(ConcreteChecks, AHeatedSectionIsTheStripSum)
{
    const ConcreteSection s{0.69088, 0.08763};
    double c = 0.0;
    const double cold = concrete_moment_capacity(si(), s, ConcreteDamage(), &c);
    EXPECT_NEAR(cold, 703183.3, 2e-4 * 703183.3);
    EXPECT_NEAR(c, 0.161786, 2e-4);
    ConcreteDamage d;
    d.depth = {0.02, 0.03, 0.05, 0.08763};
    d.factor = {0.3, 0.72, 1.0};
    d.strand_factor = 0.5;
    EXPECT_NEAR(concrete_moment_capacity(si(), s, d, &c), 358461.6, 2e-4 * 358461.6);
    EXPECT_NEAR(c, 0.147472, 2e-4);
    // cooled from 538 C: a part of the strength is back, of the prestress only what the hot strands held
    d.strand_factor = 0.652;
    d.strand_hottest = 0.273;
    EXPECT_NEAR(concrete_moment_capacity(si(), s, d, &c), 447769.5, 2e-4 * 447769.5);
    EXPECT_NEAR(c, 0.159782, 2e-4);
    // one ring without damage is the whole section
    ConcreteDamage whole;
    whole.depth = {0.0, 0.08763};
    whole.factor = {1.0};
    EXPECT_NEAR(concrete_moment_capacity(si(), s, whole), cold, 1e-9 * cold);
    // no concrete strength left: a small positive moment, so that the utilisation stays finite
    ConcreteDamage none;
    none.depth = {0.0, 0.04, 0.08763};
    none.factor = {0.0, 0.0};
    none.strand_factor = 0.036;
    for (const int strands : {16, 20}) {
        ConcreteMaterial m = si();
        m.strands = strands;
        const double left = concrete_moment_capacity(m, s, none);
        EXPECT_NEAR(left, 1.0e-6 * m.strength * s.inertia() / (0.5 * s.diameter), 1e-9 * cold) << strands;
        EXPECT_GT(left, 1.0);
    }
    EXPECT_NEAR(strand_tension_capacity(si(), 0.5), 16 * 9.871e-5 * 0.9 * 0.5 * 1.862e9, 1.0);
    // the squash load: 0.85 f'c A less the pull the strands keep at a strain of 0.003
    const double strain = 6.43e8 / 1.9719e11 + 16 * 9.871e-5 * 6.43e8 / (s.area() * 3.73e10) - 0.003;
    EXPECT_NEAR(concrete_compression_capacity(si(), s, ConcreteDamage()), 0.85 * 62.05e6 * s.area() - 16 * 9.871e-5 * 1.9719e11 * strain, 1.0);
}

TEST(ConcreteChecks, TheStrengthCurves)
{
    EXPECT_EQ(concrete_strength_factor(20.0), 1.0);
    EXPECT_NEAR(concrete_strength_factor(75.0), 0.86, 1e-12);
    EXPECT_NEAR(concrete_strength_factor(200.0), 0.72, 1e-12);
    EXPECT_NEAR(concrete_strength_factor(500.0), 0.47, 1e-12);
    EXPECT_EQ(concrete_strength_factor(800.0), 0.0);
    auto at_F = [] (double F) { return strand_strength_factor((F - 32.0) / 1.8); };
    EXPECT_EQ(at_F(70.0), 1.0);
    EXPECT_NEAR(at_F(600.0), 0.76, 1e-9);
    EXPECT_NEAR(at_F(800.0), 0.50, 1e-9);
    EXPECT_NEAR(at_F(850.0), 0.4375, 1e-9);
    EXPECT_NEAR(at_F(1400.0), 0.036, 1e-9);
    EXPECT_NEAR(at_F(2000.0), 0.036, 1e-9);
    for (double T = 0.0; T < 1000.0; T += 1.0) {
        EXPECT_LE(strand_strength_factor(T + 1.0), strand_strength_factor(T));
        EXPECT_LE(concrete_strength_factor(T + 1.0), concrete_strength_factor(T));
    }
    // after cooling: what is left after the mean losses of Myers and Bailey's conclusion 1 (strand of 9.5 and 12.7 mm, an hour)
    const double cooled[5][2] = {{260.0, 0.977}, {427.0, 0.881}, {538.0, 0.666}, {649.0, 0.406}, {704.0, 0.358}};
    for (const auto& c : cooled) { EXPECT_NEAR(strand_residual_factor(c[0]), c[1], 0.04) << c[0]; }
    EXPECT_NEAR(strand_residual_factor(550.0), 0.625, 1e-12);
    EXPECT_EQ(strand_residual_factor(20.0), 1.0);
    EXPECT_EQ(strand_residual_factor(-20.0), 1.0);
    for (double T = 0.0; T < 1000.0; T += 1.0) {
        EXPECT_LE(strand_residual_factor(T + 1.0), strand_residual_factor(T));
        EXPECT_EQ(strand_factor(T, T), strand_strength_factor(T)) << "at the peak the hot strength is the lower";
    }
    EXPECT_EQ(strand_factor(20.0, 538.0), strand_residual_factor(538.0));
    EXPECT_EQ(strand_factor(500.0, 538.0), strand_strength_factor(500.0));
    // TN 1681 Section 4.6: k and the heat capacity (the enthalpy's slope)
    EXPECT_NEAR(concrete_conductivity(400.0), 1.56, 1e-12);
    EXPECT_NEAR(concrete_conductivity(1000.0), 1.22, 1e-12);
    const double want[6][2] = {{100.0, 2.2e6}, {300.0, 2.7e6}, {450.0, 3.35e6}, {499.0, 3.987e6}, {550.0, 3.35e6}, {700.0, 2.7e6}};
    for (const auto& w : want) {
        EXPECT_NEAR((concrete_enthalpy(w[0] + 0.5) - concrete_enthalpy(w[0] - 0.5)), w[1], 1e-6 * w[1]) << w[0];
    }
    EXPECT_NEAR(concrete_enthalpy(200.0), 0.44e9, 1.0);
}

TEST(ConcreteChecks, TheUtilisationAddsBendingAndAxialForce)
{
    MemberDesign d;
    d.member = 7; d.role = MemberRole::Concrete; d.yield = 6.2e7;
    d.concrete_moment = 200.0e3; d.concrete_moment_top = 100.0e3; d.concrete_tension = 1.0e6; d.concrete_compression = 4.0e6;
    d.concrete_cracking = 90.0e3; d.concrete_cracking_top = 60.0e3;
    MemberCheck c = check_concrete_member(d, 2.0, 0.1, 3.7e10, nullptr, {{-4.0e4, 5.0e4}, {-3.0e4, 4.0e4}});
    EXPECT_NEAR(c.utilisation, 0.4 + 0.0075, 1e-12);
    EXPECT_FALSE(c.thin);
    EXPECT_NEAR(c.slenderness, 20.0, 1e-12);
    c = check_concrete_member(d, 2.0, 0.1, 3.7e10, nullptr, {{1.0e5, 1.0e5}, {0.0, 1.0e4}});
    EXPECT_NEAR(c.utilisation, 0.5 + 0.1, 1e-12);
    EXPECT_TRUE(c.thin);
    const ConcreteCapacity hot{100.0e3, 50.0e3, 0.5e6, 2.0e6};
    c = check_concrete_member(d, 2.0, 0.1, 3.7e10, &hot, {{-4.0e4, 5.0e4}, {-3.0e4, 4.0e4}});
    EXPECT_NEAR(c.utilisation, 0.8 + 0.015, 1e-12);
    EXPECT_EQ(c.tension_capacity, 0.5e6);
    c = check_concrete_member(d, 2.0, 0.1, 3.7e10, nullptr, {{0.0, std::numeric_limits<double>::quiet_NaN()}});
    EXPECT_FALSE(std::isfinite(c.utilisation));
}

TEST(ConcretePoleFrame, ItIsAHollowCantilever)
{
    const ConcretePoleSpec s = spec_of(concrete_type(), 14.0);
    const Built b = build(s);
    ASSERT_EQ(b.designs->size(), 15u);
    double w = 0.0, mass = 0.0;
    const double P = 1000.0, dz = 1.4;
    for (std::size_t m = 0; m < 11; ++m) {
        const MemberDesign& d = (*b.designs)[m];
        EXPECT_EQ(d.role, MemberRole::Concrete);
        ConcreteSection below, above;
        concrete_ends(d, below, above);
        const ConcreteSection mid{d.pole_diameter, d.pole_wall};
        mass += s.density * mid.area() * (m < 10 ? dz : 0.5);
        EXPECT_NEAR(d.concrete_cracking, concrete_cracking_moment(s.material, below), 1e-6 * d.concrete_cracking);
        EXPECT_NEAR(d.concrete_cracking_top, concrete_cracking_moment(s.material, above), 1e-6 * d.concrete_cracking);
        EXPECT_NEAR(d.concrete_moment, concrete_moment_capacity(s.material, below, ConcreteDamage()), 1e-6 * d.concrete_moment);
        EXPECT_NEAR(d.concrete_moment_top, concrete_moment_capacity(s.material, above, ConcreteDamage()), 1e-6 * d.concrete_moment);
        if (m < 10) {
            const double z = static_cast<double>(m) * dz;
            EXPECT_NEAR(below.diameter, 0.40 - 0.18 * z / 14.0, 1e-9 + held);
            EXPECT_NEAR(below.wall, 0.07 - 0.01 * z / 14.0, 1e-9 + held);
            const double a = 14.0 - z, c = a - dz;
            w += P * (a * a * a - c * c * c) / (3.0 * s.material.modulus * mid.inertia());
        } else {
            EXPECT_EQ(d.concrete_moment, d.concrete_moment_top);
        }
    }
    for (std::size_t m = 11; m < 15; ++m) { EXPECT_EQ((*b.designs)[m].role, MemberRole::Pole); EXPECT_EQ((*b.designs)[m].yield, 3.45e8); }
    std::vector<double> f(b.frame->num_dofs(), 0.0);
    const std::size_t top = b.frame->node_of_joint(11);
    f[6 * top] = P;
    EXPECT_NEAR(b.frame->solve(f, 0.0).displacement[6 * top], w, 1e-8 * w);
    mass += 7850.0 * 0.25 * pi * (0.15 * 0.15 - 0.138 * 0.138) * 3.0;
    EXPECT_NEAR(b.frame->total_mass(), mass, (1e-8 + held) * mass);
    FrameInputs in;
    std::vector<MemberDesign> d;
    { ConcretePoleSpec x = s; x.top_wall = 0.11; EXPECT_FALSE(concrete_pole_frame(x, in, d).empty()); }
    { ConcretePoleSpec x = s; x.material.strand_depth = 0.065; EXPECT_NE(concrete_pole_frame(x, in, d).find("within the wall"), std::string::npos); }
    { ConcretePoleSpec x = s; x.material.prestress = 1.7e9; EXPECT_FALSE(concrete_pole_frame(x, in, d).empty()); }
    { ConcretePoleSpec x = s; x.material.strands = 24; x.material.strand_area = 1.4e-4; EXPECT_NE(concrete_pole_frame(x, in, d).find("uses up the concrete's strength"), std::string::npos); }
    { ConcretePoleSpec x = s; x.arm_yield = 0.0; EXPECT_FALSE(concrete_pole_frame(x, in, d).empty()); }
}

TEST(ConcretePoleTower, ASpalledFrameIsSofterAndAsHeavy)
{
    const TowerType type = concrete_type();
    Tower tw = standing(type, Real(14.0));
    const Built b = build(spec_of(type, 14.0));
    FrameTower ft(tw, b.frame, g, b.designs, "the concrete pole", b.links);
    EXPECT_TRUE(ft.has_reducible());
    const double m0 = ft.mass(), f0 = static_cast<double>(ft.frequency());
    std::vector<double> depth(b.designs->size(), 0.0);
    depth[0] = depth[1] = 0.02;
    ASSERT_TRUE(ft.set_reduction(depth).empty());
    const auto& sec = ft.frame().inputs().sections;
    EXPECT_NEAR(sec[0].D, (*b.designs)[0].pole_diameter - 0.04, 1e-14);
    EXPECT_NEAR(sec[0].t, (*b.designs)[0].pole_wall - 0.02, 1e-14);
    EXPECT_EQ(sec[2].D, (*b.designs)[2].pole_diameter);
    EXPECT_NEAR(ft.mass(), m0, 1e-9 * m0);
    EXPECT_LT(static_cast<double>(ft.frequency()), 0.97 * f0);
    FrameTower other(tw, b.frame, g, b.designs, "the concrete pole", b.links);
    ASSERT_TRUE(other.set_state(ft.state()));
    EXPECT_EQ(other.reduction(), depth);
    depth[0] = 0.2;
    EXPECT_NE(ft.set_reduction(depth).find("lose its whole wall"), std::string::npos);
    depth[0] = 0.0; depth.back() = 0.01;
    EXPECT_NE(ft.set_reduction(depth).find("neither wood nor concrete"), std::string::npos);
}

TEST(ConcreteWall, ItFollowsTheReferenceSolution)
{
    // R = 0.20 m, wall 80 mm, strands 25 mm deep, h = 35, eps = 0.8, air at 20 C: face and strand temperature
    const double want[6][3] = {{30, 245.54, 20.13}, {60, 320.63, 23.22}, {120, 411.28, 41.48}, {300, 129.67, 87.30}, {600, 79.08, 80.77}, {1200, 51.24, 60.37}};
    ConcreteHeatSettings h = heating(0.0, 0.0);
    h.cells = 80;
    ConcreteWall w = make_wall(ConcreteSection{0.40, 0.08}, h);
    w.start(20.0);
    std::size_t row = 0;
    double at30 = 0.0;
    for (int n = 1; n <= 6000; ++n) {
        const double t = 0.2 * n;
        wall_step(w, h, 35.0, 0.2, 20.0, 20.0, (t < 120.0 + 1e-6) ? 1.0e5 : 0.0);
        if (row < 6 && std::abs(t - want[row][0]) < 1e-6) {
            EXPECT_NEAR(w.surface, want[row][1], 2.0) << t;
            EXPECT_NEAR(w.strand_temperature(), want[row][2], 0.4) << t;
            if (row == 0) { at30 = w.surface; }
            ++row;
        }
    }
    EXPECT_EQ(row, 6u);
    EXPECT_GT(at30, 200.0);
    EXPECT_NEAR(w.strand_peak, 88.86, 0.4);
    // the outer ring keeps its peak; the damage follows the peaks and not the present temperatures
    const ConcreteDamage d = wall_damage(w);
    ASSERT_EQ(d.factor.size(), 80u);
    EXPECT_EQ(d.depth.front(), 0.0);
    EXPECT_NEAR(d.depth.back(), 0.08, 1e-12);
    EXPECT_GT(w.peak.back(), 380.0);
    EXPECT_NEAR(d.factor.front(), concrete_strength_factor(w.peak.back()), 0.0);
    EXPECT_LT(d.factor.front(), 0.72);
    // the default 40 rings and a 2 s step stay within a few degrees at the strands
    h.cells = 40;
    ConcreteWall coarse = make_wall(ConcreteSection{0.40, 0.08}, h);
    coarse.start(20.0);
    for (int n = 1; n <= 300; ++n) { wall_step(coarse, h, 35.0, 2.0, 20.0, 20.0, (n <= 60) ? 1.0e5 : 0.0); }
    EXPECT_NEAR(coarse.strand_peak, 88.86, 1.5);
}

TEST(ConcreteWall, ItConservesHeat)
{
    const ConcreteHeatSettings h = heating(0.0, 0.0);
    for (const double dt : {0.5, 5.0, 60.0}) {
        ConcreteWall w = make_wall(ConcreteSection{0.40, 0.08}, h);
        w.start(20.0);
        const double H0 = content(w);
        double in = 0.0;
        for (int n = 0; n < 50; ++n) {
            wall_step(w, h, 25.0, dt, 20.0, 20.0, 1.5e5);
            const double k = w.surface + 273.15;
            in += dt * 2.0 * pi * 0.20 * (0.8 * 1.5e5 + 25.0 * (20.0 - w.surface) + 0.8 * 5.670374419e-8 * (std::pow(293.15, 4) - std::pow(k, 4)));
        }
        EXPECT_NEAR(content(w) - H0, in, 1e-6 * in) << dt;
        EXPECT_GT(w.surface, 330.0);
        if (dt > 50.0) { EXPECT_GT(w.surface, 550.0) << "through the heat capacity's peak at 500 C"; }
    }
    // without a fire a wall at the air's temperature stays there
    ConcreteWall w = make_wall(ConcreteSection{0.40, 0.08}, h);
    w.start(20.0);
    for (int n = 0; n < 100; ++n) { wall_step(w, h, 25.0, 10.0, 20.0, 20.0, 0.0); }
    EXPECT_NEAR(w.surface, 20.0, 1e-7);
    EXPECT_NEAR(w.strand_peak, 20.0, 1e-7);
}

TEST(ConcreteWall, ItSpallsOnce)
{
    const ConcreteHeatSettings h = heating(0.030, 300.0);
    ConcreteWall w = make_wall(ConcreteSection{0.40, 0.08}, h), whole = make_wall(ConcreteSection{0.40, 0.08}, heating(0.0, 0.0));
    w.start(20.0);
    whole.start(20.0);
    EXPECT_EQ(w.edge.size(), 41u);
    EXPECT_NEAR(w.edge[25], 0.17, 1e-12) << "15 of the 40 rings in the cover, its foot on a ring's edge";
    int when = 0;
    for (int n = 1; n <= 120; ++n) {
        wall_step(w, h, 25.0, 1.0, 20.0, 20.0, 1.0e5);
        wall_step(whole, heating(0.0, 0.0), 25.0, 1.0, 20.0, 20.0, 1.0e5);
        if (w.spalled() && when == 0) {
            when = n;
            EXPECT_EQ(w.kept, 25u);
            EXPECT_LT(w.surface, 60.0) << "the new face was under the cover";
        }
        if (when == 0) { EXPECT_LT(w.surface, 300.0); }
    }
    EXPECT_GT(when, 30);
    EXPECT_LT(when, 60);
    EXPECT_EQ(w.kept, 25u);
    EXPECT_GT(w.surface, 300.0) << "the new face passes the trigger and stays";
    EXPECT_GT(w.surface, w.T[w.kept - 1] + 1.0) << "the spalling sets the face once, and the heat balance after that";
    // the strands, 25 mm deep, are bared: they take the face's temperature
    EXPECT_EQ(w.strand_temperature(), w.surface);
    EXPECT_GT(w.strand_peak, whole.strand_peak + 200.0);
    const ConcreteDamage d = wall_damage(w);
    EXPECT_NEAR(d.depth.front(), 0.030, 1e-12);
    const ConcreteSection s{0.40, 0.08};
    EXPECT_LT(concrete_moment_capacity(h.material, s, d), 0.8 * concrete_moment_capacity(h.material, s, wall_damage(whole)));
}

TEST(ConcreteHeat, ItChecksTheHeatedPole)
{
    const TowerType type = concrete_type();
    Tower tw = standing(type, Real(14.0));
    const ConcretePoleSpec spec = spec_of(type, 14.0);
    const Built b = build(spec);
    FrameTower ft(tw, b.frame, g, b.designs, "the concrete pole", b.links);
    const std::filesystem::path root = erf_gtest_temp_path("erf_gtest_concretepole");
    std::filesystem::create_directories(root);
    const std::string dir = root.string();
    ConcreteHeatSettings h;
    h.material = spec.material;
    h.spall_depth = 0.02;
    h.spall_temperature = 300.0;
    TowerThermalSettings steel;
    ConcreteHeat ch({"c1"}, {h}, {*b.designs}, steel, dir);
    std::vector<FrameTower*> frames{&ft};
    tw.set_loads(std::vector<Real>(3 * tw.nodes().size(), Real(0.0)));
    tw.set_line_loads({{{Real(2.0e3), 0.0, 0.0}}, {{Real(2.0e3), 0.0, 0.0}}}, tw.attachments());
    const double u0 = ft.member_checks(tw)[0].utilisation, u5 = ft.member_checks(tw)[5].utilisation;
    const double arm0 = ft.member_checks(tw)[12].utilisation;
    const MemberDesign& d0 = (*b.designs)[0];
    EXPECT_NEAR(u0, std::max(4.0e3 * 14.0 / d0.concrete_moment, 4.0e3 * 12.6 / d0.concrete_moment_top) + ft.mass() * g / d0.concrete_compression, 2e-3 * u0);
    const std::size_t nm = b.designs->size();
    std::vector<std::vector<double>> Ta{std::vector<double>(nm, 20.0)}, E{std::vector<double>(nm, 0.0)};
    ch.advance(0.0, 2.0, frames, Ta, E, true);
    EXPECT_NEAR(ft.member_checks(tw)[0].utilisation, u0, 1e-9);
    E[0][0] = 1.0e5; E[0][12] = 3.0e5;
    for (int n = 0; n < 90; ++n) { ch.advance(2.0 * (n + 1), 2.0, frames, Ta, E, false); }
    EXPECT_TRUE(ch.wall(0, 0).spalled());
    EXPECT_FALSE(ch.wall(0, 1).spalled());
    EXPECT_NEAR(ft.reduction()[0], 0.02, 1e-15);
    EXPECT_EQ(ft.reduction()[1], 0.0);
    const auto hot = ft.member_checks(tw);
    EXPECT_GT(hot[0].utilisation, 1.05 * u0);
    EXPECT_NEAR(hot[0].utilisation, std::max(4.0e3 * 14.0 / ch.capacities(0)[0].moment, 4.0e3 * 12.6 / ch.capacities(0)[0].moment_top)
                                    + ft.mass() * g / ch.capacities(0)[0].compression, 3e-3 * hot[0].utilisation);
    EXPECT_NEAR(hot[5].utilisation, u5, 1e-6 * u5) << "a member the fire does not reach";
    EXPECT_GT(ch.arm_temperature(0, 12), 430.0);
    EXPECT_GT(hot[12].utilisation, 1.02 * arm0) << "the steel cross-arm's strength follows its temperature";

    // a 10 s step is five wall steps of 2 s, so that it does not delay the spalling
    {
        FrameTower fa(tw, b.frame, g, b.designs, "a", b.links), fb(tw, b.frame, g, b.designs, "b", b.links);
        std::vector<FrameTower*> pa{&fa}, pb{&fb};
        ConcreteHeat la({"c1"}, {h}, {*b.designs}, steel, dir), lb({"c1"}, {h}, {*b.designs}, steel, dir);
        for (int n = 0; n < 6; ++n) { la.advance(10.0 * n, 10.0, pa, Ta, E, false); }
        for (int n = 0; n < 30; ++n) { lb.advance(2.0 * n, 2.0, pb, Ta, E, false); }
        EXPECT_TRUE(la.wall(0, 0).spalled());
        EXPECT_NEAR(la.wall(0, 0).strand_peak, lb.wall(0, 0).strand_peak, 1e-9);
        EXPECT_NEAR(la.wall(0, 0).surface, lb.wall(0, 0).surface, 1e-9);
    }

    // a pole at 150 C, where the concrete's factor stays 0.72 up to 350 C: only the strands weaken, and the capacity follows
    {
        ConcreteHeatSettings calm = h;
        calm.spall_depth = 0.0; calm.spall_temperature = 0.0;
        FrameTower fc(tw, b.frame, g, b.designs, "c", b.links);
        std::vector<FrameTower*> pc{&fc};
        ConcreteHeat lc({"c1"}, {calm}, {*b.designs}, steel, dir);
        const std::vector<std::vector<double>> warm{std::vector<double>(nm, 150.0)};
        std::vector<std::vector<double>> mild{std::vector<double>(nm, 0.0)};
        lc.advance(0.0, 60.0, pc, warm, mild, false);
        const double before = lc.capacities(0)[0].moment;
        mild[0][0] = 7.0e3;
        for (int n = 1; n < 60; ++n) { lc.advance(60.0 * n, 60.0, pc, warm, mild, false); }
        EXPECT_LT(lc.wall(0, 0).surface, 350.0);
        EXPECT_GT(lc.wall(0, 0).strand_peak, 200.0);
        EXPECT_LT(lc.capacities(0)[0].moment, 0.98 * before);
    }

    // the checkpoint brings everything back to the bit
    ch.write_checkpoint(dir);
    FrameTower ft2(tw, b.frame, g, b.designs, "the concrete pole", b.links);
    ASSERT_TRUE(ft2.set_state(ft.state()));
    ConcreteHeat back({"c1"}, {h}, {*b.designs}, steel, dir);
    back.restore(dir);
    ASSERT_TRUE(back.started());
    std::vector<FrameTower*> frames2{&ft2};
    back.set_checks(frames2);
    EXPECT_EQ(ft2.member_checks(tw)[0].tension_capacity, hot[0].tension_capacity);
    ch.advance(182.0, 2.0, frames, Ta, E, true);
    back.advance(182.0, 2.0, frames2, Ta, E, true);
    EXPECT_EQ(back.wall(0, 0).T, ch.wall(0, 0).T);
    EXPECT_EQ(back.wall(0, 0).peak, ch.wall(0, 0).peak);
    EXPECT_EQ(back.wall(0, 0).strand_peak, ch.wall(0, 0).strand_peak);
    EXPECT_EQ(back.capacities(0)[0].moment, ch.capacities(0)[0].moment);
    EXPECT_EQ(back.arm_temperature(0, 12), ch.arm_temperature(0, 12));
    ConcreteHeatSettings other = h;
    other.spall_depth = 0.03;
    ConcreteHeat refused({"c1"}, {other}, {*b.designs}, steel, dir);
    EXPECT_NE(erf_gtest::abort_message([&] { refused.restore(dir); }).find("a restart keeps them"), std::string::npos);
    ConcreteHeatSettings deeper = h;
    deeper.material.strand_depth = 0.035;
    ConcreteHeat moved({"c1"}, {deeper}, {*b.designs}, steel, dir);
    EXPECT_NE(erf_gtest::abort_message([&] { moved.restore(dir); }).find("a restart keeps them"), std::string::npos);
    // a checkpoint whose parts do not fit together, or that holds what a run cannot write, stops the restart
    EXPECT_EQ(back.mismatch(frames2), "");
    FrameTower unspalled(tw, b.frame, g, b.designs, "whole", b.links);
    EXPECT_NE(back.mismatch({&unspalled}).find("member 1 of concrete pole c1 has spalled in its wall but not in its frame"), std::string::npos);
    ConcreteHeat cold({"c1"}, {h}, {*b.designs}, steel, dir);
    EXPECT_NE(cold.mismatch(frames).find("spalled in its frame but not in its wall"), std::string::npos);
    {
        std::ifstream in(dir + "/concrete_heat");
        const std::string text{std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
        // the first pole's line ends with its number of rebuilds, and the first member's starts with two temperatures and the rings left
        const std::size_t line2 = text.find('\n') + 1, line3 = text.find('\n', line2) + 1;
        const std::size_t rebuilds = text.rfind(' ', line3 - 1) + 1;
        const std::size_t rings = text.find(' ', text.find(' ', line3) + 1) + 1;
        const std::size_t kept = ch.wall(0, 0).kept;
        ASSERT_EQ(text.substr(rings, text.find(' ', rings) - rings), std::to_string(kept));
        auto message = [&] (std::size_t at, std::size_t end, const std::string& with) {
            const std::filesystem::path damaged = root / "damaged";
            std::filesystem::create_directories(damaged);
            { std::ofstream out(damaged / "concrete_heat"); out << text.substr(0, at) << with << text.substr(end); }
            ConcreteHeat c({"c1"}, {h}, {*b.designs}, steel, dir);
            return erf_gtest::abort_message([&] { c.restore(damaged.string()); });
        };
        const std::size_t rings_end = text.find(' ', rings);
        EXPECT_NE(message(rings, rings_end, std::to_string(kept + 1)).find("neither the whole wall nor the wall under spall_depth"), std::string::npos);
        EXPECT_NE(message(rings, rings_end, "0").find("neither the whole wall nor"), std::string::npos);
        EXPECT_NE(message(rebuilds, line3 - 1, "-1").find("malformed"), std::string::npos);
        EXPECT_NE(message(line3, text.find(' ', line3), "nan").find("malformed"), std::string::npos);
        EXPECT_EQ(message(rings, rings_end, std::to_string(kept)), "") << "the file as written is read";
    }
    ConcreteHeat renamed({"c2"}, {h}, {*b.designs}, steel, dir);
    EXPECT_NE(erf_gtest::abort_message([&] { renamed.restore(dir); }).find("does not match concrete pole c2"), std::string::npos);
    E[0][0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_NE(erf_gtest::abort_message([&] { ch.advance(184.0, 2.0, frames, Ta, E, false); }).find("not finite"), std::string::npos);
    ConcreteHeatSettings bad = h;
    bad.cells = 5;
    EXPECT_NE(erf_conductors::check(bad, "x: ").find("concrete_cells"), std::string::npos);
    std::error_code ec;
    std::filesystem::remove_all(root, ec);
}

TEST(ConcreteHeat, TheStrandsRecoverInPart)
{
    const TowerType type = concrete_type();
    Tower tw = standing(type, Real(14.0));
    const ConcretePoleSpec spec = spec_of(type, 14.0);
    const Built b = build(spec);
    const std::filesystem::path root = erf_gtest_temp_path("erf_gtest_concretecools");
    std::filesystem::create_directories(root);
    const std::string dir = root.string();
    ConcreteHeatSettings h;
    h.material = spec.material;
    h.spall_depth = 0.035;          // past the strands, 30 mm deep
    h.spall_temperature = 300.0;
    TowerThermalSettings steel;
    FrameTower ft(tw, b.frame, g, b.designs, "c1", b.links), ft2(tw, b.frame, g, b.designs, "c1", b.links);
    std::vector<FrameTower*> frames{&ft}, frames2{&ft2};
    ConcreteHeat ch({"c1"}, {h}, {*b.designs}, steel, dir), back({"c1"}, {h}, {*b.designs}, steel, dir);
    const std::size_t nm = b.designs->size();
    const std::vector<std::vector<double>> Ta{std::vector<double>(nm, 20.0)};
    std::vector<std::vector<double>> E{std::vector<double>(nm, 0.0)};
    const double cold = ch.capacities(0)[0].moment;
    E[0][0] = 1.2e5;
    double time = 0.0;
    auto step = [&] (ConcreteHeat& c, std::vector<FrameTower*>& f, double at) { c.advance(at, 10.0, f, Ta, E, false); };
    for (int n = 0; n < 30; ++n, time += 10.0) { step(ch, frames, time); }
    const ConcreteWall& w = ch.wall(0, 0);
    ASSERT_TRUE(w.spalled());
    ASSERT_GT(w.strand_peak, 500.0);
    const double hot = ch.capacities(0)[0].moment;
    const erf_towers::ConcreteDamage at_peak = wall_damage(w);
    EXPECT_EQ(at_peak.strand_factor, strand_strength_factor(w.strand_temperature()));
    E[0][0] = 0.0;
    for (int n = 0; n < 2; ++n, time += 10.0) { step(ch, frames, time); }
    const double cooling = ch.capacities(0)[0].moment;
    EXPECT_GT(cooling, hot);
    EXPECT_EQ(wall_damage(w).strand_factor, strand_strength_factor(w.strand_temperature())) << "still hot: the hot strength, at the temperature now";
    ch.write_checkpoint(dir);
    ASSERT_TRUE(ft2.set_state(ft.state()));
    back.restore(dir);
    EXPECT_EQ(back.capacities(0)[0].moment, cooling);
    for (int n = 0; n < 720; ++n, time += 10.0) { step(ch, frames, time); step(back, frames2, time); }
    EXPECT_EQ(back.capacities(0)[0].moment, ch.capacities(0)[0].moment);
    ASSERT_LT(w.strand_temperature(), 90.0);
    const erf_towers::ConcreteDamage after = wall_damage(w);
    EXPECT_EQ(after.strand_factor, strand_residual_factor(w.strand_peak));
    for (std::size_t i = 0; i < after.factor.size(); ++i) { EXPECT_LE(after.factor[i], at_peak.factor[i]) << "the concrete does not recover"; }
    EXPECT_GT(ch.capacities(0)[0].moment, 1.5 * hot);
    EXPECT_LT(ch.capacities(0)[0].moment, 0.8 * cold);
    // the check uses it
    tw.set_loads(std::vector<Real>(3 * tw.nodes().size(), Real(0.0)));
    EXPECT_NEAR(ft.member_checks(tw)[0].tension_capacity, ch.capacities(0)[0].tension, 1e-9 * ch.capacities(0)[0].tension);
    std::error_code ec;
    std::filesystem::remove_all(root, ec);
}

TEST(ConcreteHeat, ASlimPoleDoesNotFailByCooling)
{
    // the guide's section at the top, 100 kW/m^2 for half an hour: its strands yield under the prestress while hot. Had they
    // the whole prestress again on cooling, they would crush the concrete, which stays weak
    const ConcreteSection s{0.28448, 0.0635};
    ConcreteHeatSettings h;
    h.material = si();
    h.spall_depth = 0.025; h.spall_temperature = 250.0;
    ConcreteWall w = make_wall(s, h);
    w.start(20.0);
    for (int n = 0; n < 900; ++n) { wall_step(w, h, 20.0, 2.0, 20.0, 20.0, 1.0e5); }
    const double end = concrete_moment_capacity(h.material, s, wall_damage(w));
    const double squash = concrete_compression_capacity(h.material, s, wall_damage(w));
    ASSERT_GT(w.strand_peak, 600.0);
    double least = end, crush = squash;
    for (int n = 0; n < 720; ++n) {
        wall_step(w, h, 20.0, 10.0, 20.0, 20.0, 0.0);
        least = std::min(least, concrete_moment_capacity(h.material, s, wall_damage(w)));
        crush = std::min(crush, concrete_compression_capacity(h.material, s, wall_damage(w)));
    }
    EXPECT_GT(least, 0.95 * end);
    EXPECT_GT(crush, 0.90 * squash);
    EXPECT_GT(concrete_moment_capacity(h.material, s, wall_damage(w)), 2.0 * end);
}

TEST(ConcreteHeat, AShorterFireCanLeaveAWeakerPole)
{
    // the limit TowerFrame.rst states, on the guide's section at the cross-arm under 100 kW/m^2, cooled for two hours: the strands keep
    // their whole prestress until they yield, and only the longer fire gets there
    const ConcreteSection s{0.28448, 0.0635};
    ConcreteHeatSettings h;
    h.material = si();
    h.spall_depth = 0.025; h.spall_temperature = 250.0;
    const double cold = concrete_moment_capacity(h.material, s, ConcreteDamage());
    auto after = [&] (int fire_steps, double& peak) {
        ConcreteWall w = make_wall(s, h);
        w.start(20.0);
        for (int n = 0; n < fire_steps; ++n) { wall_step(w, h, 25.0, 2.0, 20.0, 20.0, 1.0e5); }
        for (int n = 0; n < 3600; ++n) { wall_step(w, h, 25.0, 2.0, 20.0, 20.0, 0.0); }
        peak = w.strand_peak;
        return concrete_moment_capacity(h.material, s, wall_damage(w)) / cold;
    };
    double peak5 = 0.0, peak15 = 0.0;
    const double left5 = after(150, peak5), left15 = after(450, peak15);
    // an explicit scheme on 0.5 mm rings and a strip sum in Python: 397 C and 0.338, 591 C and 0.468
    EXPECT_NEAR(peak5, 397.3, 4.0);
    EXPECT_NEAR(peak15, 590.6, 4.0);
    EXPECT_NEAR(left5, 0.338, 0.004);
    EXPECT_NEAR(left15, 0.468, 0.004);
}

TEST(TowerType, AConcretePolesKeysAreChecked)
{
    auto refused = [] (const TowerType& t, const std::string& part) {
        const std::string e = t.validate();
        EXPECT_NE(e.find(part), std::string::npos) << "expected '" << part << "' in: " << e;
    };
    const TowerType ok = concrete_type();
    EXPECT_TRUE(ok.validate().empty()) << ok.validate();
    EXPECT_TRUE(ok.is_concrete());
    EXPECT_TRUE(ok.is_pole());
    EXPECT_FALSE(ok.is_wood());
    EXPECT_TRUE(ok.has_frame());
    EXPECT_EQ(ok.force_coefficient(), Real(1.0));
    EXPECT_EQ(ok.arm_face(), Real(0.15));
    { TowerType t = ok; t.concrete_wall = {Real(0.065)}; EXPECT_TRUE(t.validate().empty()); EXPECT_EQ(t.wall_top(), t.wall_base()); }
    { TowerType t = ok; t.spall_depth = Real(0.02); t.spall_temperature = Real(250.0); EXPECT_TRUE(t.validate().empty()) << t.validate(); }
    { TowerType t = ok; t.solidity = Real(0.2); refused(t, "conductors.spun.solidity is not given with"); }
    { TowerType t = ok; t.pole_wall = Real(0.01); refused(t, "pole_wall is not given with"); }
    { TowerType t = ok; t.steel_temperature = Real(300.0); refused(t, "steel_temperature is not given with"); }
    { TowerType t = ok; t.allowable_uplift = Real(1.0); refused(t, "allowable_uplift is not given with"); }
    { TowerType t = ok; t.wood_strength = Real(5.0e7); refused(t, "wood_strength needs conductors.spun.structure = wood_pole"); }
    { TowerType t = ok; t.pole_spacing_given = true; refused(t, "pole_spacing needs"); }
    { TowerType t = ok; t.concrete_strength = Real(6.2e4); refused(t, "concrete_strength must be in"); }
    { TowerType t = ok; t.concrete_modulus = Real(0.0); refused(t, "concrete_modulus must be in"); }
    { TowerType t = ok; t.concrete_density = Real(2.4); refused(t, "concrete_density must be in"); }
    { TowerType t = ok; t.concrete_wall.clear(); refused(t, "concrete_wall needs one value, or two"); }
    { TowerType t = ok; t.concrete_wall = {Real(0.07), Real(0.11)}; refused(t, "concrete_wall must be finite, positive and under half"); }
    { TowerType t = ok; t.strand_count = 3; refused(t, "strand_count must be in"); }
    { TowerType t = ok; t.strand_area = Real(0.5); refused(t, "strand_area must be in"); }
    { TowerType t = ok; t.strand_strength = Real(2.7e5); refused(t, "strand_strength must be in"); }
    { TowerType t = ok; t.strand_prestress = Real(1.6e9); refused(t, "strand_prestress must be positive and at most 0.8"); }
    { TowerType t = ok; t.strand_depth = Real(0.06); refused(t, "strand_depth must be positive and under the wall"); }
    { TowerType t = ok; t.concrete_emissivity = Real(1.1); refused(t, "concrete_emissivity must be in"); }
    { TowerType t = ok; t.concrete_cells = 9; refused(t, "concrete_cells must be in"); }
    { TowerType t = ok; t.spall_depth = Real(0.05); t.spall_temperature = Real(250.0); refused(t, "spall_depth must be in"); }
    { TowerType t = ok; t.spall_depth = Real(0.02); refused(t, "spall_temperature must be given with"); }
    { TowerType t = ok; t.spall_temperature = Real(250.0); refused(t, "spall_temperature needs conductors.spun.spall_depth"); }
    { TowerType t = ok; t.spall_depth = Real(0.02); t.spall_temperature = Real(50.0); refused(t, "spall_temperature must be in"); }
    { TowerType t = ok; t.arm_tube.clear(); refused(t, "arm_tube needs two values"); }
    { TowerType t = ok; t.segments = 1; refused(t, "too few for the shaft's taper"); }
    { TowerType t = ok; t.damping_ratio = Real(0.0); refused(t, "damping_ratio must be in"); }
    // a concrete pole's key on another structure
    { TowerType t; t.name = "x"; t.structure = "wood_pole"; t.strand_count = 8; refused(t, "strand_count needs conductors.x.structure = concrete_pole"); }
    { TowerType t; t.name = "x"; t.concrete_cells_given = true; refused(t, "concrete_cells needs conductors.x.structure = concrete_pole"); }
}
