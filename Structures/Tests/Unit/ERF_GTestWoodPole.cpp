// A wood pole as a tower (conductors.<type>.structure = wood_pole): its sections' strength and what a fire's
// charring leaves of them (ERF_WoodChecks.H), its generated frame (ERF_WoodPoleFrame.H), the frame on
// reduced sections (FrameTower::set_reduction) and the char depths' own class (ERF_WoodChar.H).
//
// WoodChecks.TheMomentCapacityIsRUS1724E200s: F_b S of the Douglas fir, 55 ft, class 1 pole of RUS Bulletin
//   1724E-200 Appendix F is the 124.6 ft-kips it prints 30 ft from the top (12.39 in) and the 204.2 ft-kips
//   at the groundline (14.61 in), with the modulus of rupture of 8000 psi of its Table 13-1.
// WoodChecks.TheCharredSectionIsTheReducedCrossSectionMethods: 20 min at 0.65 mm/min is 13 mm; the
//   zero-strength layer grows to 7 mm over 20 min, or is there at once; a rectangle's char depth is 1.23
//   times the one-dimensional one; the least width for the one-dimensional rate is 106 mm at 13 mm (Koenig
//   2005, section 2.2.1 and Eq. 5); a 371.1 mm pole after 30 min keeps 318.1 mm and 0.630 of its section
//   modulus; a section charred through keeps the floor and is flagged.
// WoodChecks.TheUtilisationIsTheStressOverTheBendingStrength: a round and a rectangular section under
//   bending about each axis and an axial force give the hand values; a tapered segment is checked on the
//   diameters at its two ends; forces that are not finite give a utilisation that is not.
// WoodPoleFrame.ASteppedCantileverDeflectsAsItsSectionsSay: the generated shaft under a tip load deflects
//   by the sum over its segments of the integral of (L - z)^2 / (E I_i); the one support carries the
//   weight of the shaft, the peak and the timber cross-arm; every member is a wood member with its own
//   property set.
// WoodPoleFrame.RefusesDimensionsThatAreNotAPole: a top wider than the base, an arm inside the shaft, no
//   strength.
// WoodPoleTower.ItsMembersAreCheckedOnWhatTheFireLeaves: under a pull along the line the base segment's
//   utilisation is (M / S + W / A) / F_b on the groundline diameter; a load down and a load along the line at
//   a cross-arm tip bend the timber about its two axes (b d^2 / 6 and d b^2 / 6); with a char depth the same
//   loads are checked on the reduced diameter.
// WoodPoleTower.TheFrameIsRebuiltOnReducedSections: set_reduction() takes twice the depth off the wood
//   members' sections, the first natural frequency falls and each member keeps its mass, no dimension falls
//   below a quarter, state() carries the depths and a fresh tower takes them back; a steel pole has nothing
//   to reduce.
// WoodPoleTower.ItsDragNodesCarryTheShaftAndTheTimber: the wind on the shaft of the RUS pole gives the
//   groundline moment of 1.0 ft-kips per psf of its Table F-1; the cross-arm's nodes carry its depth with
//   the flat-surface coefficient 1.5625.
// TowerType.AWoodPolesKeysAreChecked: a valid wood type passes; the lattice, one-mode and steel-pole keys,
//   every wood key out of range and a wood key on another structure are refused, naming the key.
// WoodChar.AMemberCharsWhileTheFireIsOverTheOnsetFlux: below the onset flux nothing chars; above it the
//   depth grows at the rate and the exposure time with it; the settings out of range are named.
// WoodChar.ItStepsTheDepthsRebuildsTheFrameAndComesBackFromACheckpoint: with a fire on one member its char
//   depth grows, the checks follow every step, the frame is rebuilt once the stiffness has moved past the
//   tolerance and not before; the logs are written; a checkpoint restores the depths, the exposure times
//   and the count to the bit; another pole's checkpoint, an irradiance that is not finite and a missing onset
//   flux abort.

#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

#include <gtest/gtest.h>

#include "ERF_FrameTower.H"
#include "ERF_GTestTempDir.H"
#include "ERF_PoleFrame.H"
#include "ERF_WoodChar.H"
#include "ERF_WoodChecks.H"
#include "ERF_WoodPoleFrame.H"
#include "ERF_GTestThrowOnAbort.H"

using amrex::Real;
using namespace erf_towers;
using erf_conductors::WoodChar;
using erf_conductors::WoodCharSettings;
using P3 = std::array<Real,3>;

namespace {

constexpr double g = 9.80665;
constexpr double pi = 3.14159265358979323846;
constexpr double inch = 0.0254, foot = 0.3048, kip = 4448.2216152605, psi = 6894.757293168, psf = 47.88025898;
// RUS Bulletin 1724E-200: Douglas fir (Table 13-1: E = 1920 ksi, modulus of rupture 8000 psi), a 55 ft class 1 pole
// (Appendix F: 8.59 in at the top, 14.61 in at the groundline, 47.5 ft above the ground), 50 pcf
constexpr double Fb = 8000.0 * psi, Ew = 1.92e6 * psi, rho = 800.92;
constexpr double d_top = 8.59 * inch, d_ground = 14.61 * inch, H = 47.5 * foot;
constexpr double tol = (std::is_same<Real, float>::value) ? 2.0e-5 : 1.0e-9;
// an input held as a Real: its rounding in single precision (relative), nothing in double
constexpr double held = (std::is_same<Real, float>::value) ? 1.0e-6 : 0.0;

const std::filesystem::path& scratch ()
{
    struct Root {
        std::filesystem::path p;
        ~Root () { std::error_code ec; std::filesystem::remove_all(p, ec); }
    };
    static const Root root{[] {
        const std::filesystem::path p = erf_gtest_temp_path("erf_gtest_woodpole");
        std::filesystem::create_directories(p);
        return p;
    }()};
    return root.p;
}

TowerType wood_type ()
{
    TowerType t;
    t.name = "wood";
    t.structure = "wood_pole";
    t.base_width = static_cast<Real>(d_ground); t.top_width = static_cast<Real>(d_top);
    t.arm_length = Real(3.0); t.arm_timber = {Real(0.092), Real(0.238)}; t.peak = Real(0.5);
    t.segments = 10;
    t.damping_ratio = Real(0.05);
    t.wood_strength = static_cast<Real>(Fb); t.wood_modulus = static_cast<Real>(Ew); t.wood_density = static_cast<Real>(rho);
    t.char_onset_flux = Real(12500.0);
    return t;
}

WoodPoleSpec spec_of (const TowerType& t, double arm_height)
{
    WoodPoleSpec s;
    s.base_diameter = static_cast<double>(t.base_width); s.top_diameter = static_cast<double>(t.top_width);
    s.arm_height = arm_height; s.arm_length = static_cast<double>(t.arm_length);
    s.arm_width = static_cast<double>(t.arm_timber[0]); s.arm_depth = static_cast<double>(t.arm_timber[1]);
    s.peak = static_cast<double>(t.peak); s.segments = t.segments;
    s.E = static_cast<double>(t.wood_modulus); s.G = static_cast<double>(t.wood_shear()); s.rho = static_cast<double>(t.wood_density);
    s.strength = static_cast<double>(t.wood_strength); s.arm_strength = static_cast<double>(t.arm_bending_strength());
    return s;
}

struct Built
{
    std::shared_ptr<const Frame> frame;
    std::shared_ptr<const std::vector<MemberDesign>> designs;
    std::vector<std::size_t> links;
    FrameInputs in;
};

Built build (const WoodPoleSpec& s)
{
    Built b;
    std::vector<MemberDesign> d;
    std::vector<int> joints;
    const std::string gerr = wood_pole_frame(s, b.in, d, &joints);
    EXPECT_TRUE(gerr.empty()) << gerr;
    std::string err;
    b.frame = Frame::create(b.in, err);
    EXPECT_TRUE(b.frame) << err;
    b.designs = std::make_shared<const std::vector<MemberDesign>>(d);
    for (const int id : joints) { b.links.push_back(b.frame->node_of_joint(id)); }
    return b;
}

/** A wood pole tower at (100, 200, 50), its cross-arm along y, a line at each tip of the cross-arm. */
Tower standing (const TowerType& t, Real arm_height)
{
    Tower tw("w1", t, P3{{100.0, 200.0, 50.0}}, arm_height, P3{{0.0, 1.0, 0.0}});
    tw.add_attachment(P3{{100.0, static_cast<Real>(200.0 - 0.5 * t.arm_length), static_cast<Real>(50.0 + arm_height)}});
    tw.add_attachment(P3{{100.0, static_cast<Real>(200.0 + 0.5 * t.arm_length), static_cast<Real>(50.0 + arm_height)}});
    return tw;
}

double S_round (double d) { return pi * d * d * d / 32.0; }
double A_round (double d) { return 0.25 * pi * d * d; }

} // namespace

TEST(WoodChecks, TheMomentCapacityIsRUS1724E200s)
{
    // Appendix F, Douglas fir 55 ft class 1: 12.39 in and 124.6 ft-kips 30 ft from the top; 204.2 ft-kips at the groundline
    const WoodSection at30{12.39 * inch, 0.0, 0.0};
    EXPECT_NEAR(Fb * at30.modulus_x() / (kip * foot), 124.6, 0.2);
    EXPECT_NEAR(at30.area() / (inch * inch), 120.66, 0.1);
    const WoodSection ground{d_ground, 0.0, 0.0};
    EXPECT_NEAR(Fb * ground.modulus_x() / (kip * foot), 204.2, 0.2);
    EXPECT_EQ(ground.modulus_x(), ground.modulus_y());
    // a utilisation of 1 at that moment
    EXPECT_NEAR(wood_utilisation(ground, WoodForces{0.0, 204.2 * kip * foot, 0.0}, Fb), 1.0, 1e-3);
    // a rectangle 0.1 x 0.2: about x its depth bends, about y its width
    const WoodSection r{0.0, 0.1, 0.2};
    EXPECT_NEAR(r.area(), 0.02, 1e-15);
    EXPECT_NEAR(r.modulus_x(), 0.1 * 0.04 / 6.0, 1e-15);
    EXPECT_NEAR(r.modulus_y(), 0.2 * 0.01 / 6.0, 1e-15);
    EXPECT_TRUE(ground.validate("s").empty());
    EXPECT_TRUE(r.validate("s").empty());
    EXPECT_NE((WoodSection{0.0, 0.1, 0.0}).validate("s").find("the width and the depth"), std::string::npos);
    EXPECT_NE((WoodSection{0.3, 0.1, 0.0}).validate("s").find("a round section has no width or depth"), std::string::npos);
    EXPECT_NE((WoodSection{-0.3, 0.0, 0.0}).validate("s").find("the diameter"), std::string::npos);
}

TEST(WoodChecks, TheCharredSectionIsTheReducedCrossSectionMethods)
{
    // Koenig (2005): 0.65 mm/min, 13 mm after 20 min
    const double beta = 0.65e-3 / 60.0;
    const double d20 = beta * 1200.0;
    EXPECT_NEAR(d20, 0.013, 1e-12);
    // the zero-strength layer: 7 mm built up linearly over 20 min, or 10 mm at once
    EXPECT_NEAR(wood_effective_depth(true, d20, 1200.0, 0.007, 1200.0), 0.020, 1e-12);
    EXPECT_NEAR(wood_effective_depth(true, 0.5 * d20, 600.0, 0.007, 1200.0), 0.0065 + 0.0035, 1e-12);
    EXPECT_NEAR(wood_effective_depth(true, 2.0 * d20, 2400.0, 0.007, 1200.0), 0.026 + 0.007, 1e-12);
    EXPECT_NEAR(wood_effective_depth(true, 1.0e-4, 10.0, 0.010, 0.0), 0.0101, 1e-12);
    // a rectangle: the notional depth, 1.23 times the one-dimensional one
    EXPECT_NEAR(wood_effective_depth(false, d20, 1200.0, 0.007, 1200.0), 1.23 * 0.013 + 0.007, 1e-12);
    // nothing charred: nothing taken off, whatever the layer
    EXPECT_EQ(wood_effective_depth(true, 0.0, 0.0, 0.010, 0.0), 0.0);
    EXPECT_EQ(wood_effective_depth(false, 0.0, 500.0, 0.010, 0.0), 0.0);
    // the least width for the one-dimensional rate: 106 mm at 13 mm, the two branches meet there
    EXPECT_NEAR(wood_min_width(0.013), 0.106, 1e-12);
    EXPECT_NEAR(wood_min_width(0.013 - 1e-9), 8.15 * 0.013, 1e-7);
    EXPECT_NEAR(wood_min_width(0.020), 0.120, 1e-12);
    EXPECT_NEAR(wood_min_width(0.005), 0.04075, 1e-12);
    // the groundline of the RUS pole (371.1 mm) after 30 min: 19.5 mm of char and 7 mm, 318.1 mm left, 0.630 of S
    const WoodSection s{d_ground, 0.0, 0.0};
    const double depth = wood_effective_depth(true, beta * 1800.0, 1800.0, 0.007, 1200.0);
    EXPECT_NEAR(depth, 0.0265, 1e-12);
    bool through = true;
    const WoodSection left = wood_reduced_section(s, depth, wood_check_floor, through);
    EXPECT_FALSE(through);
    EXPECT_NEAR(left.diameter, 0.3181, 5e-5);
    EXPECT_NEAR(left.modulus_x() / s.modulus_x(), 0.630, 5e-4);
    // a rectangle loses twice the depth on each dimension
    const WoodSection r{0.0, 0.092, 0.238};
    const WoodSection rl = wood_reduced_section(r, 0.02, wood_check_floor, through);
    EXPECT_FALSE(through);
    EXPECT_NEAR(rl.width, 0.052, 1e-12);
    EXPECT_NEAR(rl.depth, 0.198, 1e-12);
    // charred through its width: the floor, flagged; the depth is still its own
    const WoodSection gone = wood_reduced_section(r, 0.05, wood_check_floor, through);
    EXPECT_TRUE(through);
    EXPECT_NEAR(gone.width, 0.01 * 0.092, 1e-15);
    EXPECT_NEAR(gone.depth, 0.138, 1e-12);
    // exactly through counts as through
    wood_reduced_section(WoodSection{0.2, 0.0, 0.0}, 0.1, wood_check_floor, through);
    EXPECT_TRUE(through);
}

TEST(WoodChecks, TheUtilisationIsTheStressOverTheBendingStrength)
{
    const WoodSection s{0.3, 0.0, 0.0};
    const double S = S_round(0.3), A = A_round(0.3);
    EXPECT_NEAR(wood_utilisation(s, WoodForces{0.0, 3.0e4, 4.0e4}, Fb), 5.0e4 / S / Fb, 1e-12);
    EXPECT_NEAR(wood_utilisation(s, WoodForces{-2.0e5, 3.0e4, -4.0e4}, Fb), (5.0e4 / S + 2.0e5 / A) / Fb, 1e-12);
    EXPECT_NEAR(wood_utilisation(s, WoodForces{2.0e5, 0.0, 0.0}, Fb), 2.0e5 / A / Fb, 1e-12);
    const WoodSection r{0.0, 0.1, 0.2};
    EXPECT_NEAR(wood_utilisation(r, WoodForces{0.0, 4.0e3, 0.0}, Fb), 4.0e3 / (0.1 * 0.04 / 6.0) / Fb, 1e-12);
    EXPECT_NEAR(wood_utilisation(r, WoodForces{0.0, 0.0, -4.0e3}, Fb), 4.0e3 / (0.2 * 0.01 / 6.0) / Fb, 1e-12);
    EXPECT_NEAR(wood_utilisation(r, WoodForces{1.0e4, 4.0e3, -4.0e3}, Fb),
                (4.0e3 / (0.1 * 0.04 / 6.0) + 4.0e3 / (0.2 * 0.01 / 6.0) + 1.0e4 / 0.02) / Fb, 1e-12);
    EXPECT_TRUE(std::isnan(wood_utilisation(s, WoodForces{std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0}, Fb)));
    EXPECT_TRUE(std::isnan(wood_utilisation(s, WoodForces{0.0, std::numeric_limits<double>::infinity(), 0.0}, Fb)));

    // a tapered segment, 0.34 m at mid-height and 0.32 m at its upper end (so 0.36 m at its lower end): the same
    // moment uses more of the upper end; a larger one at the lower end governs there
    MemberDesign d;
    d.member = 7; d.role = MemberRole::Wood; d.yield = Fb; d.pole_diameter = 0.34; d.pole_diameter_top = 0.32;
    const std::vector<WoodForces> equal{{0.0, 5.0e4, 0.0}, {0.0, 5.0e4, 0.0}};
    MemberCheck c = check_wood_member(d, 1.4, Ew, 0.0, 0.0, equal);
    EXPECT_EQ(c.member, 7);
    EXPECT_EQ(c.role, MemberRole::Wood);
    EXPECT_NEAR(c.utilisation, 5.0e4 / S_round(0.32) / Fb, 1e-12);
    EXPECT_NEAR(c.tension_capacity, Fb * A_round(0.34), 1e-6);
    EXPECT_FALSE(c.through);
    EXPECT_FALSE(c.thin);
    const std::vector<WoodForces> base{{-1.0e4, 9.0e4, 0.0}, {-1.0e4, 5.0e4, 0.0}};
    c = check_wood_member(d, 1.4, Ew, 0.0, 0.0, base);
    EXPECT_NEAR(c.utilisation, (9.0e4 / S_round(0.36) + 1.0e4 / A_round(0.36)) / Fb, 1e-12);
    EXPECT_NEAR(c.compression, 1.0e4, 1e-9);
    // charred 26.5 mm deep (19.5 mm of char): each end on its reduced diameter
    c = check_wood_member(d, 1.4, Ew, 0.0265, 0.0195, base);
    EXPECT_NEAR(c.utilisation, (9.0e4 / S_round(0.307) + 1.0e4 / A_round(0.307)) / Fb, 1e-12);
    EXPECT_NEAR(c.tension_capacity, Fb * A_round(0.287), 1e-6);
    EXPECT_FALSE(c.thin) << "0.287 m is over 2 x 19.5 mm + 80 mm";
    // 110 mm of char leaves 0.12 m at mid-height: under the least width for the one-dimensional rate (0.30 m), flagged
    c = check_wood_member(d, 1.4, Ew, 0.110, 0.110, base);
    EXPECT_FALSE(c.thin) << "the whole 0.36 m is over 2 x 110 mm + 80 mm: Eq. 5 is on the section, not on what is left";
    c = check_wood_member(d, 1.4, Ew, 0.145, 0.145, base);
    EXPECT_TRUE(c.thin) << "0.36 m is under 2 x 145 mm + 80 mm";
    // the 92 mm arm: thin from 8.15 d = 92 mm, a char depth of 11.3 mm
    EXPECT_FALSE(wood_thin(WoodSection{0.0, 0.092, 0.238}, 0.011));
    EXPECT_TRUE(wood_thin(WoodSection{0.0, 0.092, 0.238}, 0.012));
    EXPECT_FALSE(wood_thin(WoodSection{0.0, 0.092, 0.238}, 0.0));
    EXPECT_FALSE(c.through);
    // and charred through at its upper end
    c = check_wood_member(d, 1.4, Ew, 0.165, 0.155, base);
    EXPECT_TRUE(c.through);
    EXPECT_TRUE(std::isfinite(c.utilisation));
    EXPECT_GT(c.utilisation, 100.0);
    // a force that is not finite
    c = check_wood_member(d, 1.4, Ew, 0.0, 0.0, {{0.0, std::numeric_limits<double>::quiet_NaN(), 0.0}, {0.0, 0.0, 0.0}});
    EXPECT_TRUE(std::isnan(c.utilisation));
}

TEST(WoodPoleFrame, ASteppedCantileverDeflectsAsItsSectionsSay)
{
    WoodPoleSpec s = spec_of(wood_type(), H);
    s.segments = 8;
    const Built b = build(s);
    ASSERT_TRUE(b.frame);
    // one support at the base; the interface joint at the cross-arm; 8 shaft members, 1 of the peak, 4 of the cross-arm
    ASSERT_EQ(b.in.supports.size(), 1u);
    ASSERT_EQ(b.in.interface_joints.size(), 1u);
    ASSERT_EQ(b.in.members.size(), 13u);
    EXPECT_EQ(b.in.sections.size(), 13u) << "a property set per member";
    for (const auto& d : *b.designs) {
        EXPECT_EQ(d.role, MemberRole::Wood);
        EXPECT_NEAR(d.yield, Fb, held * Fb);
    }
    const double L = s.arm_height, dz = L / 8.0, P = 2.0e3;
    const std::size_t top = b.frame->node_of_joint(b.in.interface_joints[0]);
    EXPECT_NEAR(b.frame->node_position(top)[2], L, 1e-12);
    std::vector<double> loads(b.frame->num_dofs(), 0.0);
    loads[6 * top] = P;
    const FrameSolution st = b.frame->solve(loads, 0.0);
    double expected = 0.0, mass = 0.0;
    for (int i = 0; i < 8; ++i) {
        const double D = s.base_diameter + (s.top_diameter - s.base_diameter) * (i + 0.5) / 8.0;
        const double a = L - i * dz, c = L - (i + 1) * dz;
        expected += P * (a * a * a - c * c * c) / (3.0 * Ew * pi * D * D * D * D / 64.0);
        mass += rho * A_round(D) * dz;
        EXPECT_NEAR((*b.designs)[static_cast<std::size_t>(i)].pole_diameter, D, 1e-12) << i;
        EXPECT_NEAR((*b.designs)[static_cast<std::size_t>(i)].pole_diameter_top,
                    s.base_diameter + (s.top_diameter - s.base_diameter) * (i + 1.0) / 8.0, 1e-12) << i;
        EXPECT_EQ((*b.designs)[static_cast<std::size_t>(i)].wood_width, 0.0);
    }
    EXPECT_GT(expected, 0.1);
    EXPECT_NEAR(st.displacement[6 * top], expected, 1e-8 * expected);
    EXPECT_NEAR(st.reaction[0][0], -P, 1e-8 * P);
    EXPECT_NEAR(st.reaction[0][4], -P * L, 1e-8 * P * L);
    // the peak keeps the top diameter; the cross-arm is the timber, tip to tip through the shaft's axis
    EXPECT_NEAR((*b.designs)[8].pole_diameter, s.top_diameter, 1e-12);
    EXPECT_EQ((*b.designs)[8].pole_diameter_top, 0.0);
    for (std::size_t m = 9; m < 13; ++m) {
        EXPECT_EQ((*b.designs)[m].pole_diameter, 0.0);
        EXPECT_NEAR((*b.designs)[m].wood_width, 0.092, held);
        EXPECT_NEAR((*b.designs)[m].wood_depth, 0.238, held);
    }
    const double total = mass + rho * A_round(s.top_diameter) * s.peak + rho * 0.092 * 0.238 * s.arm_length;
    EXPECT_NEAR(b.frame->total_mass(), total, (1e-9 + held) * total);
    const FrameSolution w = b.frame->solve(std::vector<double>(b.frame->num_dofs(), 0.0), g);
    EXPECT_NEAR(w.reaction[0][2], total * g, (1e-8 + held) * total * g);
    // the design data's file
    const std::string file = (scratch() / "wood_members.dat").string();
    ASSERT_TRUE(write_wood_designs(file, *b.designs, "test"));
    std::ifstream in(file);
    std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    EXPECT_NE(text.find("MemberID  Role  Fb(Pa)  D(m)  DTop(m)  Width(m)  Depth(m)"), std::string::npos) << text;
    EXPECT_NE(text.find(" wood "), std::string::npos) << text;
}

TEST(WoodPoleFrame, RefusesDimensionsThatAreNotAPole)
{
    const WoodPoleSpec ok = spec_of(wood_type(), H);
    EXPECT_TRUE(ok.validate().empty()) << ok.validate();
    FrameInputs in;
    std::vector<MemberDesign> d;
    { WoodPoleSpec s = ok; s.top_diameter = 0.5; EXPECT_FALSE(wood_pole_frame(s, in, d).empty()); }
    { WoodPoleSpec s = ok; s.arm_length = 0.1; EXPECT_FALSE(wood_pole_frame(s, in, d).empty()); }
    { WoodPoleSpec s = ok; s.arm_width = 0.0; EXPECT_FALSE(wood_pole_frame(s, in, d).empty()); }
    { WoodPoleSpec s = ok; s.segments = 0; EXPECT_FALSE(wood_pole_frame(s, in, d).empty()); }
    { WoodPoleSpec s = ok; s.strength = 0.0; EXPECT_NE(wood_pole_frame(s, in, d).find("bending strengths"), std::string::npos); }
    { WoodPoleSpec s = ok; s.G = 0.0; EXPECT_NE(wood_pole_frame(s, in, d).find("E, G and density"), std::string::npos); }
    { WoodPoleSpec s = ok; s.peak = -1.0; EXPECT_FALSE(wood_pole_frame(s, in, d).empty()); }
    EXPECT_NEAR(ok.diameter_at(0.0), d_ground, 1e-15 + held);
    EXPECT_NEAR(ok.diameter_at(0.5 * H), 0.5 * (d_ground + d_top), 1e-12 + held);
    EXPECT_NEAR(ok.diameter_at(H + 0.3), d_top, 1e-15 + held);
}

TEST(WoodPoleTower, ItsMembersAreCheckedOnWhatTheFireLeaves)
{
    const TowerType type = wood_type();
    ASSERT_TRUE(type.validate().empty()) << type.validate();
    Tower tw = standing(type, static_cast<Real>(H));
    const Built b = build(spec_of(type, static_cast<double>(static_cast<Real>(H))));
    FrameTower ft(tw, b.frame, g, b.designs, "the wood pole", b.links);
    ASSERT_TRUE(ft.has_member_checks());
    EXPECT_TRUE(ft.has_reducible());
    ASSERT_EQ(ft.reduction().size(), b.designs->size());
    // a pull of 2 kN along the line at each tip of the cross-arm: M = 4 kN x H at the groundline, on its diameter there
    const double F = 2.0e3;
    tw.set_loads(std::vector<Real>(3 * tw.nodes().size(), Real(0.0)));
    tw.set_line_loads({{{static_cast<Real>(F), 0.0, 0.0}}, {{static_cast<Real>(F), 0.0, 0.0}}}, tw.attachments());
    auto checks = ft.member_checks(tw);
    ASSERT_EQ(checks.size(), b.designs->size());
    // the weight above a section is within the whole pole's: the axial part is under 2 % of the bending part
    const double M = 2.0 * F * H, W = ft.mass() * g;
    const double d1 = d_ground + 0.1 * (d_top - d_ground);
    const double at_ground = (M / S_round(d_ground) + W / A_round(d_ground)) / Fb;
    // a tapered pole's largest stress is above the groundline: the first segment's upper end, with 0.9 M on its
    // smaller diameter, uses more than its lower end
    const double W1 = W - rho * A_round((*b.designs)[0].pole_diameter) * 0.1 * H * g;
    const double cold = (0.9 * M / S_round(d1) + W1 / A_round(d1)) / Fb;
    EXPECT_GT(at_ground, 0.2);
    EXPECT_GT(cold, 1.01 * at_ground);
    EXPECT_NEAR(checks[0].utilisation, cold, (1e-6 + 10.0 * tol) * cold);
    for (const auto& c : checks) { EXPECT_EQ(c.role, MemberRole::Wood); EXPECT_FALSE(c.through); EXPECT_FALSE(c.thin); }
    // after 30 min of char at 0.65 mm/min with the 7 mm layer the same loads are checked on 318.1 mm
    std::vector<MemberChar> charred(b.designs->size());
    charred[0].depth = 0.0265; charred[0].char_depth = 0.0195;
    ft.set_check_char(charred);
    checks = ft.member_checks(tw);
    const double dr = d1 - 0.053;
    const double hot = (0.9 * M / S_round(dr) + W1 / A_round(dr)) / Fb;
    EXPECT_NEAR(checks[0].utilisation, hot, (1e-6 + 10.0 * tol) * hot);
    EXPECT_NEAR(hot / cold, std::pow(d1 / dr, 3), 0.002);
    EXPECT_GT(hot / cold, 1.6);
    ft.set_check_char({});
    const double second_cold = ft.member_checks(tw)[1].utilisation;
    EXPECT_NEAR(checks[1].utilisation, second_cold, 0.0) << "the second segment is not charred";
    EXPECT_GT(second_cold, 0.0);
    EXPECT_NEAR(ft.member_checks(tw)[0].utilisation, cold, (1e-6 + 10.0 * tol) * cold);

    // the timber cross-arm: a load at its +y tip, down and then along the line, without the frame's weight
    const std::size_t nm = b.designs->size();
    const std::size_t tip = b.frame->node_of_joint(b.in.joints.back().id);
    EXPECT_NEAR(b.frame->node_position(tip)[1], 1.5, 1e-12);
    const double P = 500.0, bw = 0.092, dp = 0.238;
    for (const int dir : {2, 0}) {
        std::vector<double> loads(b.frame->num_dofs(), 0.0);
        loads[6 * tip + static_cast<std::size_t>(dir)] = (dir == 2) ? -P : P;
        const auto arm = check_members(*b.frame, *b.designs, b.frame->solve(loads, 0.0).element_force, {});
        // the arm's root member runs from the shaft's axis: the moment there is P x 1.5 m
        const double S = (dir == 2) ? bw * dp * dp / 6.0 : dp * bw * bw / 6.0;
        EXPECT_NEAR(arm[nm - 2].utilisation, P * 1.5 / S / Fb, 1e-8) << dir;
        // the other side of the arm carries nothing
        EXPECT_NEAR(arm[nm - 4].utilisation, 0.0, 1e-10) << dir;
        // charred 10 mm (notional 12.3 mm) with a 10 mm layer: 22.3 mm off every face
        std::vector<MemberChar> ch(nm);
        ch[nm - 2].char_depth = 0.010;
        ch[nm - 2].depth = wood_effective_depth(false, 0.010, 100.0, 0.010, 0.0);
        EXPECT_NEAR(ch[nm - 2].depth, 0.0223, 1e-12);
        const auto burnt = check_members(*b.frame, *b.designs, b.frame->solve(loads, 0.0).element_force, {}, &ch);
        const double br = bw - 0.0446, drr = dp - 0.0446;
        const double Sr = (dir == 2) ? br * drr * drr / 6.0 : drr * br * br / 6.0;
        EXPECT_NEAR(burnt[nm - 2].utilisation, P * 1.5 / Sr / Fb, 1e-8 + held) << dir;
        EXPECT_FALSE(burnt[nm - 2].thin) << "92 mm is over 8.15 x 10 mm";
        EXPECT_NEAR(burnt[0].utilisation, arm[0].utilisation, 0.0) << "the shaft is not charred";
    }
}

TEST(WoodPoleTower, TheFrameIsRebuiltOnReducedSections)
{
    const TowerType type = wood_type();
    Tower tw = standing(type, static_cast<Real>(H));
    const Built b = build(spec_of(type, static_cast<double>(static_cast<Real>(H))));
    FrameTower ft(tw, b.frame, g, b.designs, "the wood pole", b.links);
    const std::size_t nm = b.designs->size(), n = b.frame->num_dofs();
    const double f0 = static_cast<double>(ft.frequency()), m0 = ft.mass();
    EXPECT_EQ(ft.state().size(), 1 + 4 * n + 2 * nm);
    // the lowest three segments lose 26.5 mm from their faces, the +y arm's root 22.3 mm
    std::vector<double> depth(nm, 0.0);
    depth[0] = depth[1] = depth[2] = 0.0265;
    depth[nm - 2] = 0.0223;
    ASSERT_TRUE(ft.set_reduction(depth).empty()) << ft.set_reduction(depth);
    EXPECT_EQ(ft.reduction(), depth);
    const auto& sec = ft.frame().inputs().sections;
    for (std::size_t m = 0; m < 3; ++m) { EXPECT_NEAR(sec[m].D, (*b.designs)[m].pole_diameter - 0.053, 1e-15) << m; }
    EXPECT_NEAR(sec[3].D, (*b.designs)[3].pole_diameter, 0.0);
    EXPECT_NEAR(sec[nm - 2].Sa, 0.092 - 0.0446, 1e-15 + held);
    EXPECT_NEAR(sec[nm - 2].Sb, 0.238 - 0.0446, 1e-15 + held);
    EXPECT_NEAR(sec[nm - 1].Sa, 0.092, held);
    EXPECT_LT(static_cast<double>(ft.frequency()), 0.97 * f0);
    // each member keeps its mass on its reduced section
    EXPECT_NEAR(ft.mass(), m0, 1e-9 * m0);
    EXPECT_NEAR(sec[0].rho, rho * std::pow((*b.designs)[0].pole_diameter / sec[0].D, 2), (1e-9 + held) * rho);
    EXPECT_NEAR(sec[nm - 2].rho, rho * 0.092 * 0.238 / (sec[nm - 2].Sa * sec[nm - 2].Sb), (1e-9 + held) * rho);
    EXPECT_NEAR(sec[3].rho, rho, held * rho);
    // the reduction is of the first sections, not of the last ones: the same depths again change nothing
    const double f1 = static_cast<double>(ft.frequency());
    ASSERT_TRUE(ft.set_reduction(depth).empty());
    EXPECT_NEAR(static_cast<double>(ft.frequency()), f1, 1e-12 * f1);
    // a fresh tower takes the state, with the reduced sections
    Tower tw2 = standing(type, static_cast<Real>(H));
    FrameTower other(tw2, b.frame, g, b.designs, "the wood pole", b.links);
    const std::vector<double> st = ft.state();
    ASSERT_EQ(st.size(), 1 + 4 * n + 2 * nm);
    ASSERT_TRUE(other.set_state(st));
    EXPECT_EQ(other.reduction(), depth);
    EXPECT_NEAR(static_cast<double>(other.frequency()), f1, 1e-12 * f1);
    EXPECT_EQ(other.state(), st);
    // a state of a run before the reduced sections (temperatures only, or the motion only) keeps the present ones
    // a state without the depths is another structure's (a steel pole of the same layout): refused
    std::vector<double> older(st.begin(), st.begin() + static_cast<long>(1 + 4 * n + nm));
    EXPECT_FALSE(other.set_state(older));
    EXPECT_FALSE(other.set_state(std::vector<double>(st.begin(), st.begin() + static_cast<long>(1 + 4 * n))));
    EXPECT_EQ(other.reduction(), depth);
    older.push_back(0.0);
    EXPECT_FALSE(other.set_state(older)) << "a size that is none of the three";
    // no dimension below a quarter of its first value
    std::vector<double> deep(nm, 0.0);
    deep[0] = 1.0; deep[nm - 2] = 0.04;
    ASSERT_TRUE(ft.set_reduction(deep).empty());
    EXPECT_NEAR(ft.frame().inputs().sections[0].D, FrameTower::reduction_floor * (*b.designs)[0].pole_diameter, 1e-15);
    EXPECT_NEAR(ft.frame().inputs().sections[nm - 2].Sa, FrameTower::reduction_floor * 0.092, 1e-15 + held);
    EXPECT_NEAR(ft.frame().inputs().sections[nm - 2].Sb, 0.238 - 0.08, 1e-15 + held);
    // refused: a negative depth, a depth that is not finite, the wrong count; nothing changes
    const std::vector<double> before = ft.reduction();
    { std::vector<double> bad = depth; bad[1] = -0.01; EXPECT_NE(ft.set_reduction(bad).find("member 2 has a depth that is not finite and >= 0"), std::string::npos); }
    { std::vector<double> bad = depth; bad[1] = std::numeric_limits<double>::quiet_NaN(); EXPECT_FALSE(ft.set_reduction(bad).empty()); }
    EXPECT_NE(ft.set_reduction(std::vector<double>(nm + 1, 0.0)).find("depths for"), std::string::npos);
    EXPECT_EQ(ft.reduction(), before);

    // a steel pole has no wood: nothing to reduce, and its state has no depths
    TowerType steel;
    steel.name = "pole"; steel.structure = "pole";
    steel.base_width = Real(0.9); steel.top_width = Real(0.4); steel.pole_wall = Real(0.01); steel.pole_sides = 12;
    steel.arm_length = Real(6.0); steel.arm_tube = {Real(0.25), Real(0.008)}; steel.peak = Real(2.0); steel.segments = 10;
    steel.damping_ratio = Real(0.3); steel.yield_strength = Real(4.48e8);
    ASSERT_TRUE(steel.validate().empty()) << steel.validate();
    PoleSpec ps;
    ps.base_diameter = 0.9; ps.top_diameter = 0.4; ps.wall = 0.01; ps.sides = 12; ps.arm_height = 24.0; ps.arm_length = 6.0;
    ps.arm_diameter = 0.25; ps.arm_wall = 0.008; ps.peak = 2.0; ps.segments = 10; ps.yield = 4.48e8;
    FrameInputs pin;
    std::vector<MemberDesign> pd;
    std::vector<int> pj;
    ASSERT_TRUE(pole_frame(ps, pin, pd, &pj).empty());
    std::string err;
    std::shared_ptr<const Frame> pf(Frame::create(pin, err));
    ASSERT_TRUE(pf) << err;
    std::vector<std::size_t> pl;
    for (const int id : pj) { pl.push_back(pf->node_of_joint(id)); }
    Tower ptw("p1", steel, P3{{100.0, 200.0, 50.0}}, Real(24.0), P3{{0.0, 1.0, 0.0}});
    ptw.add_attachment(P3{{100.0, 197.0, 74.0}});
    ptw.add_attachment(P3{{100.0, 203.0, 74.0}});
    FrameTower pft(ptw, pf, g, std::make_shared<const std::vector<MemberDesign>>(pd), "the pole", pl);
    EXPECT_FALSE(pft.has_reducible());
    EXPECT_TRUE(pft.reduction().empty());
    EXPECT_EQ(pft.state().size(), 1 + 4 * pf->num_dofs() + pd.size());
    EXPECT_NE(pft.set_reduction(std::vector<double>(pd.size(), 0.0)).find("has no wood or concrete members to reduce"), std::string::npos);
}

TEST(WoodPoleTower, ARebuildKeepsTheMemberForcesAndTheDampingRatio)
{
    const TowerType type = wood_type();
    ASSERT_EQ(type.damping_ratio, Real(0.05));
    Tower tw = standing(type, static_cast<Real>(H));
    const Built b = build(spec_of(type, static_cast<double>(static_cast<Real>(H))));
    FrameTower ft(tw, b.frame, g, b.designs, "the wood pole", b.links);
    const std::size_t nm = b.designs->size();
    // settled under a pull of 2 kN along the line at each tip of the cross-arm
    const std::vector<Real> fd(3 * tw.nodes().size(), Real(0.0));
    const std::vector<P3> pulls{{{Real(2.0e3), Real(0.0), Real(0.0)}}, {{Real(2.0e3), Real(0.0), Real(0.0)}}};
    tw.set_loads(fd);
    tw.set_line_loads(pulls, tw.attachments());
    const double f0 = static_cast<double>(ft.frequency());
    for (int n = 0; n < 4000; ++n) { ft.step(static_cast<Real>(1.0 / (20.0 * f0)), fd, pulls); }
    const double u0 = ft.member_checks(tw)[0].utilisation;
    ASSERT_GT(u0, 0.2);
    P3 x0{};
    ASSERT_TRUE(ft.arm_centre_displacement(x0));
    // the shaft loses 60 mm from its faces: 0.25 m left of 0.37 m at the ground, a stiffness step of over 75 %
    std::vector<double> depth(nm, 0.0);
    for (std::size_t m = 0; m + 5 < nm; ++m) { depth[m] = 0.06; }
    ASSERT_TRUE(ft.set_reduction(depth).empty());
    const double f1 = static_cast<double>(ft.frequency());
    ASSERT_LT(f1, 0.6 * f0);
    // the pole is statically determinate: the forces under the same loads do not depend on its stiffness, at once
    // (the position kept instead would drop them by the stiffness step) and over the next periods (no swing starts)
    EXPECT_NEAR(ft.member_checks(tw)[0].utilisation, u0, (1e-6 + 10.0 * tol) * u0);
    P3 x1{};
    ASSERT_TRUE(ft.arm_centre_displacement(x1));
    EXPECT_GT(static_cast<double>(x1[0]), 2.0 * static_cast<double>(x0[0])) << "the softer pole stands further over";
    const double h = 1.0 / (40.0 * f1);
    for (int n = 0; n < 120; ++n) {
        ft.step(static_cast<Real>(h), fd, pulls);
        ASSERT_NEAR(ft.member_checks(tw)[0].utilisation, u0, (1e-5 + 100.0 * tol) * u0) << n;
    }
    // let go, the pole swings at its new frequency with the damping ratio it was given: successive peaks of the same
    // side fall by exp(-2 pi zeta / sqrt(1 - zeta^2)) = 0.730 (the cold frame's coefficients would give 0.56)
    const std::vector<P3> none{{{Real(0.0), Real(0.0), Real(0.0)}}, {{Real(0.0), Real(0.0), Real(0.0)}}};
    tw.set_line_loads(none, tw.attachments());
    std::vector<double> peaks;
    double before = 0.0, last = 0.0;
    for (int n = 0; n < 40 * 6; ++n) {
        ft.step(static_cast<Real>(h), fd, none);
        P3 x{};
        ASSERT_TRUE(ft.arm_centre_displacement(x));
        const double now = static_cast<double>(x[0]);
        if (n > 1 && last > before && last > now && last > 0.0) { peaks.push_back(last); }
        before = last; last = now;
    }
    ASSERT_GE(peaks.size(), 3u);
    const double decay = std::exp(-2.0 * pi * 0.05 / std::sqrt(1.0 - 0.05 * 0.05));
    EXPECT_NEAR(peaks[1] / peaks[0], decay, 0.03);
    EXPECT_NEAR(peaks[2] / peaks[1], decay, 0.03);
}

TEST(WoodPoleTower, ItsDragNodesCarryTheShaftAndTheTimber)
{
    TowerType t = wood_type();
    t.segments = 40; t.peak = Real(0.0);
    ASSERT_TRUE(t.validate().empty()) << t.validate();
    const Tower tw("w", t, P3{{0.0, 0.0, 0.0}}, static_cast<Real>(H), P3{{0.0, 1.0, 0.0}});
    ASSERT_EQ(tw.nodes().size(), 40u + static_cast<std::size_t>(TowerType::arm_segments));
    // RUS Bulletin 1724E-200 Table F-1: the wind on this pole gives 1.0 ft-kips at the groundline per psf
    // (its Eq.: F h^2 (2 d_t + d_g) / 6 = 996 ft-lb)
    double moment = 0.0;
    for (std::size_t i = 0; i < 40; ++i) {
        const MemberNode& n = tw.nodes()[i];
        EXPECT_EQ(n.drag_coefficient, Real(1.0)) << "a round shaft";
        EXPECT_EQ(n.diagonal_gain, Real(0.0));
        moment += 1.0 * psf * static_cast<double>(n.drag_width) * static_cast<double>(n.length) * static_cast<double>(n.pos[2]);
    }
    EXPECT_NEAR(moment / (kip * foot), 0.996, 0.002);
    EXPECT_NEAR(moment, psf * H * H * (2.0 * d_top + d_ground) / 6.0, 2e-3 * moment);
    // the cross-arm: the timber's vertical depth faces the wind, with the flat-surface coefficient 0.004 / 0.00256
    EXPECT_EQ(t.arm_face(), Real(0.238));
    double arm = 0.0;
    for (std::size_t i = 40; i < tw.nodes().size(); ++i) {
        const MemberNode& n = tw.nodes()[i];
        EXPECT_EQ(n.drag_width, Real(0.238));
        EXPECT_NEAR(static_cast<double>(n.drag_coefficient), 1.5625, 1e-6);
        arm += static_cast<double>(n.length);
    }
    EXPECT_NEAR(arm, 3.0 - d_top, 1e-5);
    EXPECT_EQ(TowerType::flat_force_coefficient, Real(0.004 / 0.00256));
}

TEST(TowerType, AWoodPolesKeysAreChecked)
{
    auto refused = [] (const TowerType& t, const std::string& part) {
        const std::string e = t.validate();
        EXPECT_NE(e.find(part), std::string::npos) << "expected '" << part << "' in: " << e;
    };
    const TowerType ok = wood_type();
    EXPECT_TRUE(ok.validate().empty()) << ok.validate();
    EXPECT_TRUE(ok.is_wood());
    EXPECT_TRUE(ok.is_pole());
    EXPECT_TRUE(ok.has_frame());
    EXPECT_TRUE(ok.moves());
    EXPECT_EQ(ok.force_coefficient(), Real(1.0));
    // the defaults: 0.65 mm/min, a 7 mm layer built up over 20 min, G = E / 16, the arm's strength the shaft's
    EXPECT_EQ(ok.char_rate, Real(0.65));
    // EN 1995-1-2 (2004): 7 mm built up over 20 min
    EXPECT_EQ(ok.zero_strength_layer, Real(0.007));
    EXPECT_EQ(ok.zero_strength_time, Real(1200.0));
    EXPECT_NEAR(static_cast<double>(ok.wood_shear()), Ew / 16.0, 1e-6 * Ew);
    EXPECT_EQ(ok.arm_bending_strength(), ok.wood_strength);
    { TowerType t = ok; t.wood_shear_modulus = Real(7.0e8); t.arm_strength = Real(5.1e7); EXPECT_TRUE(t.validate().empty());
      EXPECT_EQ(t.wood_shear(), Real(7.0e8)); EXPECT_EQ(t.arm_bending_strength(), Real(5.1e7)); }
    // without a fire model the onset flux need not be given
    { TowerType t = ok; t.char_onset_flux = Real(0.0); EXPECT_TRUE(t.validate().empty()) << t.validate(); }
    // the keys of the other structures
    { TowerType t = ok; t.solidity = Real(0.2); refused(t, "conductors.wood.solidity is not given with conductors.wood.structure = wood_pole"); }
    { TowerType t = ok; t.frame_panels = 6; refused(t, "frame_panels is not given with"); }
    { TowerType t = ok; t.frame_file = "f.dat"; refused(t, "frame_file is not given with"); }
    { TowerType t = ok; t.member_file = "m.dat"; refused(t, "member_file is not given with"); }
    { TowerType t = ok; t.leg_spacing = Real(1.0); refused(t, "leg_spacing is not given with"); }
    { TowerType t = ok; t.allowable_uplift = Real(1.0e5); refused(t, "allowable_uplift is not given with"); }
    { TowerType t = ok; t.allowable_compression = Real(1.0e5); refused(t, "allowable_compression is not given with"); }
    { TowerType t = ok; t.frequency_given = true; refused(t, "frequency is not given with"); }
    { TowerType t = ok; t.weight = Real(1.0e4); refused(t, "weight is not given with"); }
    { TowerType t = ok; t.arm_depth = Real(0.3); refused(t, "arm_depth is not given with"); }
    { TowerType t = ok; t.pole_wall = Real(0.01); refused(t, "pole_wall is not given with"); }
    { TowerType t = ok; t.pole_sides = 12; refused(t, "pole_sides is not given with"); }
    { TowerType t = ok; t.arm_tube = {Real(0.2), Real(0.01)}; refused(t, "arm_tube is not given with"); }
    { TowerType t = ok; t.yield_strength = Real(3.0e8); refused(t, "yield_strength is not given with"); }
    { TowerType t = ok; t.steel_temperature = Real(400.0); refused(t, "steel_temperature is not given with"); }
    { TowerType t = ok; t.arm_outside_shaft = false; refused(t, "arm_outside_shaft = false is not given with"); }
    // the wood pole's own keys
    { TowerType t = ok; t.wood_strength = Real(0.0); refused(t, "conductors.wood.wood_strength must be finite and positive"); }
    { TowerType t = ok; t.wood_modulus = Real(-1.0); refused(t, "wood_modulus must be finite and positive"); }
    { TowerType t = ok; t.wood_density = Real(0.0); refused(t, "wood_density must be finite and positive"); }
    { TowerType t = ok; t.wood_shear_modulus = Real(-1.0); refused(t, "wood_shear_modulus must be finite and >= 0"); }
    { TowerType t = ok; t.arm_strength = Real(-1.0); refused(t, "arm_strength must be finite and >= 0"); }
    { TowerType t = ok; t.arm_timber = {Real(0.1)}; refused(t, "arm_timber needs two values"); }
    { TowerType t = ok; t.arm_timber = {}; refused(t, "arm_timber needs two values"); }
    { TowerType t = ok; t.arm_timber = {Real(0.1), Real(0.0)}; refused(t, "arm_timber's width and depth must be finite and positive"); }
    { TowerType t = ok; t.arm_length = Real(0.2); refused(t, "arm_length must be finite and exceed top_width"); }
    { TowerType t = ok; t.top_width = Real(0.5); refused(t, "top_width must be finite, positive and at most base_width"); }
    { TowerType t = ok; t.peak = Real(-0.1); refused(t, "peak must be finite and >= 0"); }
    { TowerType t = ok; t.segments = 0; refused(t, "segments must be in [1, 200]"); }
    { TowerType t = ok; t.segments = 201; refused(t, "segments must be in [1, 200]"); }
    // (0.3711 - 0.2182) / segments must be at most 0.3 x 0.2182: 3 segments and no fewer
    { TowerType t = ok; t.segments = 2; refused(t, "conductors.wood.segments = 2 is too few for the shaft's taper"); refused(t, "give at least 3 segments"); }
    { TowerType t = ok; t.segments = 3; EXPECT_TRUE(t.validate().empty()) << t.validate(); }
    { TowerType t = ok; t.damping_ratio = Real(0.0); refused(t, "damping_ratio must be in (0, 1)"); }
    { TowerType t = ok; t.allowable_overturning = Real(-1.0); refused(t, "allowable_overturning must be finite and >= 0"); }
    { TowerType t = ok; t.allowable_overturning = Real(2.0e5); EXPECT_TRUE(t.validate().empty()) << t.validate(); }
    { TowerType t = ok; t.char_rate = Real(0.0); refused(t, "conductors.wood.char_rate must be in (0, 3]"); }
    { TowerType t = ok; t.char_rate = Real(3.1); refused(t, "char_rate must be in (0, 3]"); }
    { TowerType t = ok; t.char_rate = Real(3.0); EXPECT_TRUE(t.validate().empty()) << t.validate(); }
    { TowerType t = ok; t.char_onset_flux = Real(12.5); refused(t, "char_onset_flux must be in [1000, 200000] (W/m^2, not kW/m^2"); }
    { TowerType t = ok; t.char_onset_flux = Real(2.1e5); refused(t, "char_onset_flux must be in [1000, 200000]"); }
    { TowerType t = ok; t.char_onset_flux = Real(-1.0); refused(t, "char_onset_flux must be in [1000, 200000]"); }
    { TowerType t = ok; t.zero_strength_layer = Real(-0.001); refused(t, "zero_strength_layer must be in [0, 0.05]"); }
    { TowerType t = ok; t.zero_strength_layer = Real(0.06); refused(t, "zero_strength_layer must be in [0, 0.05]"); }
    { TowerType t = ok; t.zero_strength_layer = Real(0.0); EXPECT_TRUE(t.validate().empty()) << t.validate(); }
    { TowerType t = ok; t.zero_strength_layer = Real(0.05); EXPECT_TRUE(t.validate().empty()) << "the upper bound is in the range: " << t.validate(); }
    { TowerType t = ok; t.zero_strength_time = Real(-1.0); refused(t, "zero_strength_time must be in [0, 7200]"); }
    { TowerType t = ok; t.zero_strength_time = Real(7300.0); refused(t, "zero_strength_time must be in [0, 7200]"); }
    // a wood key on a steel pole or a lattice tower
    TowerType steel;
    steel.name = "pole"; steel.structure = "pole";
    steel.base_width = Real(0.9); steel.top_width = Real(0.4); steel.pole_wall = Real(0.01); steel.pole_sides = 12;
    steel.arm_length = Real(6.0); steel.arm_tube = {Real(0.25), Real(0.008)}; steel.segments = 10; steel.damping_ratio = Real(0.3);
    ASSERT_TRUE(steel.validate().empty()) << steel.validate();
    EXPECT_FALSE(steel.is_wood());
    { TowerType t = steel; t.wood_strength = Real(5.0e7); refused(t, "conductors.pole.wood_strength needs conductors.pole.structure = wood_pole"); }
    { TowerType t = steel; t.wood_modulus = Real(1.0e10); refused(t, "wood_modulus needs"); }
    { TowerType t = steel; t.wood_shear_modulus = Real(1.0e9); refused(t, "wood_shear_modulus needs"); }
    { TowerType t = steel; t.wood_density = Real(500.0); refused(t, "wood_density needs"); }
    { TowerType t = steel; t.arm_timber = {Real(0.1), Real(0.2)}; refused(t, "arm_timber needs"); }
    { TowerType t = steel; t.arm_strength = Real(5.0e7); refused(t, "arm_strength needs"); }
    { TowerType t = steel; t.char_rate_given = true; refused(t, "char_rate needs"); }
    { TowerType t = steel; t.char_onset_flux = Real(1.25e4); refused(t, "char_onset_flux needs"); }
    { TowerType t = steel; t.zero_strength_layer_given = true; refused(t, "zero_strength_layer needs"); }
    { TowerType t = steel; t.zero_strength_time_given = true; refused(t, "zero_strength_time needs"); }
}

TEST(WoodChar, AMemberCharsWhileTheFireIsOverTheOnsetFlux)
{
    WoodCharSettings s;
    s.onset_flux = 12500.0;
    EXPECT_NEAR(s.rate, 0.65e-3 / 60.0, 1e-18);
    EXPECT_EQ(s.layer, 0.007);
    EXPECT_EQ(s.build_time, 1200.0);
    EXPECT_TRUE(erf_conductors::check(s, "w: ").empty());
    double depth = 0.0, exposed = 0.0;
    // under the onset flux: nothing
    erf_conductors::char_step(s, 12499.0, 60.0, depth, exposed);
    EXPECT_EQ(depth, 0.0);
    EXPECT_EQ(exposed, 0.0);
    // at and over it: 20 min at 0.65 mm/min is 13 mm (Koenig 2005), whatever the flux above the onset
    for (int i = 0; i < 20; ++i) { erf_conductors::char_step(s, (i % 2 == 0) ? 12500.0 : 9.0e4, 60.0, depth, exposed); }
    EXPECT_NEAR(depth, 0.013, 1e-12);
    EXPECT_NEAR(exposed, 1200.0, 1e-9);
    // the fire passes: the depth stays
    erf_conductors::char_step(s, 0.0, 3600.0, depth, exposed);
    EXPECT_NEAR(depth, 0.013, 1e-12);
    EXPECT_NEAR(exposed, 1200.0, 1e-9);
    // the settings' ranges
    { WoodCharSettings b = s; b.rate = 0.0; EXPECT_NE(erf_conductors::check(b, "w: ").find("w: char_rate must be in (0, 3]"), std::string::npos); }
    { WoodCharSettings b = s; b.rate = 3.1e-3 / 60.0; EXPECT_NE(erf_conductors::check(b, "w: ").find("char_rate"), std::string::npos); }
    { WoodCharSettings b = s; b.rate = 3.0e-3 / 60.0; EXPECT_TRUE(erf_conductors::check(b, "w: ").empty()); }
    { WoodCharSettings b = s; b.onset_flux = 0.0; EXPECT_NE(erf_conductors::check(b, "w: ").find("char_onset_flux must be given"), std::string::npos); }
    { WoodCharSettings b = s; b.onset_flux = 3.0e5; EXPECT_NE(erf_conductors::check(b, "w: ").find("char_onset_flux"), std::string::npos); }
    { WoodCharSettings b = s; b.layer = static_cast<double>(Real(0.05)); EXPECT_TRUE(erf_conductors::check(b, "w: ").empty()); }
    { WoodCharSettings b = s; b.layer = 0.06; EXPECT_NE(erf_conductors::check(b, "w: ").find("zero_strength_layer"), std::string::npos); }
    { WoodCharSettings b = s; b.build_time = -1.0; EXPECT_NE(erf_conductors::check(b, "w: ").find("zero_strength_time"), std::string::npos); }
    // the stiffness change between two depths: the fourth power of the diameters left, no further than the floor
    const WoodSection r{0.3, 0.0, 0.0};
    EXPECT_NEAR(erf_conductors::wood_stiffness_change(r, 0.0, 0.015, 0.25), 1.0 - std::pow(0.9, 4), 1e-12);
    EXPECT_NEAR(erf_conductors::wood_stiffness_change(r, 0.015, 0.03, 0.25), 1.0 - std::pow(0.24 / 0.27, 4), 1e-12);
    EXPECT_EQ(erf_conductors::wood_stiffness_change(r, 0.2, 0.3, 0.25), 0.0);
    // a rectangle: on its narrower dimension
    EXPECT_NEAR(erf_conductors::wood_stiffness_change(WoodSection{0.0, 0.1, 0.2}, 0.0, 0.01, 0.25), 1.0 - std::pow(0.8, 4), 1e-12);
    // its width at the floor (25 mm): the depth, still going from 120 to 80 mm, is seen
    EXPECT_NEAR(erf_conductors::wood_stiffness_change(WoodSection{0.0, 0.1, 0.2}, 0.04, 0.06, 0.25), 1.0 - std::pow(80.0 / 120.0, 4), 1e-12);
}

TEST(WoodChar, ItStepsTheDepthsRebuildsTheFrameAndComesBackFromACheckpoint)
{
    const TowerType type = wood_type();
    Tower tw = standing(type, static_cast<Real>(H));
    const Built b = build(spec_of(type, static_cast<double>(static_cast<Real>(H))));
    FrameTower ft(tw, b.frame, g, b.designs, "the wood pole", b.links);
    const std::size_t nm = b.designs->size();
    const std::string dir = (scratch() / "diag").string();
    std::filesystem::create_directories(dir);
    WoodCharSettings s;
    s.onset_flux = 12500.0;
    // the constant layer of 10 mm, there as soon as a member has charred (not the defaults)
    s.layer = 0.010; s.build_time = 0.0;
    WoodChar wc({"w1"}, {s}, {*b.designs}, 0.05, dir);
    EXPECT_FALSE(wc.started());
    std::vector<FrameTower*> frames{&ft};
    tw.set_loads(std::vector<Real>(3 * tw.nodes().size(), Real(0.0)));
    tw.set_line_loads({{{Real(2.0e3), 0.0, 0.0}}, {{Real(2.0e3), 0.0, 0.0}}}, tw.attachments());
    const double u0 = ft.member_checks(tw)[0].utilisation;
    const double f0 = static_cast<double>(ft.frequency());
    // no fire: nothing chars, the frame stays
    std::vector<std::vector<double>> E{std::vector<double>(nm, 0.0)};
    wc.advance(0.0, 60.0, frames, E, true);
    EXPECT_TRUE(wc.started());
    EXPECT_EQ(wc.depth(0, 0), 0.0);
    EXPECT_EQ(wc.rebuilds(0), 0);
    EXPECT_EQ(ft.member_checks(tw)[0].utilisation, u0);
    // 20 kW/m^2 on the base segment, 12 kW/m^2 (under the onset) on the next: the first step takes 0.65 mm of char and
    // the 10 mm layer, the checks follow, and the stiffness has moved past 5 %: the frame is rebuilt
    E[0][0] = 2.0e4; E[0][1] = 1.2e4;
    wc.advance(60.0, 60.0, frames, E, true);
    const double D = (*b.designs)[0].pole_diameter;
    EXPECT_NEAR(wc.depth(0, 0), 0.65e-3, 1e-15);
    EXPECT_NEAR(wc.exposed(0, 0), 60.0, 1e-12);
    EXPECT_EQ(wc.depth(0, 1), 0.0);
    EXPECT_NEAR(wc.charred(0, 0).depth, 0.01065, 1e-15);
    EXPECT_NEAR(wc.charred(0, 0).char_depth, 0.65e-3, 1e-15);
    EXPECT_EQ(wc.charred(0, 1).depth, 0.0);
    EXPECT_GT(1.0 - std::pow((D - 0.0213) / D, 4), 0.05);
    EXPECT_EQ(wc.rebuilds(0), 1);
    EXPECT_NEAR(ft.reduction()[0], 0.01065, 1e-15);
    EXPECT_EQ(ft.reduction()[1], 0.0);
    EXPECT_LT(static_cast<double>(ft.frequency()), f0);
    // (the first segment's upper end governs: 0.9 of the groundline moment on its diameter, less 21.3 mm)
    const double dg = d_ground + 0.1 * (d_top - d_ground) - 0.0213;
    const double u1 = 0.9 * 4.0e3 * H / S_round(dg) / Fb;
    EXPECT_NEAR(ft.member_checks(tw)[0].utilisation, u1, 0.02 * u1) << "the bending part; the weight adds under 2 %";
    EXPECT_GT(u1, 1.15 * u0);
    // three more steps: the checks follow each one, the frame waits (its stiffness is within 5 % of the built one)
    for (int i = 0; i < 3; ++i) { wc.advance(120.0 + 60.0 * i, 60.0, frames, E, false); }
    EXPECT_NEAR(wc.depth(0, 0), 4.0 * 0.65e-3, 1e-15);
    EXPECT_LT(1.0 - std::pow((D - 0.0252) / (D - 0.0213), 4), 0.05);
    EXPECT_EQ(wc.rebuilds(0), 1);
    EXPECT_NEAR(ft.reduction()[0], 0.01065, 1e-15);
    EXPECT_GT(ft.member_checks(tw)[0].utilisation, u1);
    // the fifth: past 5 %
    wc.advance(300.0, 60.0, frames, E, true);
    EXPECT_GT(1.0 - std::pow((D - 0.0265) / (D - 0.0213), 4), 0.05);
    EXPECT_EQ(wc.rebuilds(0), 2);
    EXPECT_NEAR(ft.reduction()[0], 5.0 * 0.65e-3 + 0.010, 1e-15);

    // the logs: a header and the rows of the steps that wrote one (the first always does)
    const auto logs = wc.log_files();
    ASSERT_EQ(logs.size(), 2u);
    EXPECT_EQ(logs[0], dir + "/wood_char.dat");
    EXPECT_EQ(logs[1], dir + "/tower_w1_member_char.dat");
    {
        std::ifstream in(logs[0]);
        std::string line;
        std::vector<std::string> rows;
        while (std::getline(in, line)) { rows.push_back(line); }
        ASSERT_EQ(rows.size(), 4u);
        EXPECT_EQ(rows[0], "# time tower char_max_m member_of_max exposed_max_s E_fire_max_W_m2 section_left_min rebuilds charred_through thin");
        std::istringstream last(rows.back());
        double t = 0.0, dmax = 0.0, xmax = 0.0, Emax = 0.0, left = 0.0;
        std::string name;
        int member = 0, through = -1, thin = -1;
        long rebuilds = 0;
        ASSERT_TRUE(last >> t >> name >> dmax >> member >> xmax >> Emax >> left >> rebuilds >> through >> thin);
        EXPECT_NEAR(t, 360.0, 1e-9);
        EXPECT_EQ(name, "w1");
        EXPECT_NEAR(dmax, 5.0 * 0.65e-3, 1e-12);
        EXPECT_EQ(member, 1);
        EXPECT_NEAR(xmax, 300.0, 1e-9);
        EXPECT_NEAR(Emax, 2.0e4, 1e-6);
        EXPECT_NEAR(left, (D - 0.0265) / D, 1e-9);
        EXPECT_EQ(rebuilds, 2);
        EXPECT_EQ(through, 0);
        EXPECT_EQ(thin, 0);
    }
    {
        std::ifstream in(logs[1]);
        std::string line;
        int rows = 0;
        while (std::getline(in, line)) { ++rows; }
        EXPECT_EQ(rows, 4);
    }

    // the checkpoint restores the depths, the exposure times and the count to the bit
    const std::string chk = (scratch() / "chk").string();
    std::filesystem::create_directories(chk);
    wc.write_checkpoint(chk);
    WoodChar back({"w1"}, {s}, {*b.designs}, 0.05, dir);
    back.restore(chk);
    EXPECT_TRUE(back.started());
    for (std::size_t m = 0; m < nm; ++m) {
        EXPECT_EQ(back.depth(0, m), wc.depth(0, m)) << m;
        EXPECT_EQ(back.exposed(0, m), wc.exposed(0, m)) << m;
    }
    EXPECT_EQ(back.rebuilds(0), 2);
    // a restarted run: a fresh tower takes the frame's state, the checks the char depths, and the next step matches
    Tower tw2 = standing(type, static_cast<Real>(H));
    FrameTower ft2(tw2, b.frame, g, b.designs, "the wood pole", b.links);
    ASSERT_TRUE(ft2.set_state(ft.state()));
    ft2.set_check_char(back.charred(0));
    tw2.set_loads(std::vector<Real>(3 * tw2.nodes().size(), Real(0.0)));
    tw2.set_line_loads({{{Real(2.0e3), 0.0, 0.0}}, {{Real(2.0e3), 0.0, 0.0}}}, tw2.attachments());
    EXPECT_EQ(ft2.member_checks(tw2)[0].utilisation, ft.member_checks(tw)[0].utilisation);
    std::vector<FrameTower*> frames2{&ft2};
    wc.advance(360.0, 60.0, frames, E, true);
    back.advance(360.0, 60.0, frames2, E, true);
    EXPECT_EQ(back.depth(0, 0), wc.depth(0, 0));
    EXPECT_EQ(back.rebuilds(0), wc.rebuilds(0));
    EXPECT_EQ(ft2.member_checks(tw2)[0].utilisation, ft.member_checks(tw)[0].utilisation);
    // a checkpoint without the file: the depths start at zero
    const std::string empty = (scratch() / "chk_empty").string();
    std::filesystem::create_directories(empty);
    WoodChar none({"w1"}, {s}, {*b.designs}, 0.05, dir);
    none.restore(empty);
    EXPECT_FALSE(none.started());
    EXPECT_EQ(none.depth(0, 0), 0.0);
    // before its first step it writes no checkpoint
    none.write_checkpoint(empty);
    EXPECT_FALSE(std::filesystem::exists(empty + "/wood_char"));

    // refused: another pole's checkpoint, an irradiance that is not finite, no onset flux, a member that is not wood
    WoodChar other({"w2"}, {s}, {*b.designs}, 0.05, dir);
    EXPECT_NE(erf_gtest::abort_message([&] { other.restore(chk); }).find("does not match wood pole w2"), std::string::npos);
    E[0][2] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_NE(erf_gtest::abort_message([&] { wc.advance(420.0, 60.0, frames, E, false); }).find("wood pole w1, member 3: the fire's irradiance is not finite"),
              std::string::npos);
    WoodCharSettings off;
    EXPECT_NE(erf_gtest::abort_message([&] { WoodChar bad({"w1"}, {off}, {*b.designs}, 0.05, dir); }).find("wood pole w1: char_onset_flux must be given"),
              std::string::npos);
    std::vector<MemberDesign> steel = *b.designs;
    steel[3].role = MemberRole::Pole;
    EXPECT_NE(erf_gtest::abort_message([&] { WoodChar bad({"w1"}, {s}, {steel}, 0.05, dir); }).find("member 4 is not wood"), std::string::npos);
}
