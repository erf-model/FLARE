// A wood H-frame as a tower (conductors.<type>.structure = wood_h_frame): two wood poles on two foundations,
// a timber cross-arm hinged to them and an X-brace (ERF_WoodHFrame.H), its braces' column check
// (wood_column_load()), its two foundations' loads (FrameTower::foundation()) and its charring.
//
// WoodHFrame.TheCrossbraceColumnLoadIsRUS1724E200sTable13_3: the three crossbraces of RUS Bulletin 1724E-200
//   Table 13-3 (E = 1.8e6 psi, poles of 1 ft at 12.5, 15.5 and 19.5 ft, braces at 45 degrees) have the
//   table's unbraced lengths (97.6, 123.1 and 157 in) and column loads (26,100, 20,200 and 21,600 lb, the
//   last within the table's rounding of r to 1.05 in); the generated braces carry that length.
// WoodHFrame.TheGeneratedFrameIsTwoPolesAnArmTwoBoltsAndAnXBrace: the joints, members, roles and supports;
//   a brace height on a segment's end adds no joint; the two supports carry the weight of the wood; the
//   bolts have no mass and next to no torsion constant; dimensions that are not an H-frame are refused.
// WoodHFrame.WithoutABraceThePolesAreTwoCantileversUnderTheHingedArm: a transverse load H on the cross-arm
//   gives each pole's foundation H h / 2 and no vertical load, and no moment passes the bolts; a load P
//   down at a cross-arm tip, a past the pole, gives the near pole P (1 + a / s) and the far one an uplift
//   of P a / s (a beam on two hinges).
// WoodHFrame.TheXBraceTurnsTheOverturningMomentIntoACoupleOfThePoles: with the X-brace the same transverse
//   load gives the poles a compression and an uplift; the reactions balance the load exactly, and the couple
//   and the foundations' moments are those of the bulletin's approximate method (a point of zero moment
//   midway between the base and the brace's foot of a uniform pole, the shear shared equally) within 15 %.
// WoodHFrame.ALineBetweenThePolesGetsAJointOfTheArm: a load down at a distance a from a pole bends the cross-arm by
//   P a (s - a) / s under it (a beam on two hinges); the joint is added once and not beside another one.
// WoodHFrameTower.TheFramesStiffnessMarksIt: stiffness_sum() changes with the moduli and with a brace's timber on its side,
//   which leave the mass and the joints.
// WoodHFrameTower.ItsFoundationsAndItsBracesAreChecked: FrameTower reports the two poles' vertical loads
//   and moments, flags each allowable, checks a brace as a column (the least of F_b A, Eq. 13-17 on the
//   section left and the hardware's capacity) and gives the bolts a row with no utilisation.
// WoodHFrameTower.ItsDragNodesCarryBothPolesTheArmAndTheBraces: two shafts, the cross-arm over its whole
//   length beside the poles, the braces along their diagonals.
// TowerType.AnHFramesKeysAreChecked: a valid H-frame passes; each key out of range, a brace key without
//   x_brace and an H-frame key on another structure are refused, naming the key.
// WoodChar.AnHFramesBoltsDoNotCharAndTheLogCountsWhatIsThroughAndThin: under a fire on every member the
//   bolts keep a char depth of 0; after 50 min the cross-arm and the braces are charred through and thin,
//   the poles are neither, and wood_char.dat counts 8 and 8.

#include <array>
#include <cmath>
#include <exception>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

#include <gtest/gtest.h>

#include <AMReX.H>

#include "ERF_FrameTower.H"
#include "ERF_GTestTempDir.H"
#include "ERF_WoodChar.H"
#include "ERF_WoodChecks.H"
#include "ERF_WoodHFrame.H"

using amrex::Real;
using namespace erf_towers;
using erf_conductors::WoodChar;
using erf_conductors::WoodCharSettings;
using P3 = std::array<Real,3>;

namespace {

// amrex::Abort throws instead of ending the process while this is alive
struct AbortThrows
{
    bool saved = amrex::system::throw_exception;
    AbortThrows () { amrex::system::throw_exception = true; }
    ~AbortThrows () { amrex::system::throw_exception = saved; }
};

constexpr double g = 9.80665;
constexpr double pi = 3.14159265358979323846;
constexpr double inch = 0.0254, foot = 0.3048, lbf = 4.4482216152605, psi = 6894.757293168;
constexpr double Fb = 8000.0 * psi, Ew = 1.92e6 * psi, rho = 800.92;
constexpr double tol = (std::is_same<Real, float>::value) ? 2.0e-5 : 1.0e-9;

/** An H-frame of two 0.40 m to 0.22 m poles 4.7244 m (15.5 ft) apart, its arm at 19 m, an X-brace at 45 degrees from 12 m. */
TowerType h_type ()
{
    TowerType t;
    t.name = "hf";
    t.structure = "wood_h_frame";
    t.base_width = Real(0.40); t.top_width = Real(0.22);
    t.arm_length = Real(8.0); t.arm_timber = {Real(0.092), Real(0.238)}; t.peak = Real(0.6);
    t.segments = 10;
    t.damping_ratio = Real(0.05);
    t.wood_strength = static_cast<Real>(Fb); t.wood_modulus = static_cast<Real>(Ew); t.wood_density = static_cast<Real>(rho);
    t.char_onset_flux = Real(12500.0);
    t.pole_spacing = Real(4.7244);
    t.x_brace = {Real(12.0), Real(16.7244)};
    t.brace_timber = {Real(3.375 * inch), Real(5.375 * inch)};
    return t;
}

WoodHFrameSpec spec_of (const TowerType& t, double arm_height)
{
    WoodHFrameSpec s;
    s.pole.base_diameter = static_cast<double>(t.base_width); s.pole.top_diameter = static_cast<double>(t.top_width);
    s.pole.arm_height = arm_height; s.pole.arm_length = static_cast<double>(t.arm_length);
    s.pole.arm_width = static_cast<double>(t.arm_timber[0]); s.pole.arm_depth = static_cast<double>(t.arm_timber[1]);
    s.pole.peak = static_cast<double>(t.peak); s.pole.segments = t.segments;
    s.pole.E = static_cast<double>(t.wood_modulus); s.pole.G = static_cast<double>(t.wood_shear()); s.pole.rho = static_cast<double>(t.wood_density);
    s.pole.strength = static_cast<double>(t.wood_strength); s.pole.arm_strength = static_cast<double>(t.arm_bending_strength());
    s.spacing = static_cast<double>(t.pole_spacing);
    if (t.braced()) {
        s.brace_bottom = static_cast<double>(t.x_brace[0]); s.brace_top = static_cast<double>(t.x_brace[1]);
        s.brace_width = static_cast<double>(t.brace_timber[0]); s.brace_depth = static_cast<double>(t.brace_timber[1]);
        s.brace_capacity = static_cast<double>(t.brace_capacity);
    }
    return s;
}

struct Built
{
    std::shared_ptr<const Frame> frame;
    std::shared_ptr<const std::vector<MemberDesign>> designs;
    std::vector<std::size_t> links;
    FrameInputs in;
};

Built build (const WoodHFrameSpec& s)
{
    Built b;
    std::vector<MemberDesign> d;
    std::vector<int> joints;
    const std::string gerr = wood_h_frame(s, b.in, d, &joints);
    EXPECT_TRUE(gerr.empty()) << gerr;
    std::string err;
    b.frame = Frame::create(b.in, err);
    EXPECT_TRUE(b.frame) << err;
    b.designs = std::make_shared<const std::vector<MemberDesign>>(d);
    for (const int id : joints) { b.links.push_back(b.frame->node_of_joint(id)); }
    return b;
}

/** The H-frame at (100, 200, 50), its cross-arm along y, a line at each tip of the cross-arm. */
Tower standing (const TowerType& t, Real arm_height)
{
    Tower tw("h1", t, P3{{100.0, 200.0, 50.0}}, arm_height, P3{{0.0, 1.0, 0.0}});
    tw.add_attachment(P3{{100.0, static_cast<Real>(200.0 - 0.5 * t.arm_length), static_cast<Real>(50.0 + arm_height)}});
    tw.add_attachment(P3{{100.0, static_cast<Real>(200.0 + 0.5 * t.arm_length), static_cast<Real>(50.0 + arm_height)}});
    return tw;
}

/** The loads of every node (6 each) with the force f at the joint id. */
std::vector<double> load_at (const Frame& frame, int id, const std::array<double,3>& f)
{
    std::vector<double> loads(frame.num_dofs(), 0.0);
    const std::size_t n = frame.node_of_joint(id);
    for (std::size_t d = 0; d < 3; ++d) { loads[6 * n + d] = f[d]; }
    return loads;
}

const std::filesystem::path& scratch ()
{
    struct Root {
        std::filesystem::path p;
        ~Root () { std::error_code ec; std::filesystem::remove_all(p, ec); }
    };
    static const Root root{[] {
        const std::filesystem::path p = erf_gtest_temp_path("erf_gtest_woodhframe");
        std::filesystem::create_directories(p);
        return p;
    }()};
    return root.p;
}

} // namespace

TEST(WoodHFrame, TheCrossbraceColumnLoadIsRUS1724E200sTable13_3)
{
    // RUS Bulletin 1724E-200 Table 13-3: width x depth (in), the poles apart (ft), kl (in), Pcr (lb)
    struct Row { double w, d, L, kl, P, ptol; };
    // the third row's r is printed as 1.05 in (3.625 / sqrt(12) = 1.0464): its load is within 0.7 %
    const Row rows[] = {{3.375, 4.375, 12.5, 97.6, 26100.0, 0.002}, {3.375, 5.375, 15.5, 123.1, 20200.0, 0.002},
                        {3.625, 7.5, 19.5, 157.0, 21600.0, 0.007}};
    for (const Row& r : rows) {
        WoodHFrameSpec s;
        s.pole.base_diameter = foot; s.pole.top_diameter = foot;
        s.pole.arm_height = 70.0 * foot; s.pole.arm_length = (r.L + 8.0) * foot;
        s.pole.arm_width = 0.092; s.pole.arm_depth = 0.238; s.pole.segments = 7;
        s.pole.E = 1.8e6 * psi; s.pole.G = s.pole.E / 16.0; s.pole.rho = rho; s.pole.strength = Fb; s.pole.arm_strength = Fb;
        s.spacing = r.L * foot;
        // a brace at 45 degrees (the bulletin's Figure 13-14), its foot on a segment's end
        s.brace_bottom = 30.0 * foot; s.brace_top = (30.0 + r.L) * foot;
        s.brace_width = r.w * inch; s.brace_depth = r.d * inch;
        ASSERT_TRUE(s.validate().empty()) << s.validate();
        const double kl = s.brace_length();
        EXPECT_NEAR(kl / inch, r.kl, 0.1) << r.L;
        const WoodSection sec{0.0, s.brace_width, s.brace_depth};
        const double P = wood_column_load(sec, s.pole.E, kl);
        EXPECT_NEAR(P / lbf, r.P, r.ptol * r.P) << r.L;
        // A pi^2 E / (kl / r)^2 with the least radius of gyration, the width's
        const double rg = r.w * inch / std::sqrt(12.0);
        EXPECT_NEAR(P, sec.area() * pi * pi * s.pole.E / std::pow(kl / rg, 2), 1e-9 * P);
        // the generated braces carry that length, and the check that load
        FrameInputs in;
        std::vector<MemberDesign> d;
        ASSERT_TRUE(wood_h_frame(s, in, d).empty());
        int braces = 0;
        for (const MemberDesign& m : d) {
            if (m.wood_buckling_length == 0.0) { continue; }
            ++braces;
            EXPECT_NEAR(m.wood_buckling_length, kl, 1e-12);
            EXPECT_EQ(m.wood_axial_capacity, 0.0);
            const MemberCheck c = check_wood_member(m, 1.0, s.pole.E, 0.0, 0.0, {WoodForces{-1000.0, 0.0, 0.0}});
            EXPECT_NEAR(c.compression_capacity, P, 1e-9 * P);
            EXPECT_NEAR(c.tension_capacity, Fb * sec.area(), 1e-9 * Fb * sec.area());
            EXPECT_NEAR(c.effective, kl / rg, 1e-9 * kl / rg);
            EXPECT_NEAR(c.utilisation, 1000.0 / P, 1e-9);
        }
        EXPECT_EQ(braces, 4);
    }
    // a round column: pi^2 E I / (kl)^2
    EXPECT_NEAR(wood_column_load(WoodSection{0.2, 0.0, 0.0}, 1.0e10, 3.0), pi * pi * 1.0e10 * pi * std::pow(0.2, 4) / 64.0 / 9.0, 1e-3);
}

TEST(WoodHFrame, TheGeneratedFrameIsTwoPolesAnArmTwoBoltsAndAnXBrace)
{
    const TowerType type = h_type();
    ASSERT_TRUE(type.validate().empty()) << type.validate();
    const double h = 19.0;
    const WoodHFrameSpec s = spec_of(type, h);
    const Built b = build(s);
    ASSERT_TRUE(b.frame);
    // per pole: 10 segments and two brace joints inside segments (12 members to the arm), one peak member
    const std::size_t shaft = 12, peak = 1;
    ASSERT_EQ(s.shaft_heights().size(), shaft + 1);
    EXPECT_EQ(b.in.joints.size(), 2 * (shaft + 1 + peak) + 5 + 1);
    ASSERT_EQ(b.in.members.size(), 2 * (shaft + peak) + 4 + 2 + 4);
    ASSERT_EQ(b.designs->size(), b.in.members.size());
    ASSERT_EQ(b.in.supports.size(), 2u);
    ASSERT_EQ(b.in.interface_joints.size(), 1u);
    {
        const auto& x = b.frame->node_position(b.frame->node_of_joint(b.in.interface_joints[0]));
        EXPECT_NEAR(x[0], s.arm_offset(), 1e-14);
        EXPECT_NEAR(x[0], 0.5 * (0.22 + 0.092), 1e-7);
        EXPECT_EQ(x[1], 0.0);
        EXPECT_EQ(x[2], h);
    }
    for (std::size_t k = 0; k < 2; ++k) {
        const auto& x = b.frame->node_position(b.frame->node_of_joint(b.in.supports[k].joint));
        EXPECT_EQ(x[0], 0.0);
        EXPECT_NEAR(x[1], (k == 0 ? 0.5 : -0.5) * s.spacing, 1e-14);
        EXPECT_EQ(x[2], 0.0);
        for (const bool f : b.in.supports[k].fixed) { EXPECT_TRUE(f); }
    }
    // the members in order: the poles, the cross-arm, the bolts, the braces
    const std::size_t first_arm = 2 * (shaft + peak), first_bolt = first_arm + 4, first_brace = first_bolt + 2;
    double wood = 0.0;
    for (std::size_t m = 0; m < b.designs->size(); ++m) {
        const MemberDesign& d = (*b.designs)[m];
        const FrameSection* sec = b.in.section(b.in.members[m].section, b.in.members[m].shape);
        ASSERT_NE(sec, nullptr);
        const auto& xa = b.in.joints[static_cast<std::size_t>(b.in.joint_index(b.in.members[m].joint_a))].x;
        const auto& xb = b.in.joints[static_cast<std::size_t>(b.in.joint_index(b.in.members[m].joint_b))].x;
        const double len = std::sqrt(std::pow(xb[0] - xa[0], 2) + std::pow(xb[1] - xa[1], 2) + std::pow(xb[2] - xa[2], 2));
        if (m >= first_bolt && m < first_brace) {
            EXPECT_EQ(d.role, MemberRole::Bolt);
            EXPECT_EQ(sec->shape, SectionShape::Arbitrary);
            EXPECT_EQ(sec->rho, 0.0);
            EXPECT_NEAR(sec->Ixx, pi * std::pow(0.22, 4) / 64.0, 1e-9);
            EXPECT_NEAR(sec->Jt, 2.0e-8 * sec->Ixx, 1e-20);
            EXPECT_NEAR(len, s.arm_offset(), 1e-14);
            EXPECT_EQ(xa[1], xb[1]);
            EXPECT_EQ(xa[2], h);
            continue;
        }
        EXPECT_EQ(d.role, MemberRole::Wood);
        if (m < first_arm) {
            EXPECT_EQ(sec->shape, SectionShape::Circular);
            EXPECT_GT(d.pole_diameter, 0.0);
            wood += rho * 0.25 * pi * sec->D * sec->D * len;
        } else {
            EXPECT_EQ(sec->shape, SectionShape::Rectangular);
            EXPECT_EQ(d.pole_diameter, 0.0);
            EXPECT_NEAR(d.yield, Fb, tol * Fb);
            wood += rho * sec->Sa * sec->Sb * len;
            if (m >= first_brace) {
                EXPECT_NEAR(sec->Sa, 3.375 * inch, 1e-7);
                EXPECT_NEAR(sec->Sb, 5.375 * inch, 1e-7);
                EXPECT_NEAR(len, 0.5 * std::hypot(s.spacing, s.brace_top - s.brace_bottom), 1e-12);
                EXPECT_NEAR(d.wood_buckling_length, len * (s.spacing - s.pole.diameter_at(0.5 * (s.brace_bottom + s.brace_top))) / s.spacing, 1e-12);
                EXPECT_NEAR(d.wood_axial_capacity, 88964.0, 0.5);
            } else {
                EXPECT_EQ(d.wood_buckling_length, 0.0);
                EXPECT_EQ(xa[0], s.arm_offset());
            }
        }
    }
    // the cross-arm is 8 m long, the four braces two diagonals
    EXPECT_NEAR(b.frame->total_mass(), wood, tol * wood);
    const FrameSolution s0 = b.frame->solve({}, g);
    EXPECT_NEAR(s0.reaction[0][2] + s0.reaction[1][2], wood * g, 10.0 * tol * wood * g);
    // the cross-arm lies on the +x side of both poles, so the two poles carry the same
    EXPECT_NEAR(s0.reaction[0][2], s0.reaction[1][2], 1e-8 * wood * g);

    // a brace's height on a segment's end adds no joint
    {
        WoodHFrameSpec on = s;
        on.brace_bottom = 11.4;
        EXPECT_EQ(on.shaft_heights().size(), shaft);
        on.brace_top = 17.1;
        EXPECT_EQ(on.shaft_heights().size(), shaft - 1);
        FrameInputs in;
        std::vector<MemberDesign> d;
        EXPECT_TRUE(wood_h_frame(on, in, d).empty());
        EXPECT_EQ(in.members.size(), 2 * (10 + peak) + 4 + 2 + 4);
    }
    // no X-brace
    {
        WoodHFrameSpec open = s;
        open.brace_bottom = 0.0; open.brace_top = 0.0;
        FrameInputs in;
        std::vector<MemberDesign> d;
        EXPECT_TRUE(wood_h_frame(open, in, d).empty());
        EXPECT_EQ(in.members.size(), 2 * (10 + peak) + 4 + 2);
        EXPECT_EQ(open.brace_length(), 0.0);
    }
    auto refused = [&] (const WoodHFrameSpec& bad, const std::string& part) {
        FrameInputs in;
        std::vector<MemberDesign> d;
        const std::string err = wood_h_frame(bad, in, d);
        EXPECT_NE(err.find(part), std::string::npos) << "'" << err << "' lacks '" << part << "'";
    };
    { WoodHFrameSpec bad = s; bad.spacing = 0.4; refused(bad, "spacing must exceed the base diameter"); }
    { WoodHFrameSpec bad = s; bad.pole.arm_length = 4.9; refused(bad, "must exceed the poles' spacing plus the top diameter"); }
    { WoodHFrameSpec bad = s; bad.brace_top = 19.0; refused(bad, "0 < bottom < top < the cross-arm's height"); }
    { WoodHFrameSpec bad = s; bad.brace_bottom = 0.0; refused(bad, "0 < bottom < top < the cross-arm's height"); }
    { WoodHFrameSpec bad = s; bad.brace_bottom = 17.0; refused(bad, "0 < bottom < top < the cross-arm's height"); }
    { WoodHFrameSpec bad = s; bad.brace_width = 0.0; refused(bad, "width and depth must be finite and positive"); }
    { WoodHFrameSpec bad = s; bad.brace_capacity = -1.0; refused(bad, "hardware capacity must be finite and >= 0"); }
    { WoodHFrameSpec bad = s; bad.brace_bottom = 11.42; refused(bad, "from a segment's end"); }
    { WoodHFrameSpec bad = s; bad.brace_bottom = 16.70; refused(bad, "at least 0.05"); }
    { WoodHFrameSpec bad = s; bad.pole.top_diameter = 0.5; refused(bad, "top diameter must be positive and at most the base diameter"); }
}

TEST(WoodHFrame, WithoutABraceThePolesAreTwoCantileversUnderTheHingedArm)
{
    TowerType type = h_type();
    type.x_brace.clear(); type.brace_timber.clear(); type.peak = Real(0.0);
    ASSERT_TRUE(type.validate().empty()) << type.validate();
    const double h = 19.0;
    const WoodHFrameSpec s = spec_of(type, h);
    const Built b = build(s);
    ASSERT_TRUE(b.frame);
    const int centre = b.in.interface_joints[0];
    // a transverse load on the cross-arm: half to each pole, a cantilever from its base; the hinge passes no moment
    const double Hy = 1.0e4;
    {
        const FrameSolution r = b.frame->solve(load_at(*b.frame, centre, {{0.0, Hy, 0.0}}), 0.0);
        for (std::size_t k = 0; k < 2; ++k) {
            EXPECT_NEAR(r.reaction[k][1], -0.5 * Hy, 1e-6 * Hy);
            // the moment ON the frame BY the ground about x: the load along +y at the height h turns the pole about -x
            EXPECT_NEAR(r.reaction[k][3], 0.5 * Hy * h, 1e-6 * Hy * h);
            EXPECT_NEAR(r.reaction[k][2], 0.0, 1e-6 * Hy);
        }
        // the cross-arm lies beside the poles: the load on it also twists the pair about z, which the poles hold along the line
        EXPECT_NEAR(r.reaction[0][0] + r.reaction[1][0], 0.0, 1e-8 * Hy);
        EXPECT_NEAR(r.reaction[0][4] + r.reaction[1][4], 0.0, 1e-8 * Hy * h);
        // the poles' top elements end without a moment about x (a vertical element's local x is the frame's)
        const auto& elems = b.frame->elements();
        int tops = 0;
        for (std::size_t e = 0; e < elems.size(); ++e) {
            if ((*b.designs)[elems[e].member].pole_diameter > 0.0 && b.frame->node_position(elems[e].node_b)[2] == h) {
                ++tops;
                EXPECT_NEAR(r.element_force[e][9], 0.0, 1e-6 * Hy * h);
            }
        }
        EXPECT_EQ(tops, 2);
    }
    // a load down at the tip past the first pole: the cross-arm is a beam on two hinges
    {
        const double P = 5.0e3, a = 0.5 * (8.0 - s.spacing);
        int tip = 0;
        for (const auto& j : b.in.joints) { if (std::abs(j.x[1] - 4.0) < 1e-12 && j.x[2] == h) { tip = j.id; } }
        ASSERT_GT(tip, 0);
        const FrameSolution r = b.frame->solve(load_at(*b.frame, tip, {{0.0, 0.0, -P}}), 0.0);
        EXPECT_NEAR(r.reaction[0][2], P * (1.0 + a / s.spacing), 1e-6 * P);
        EXPECT_NEAR(r.reaction[1][2], -P * a / s.spacing, 1e-6 * P);
        EXPECT_NEAR(a, 1.6378, 1e-4);
        // nothing turns the poles in the frame's plane; the cross-arm's offset bends them along the line
        EXPECT_NEAR(r.reaction[0][3], 0.0, 1e-5 * P);
        EXPECT_NEAR(r.reaction[0][4] + r.reaction[1][4], -P * s.arm_offset(), 1e-8 * P);
    }
}

TEST(WoodHFrame, ALineBetweenThePolesGetsAJointOfTheArm)
{
    TowerType type = h_type();
    type.x_brace.clear(); type.brace_timber.clear();
    WoodHFrameSpec s = spec_of(type, 19.0);
    const std::size_t joints = build(s).in.joints.size(), members = build(s).in.members.size();
    const double P = 5.0e3;
    for (const double share : {0.05, 0.25, 0.8}) {
        const double a = share * s.spacing, y = 0.5 * s.spacing - a;
        // the load, again, and beside the centre and a pole: one joint
        s.arm_loads = {y, y + 0.01, 0.04, -0.5 * s.spacing + 0.01};
        const Built b = build(s);
        ASSERT_TRUE(b.frame);
        EXPECT_EQ(b.in.joints.size(), joints + 1); EXPECT_EQ(b.in.members.size(), members + 1); EXPECT_EQ(b.designs->size(), members + 1);
        // tied as FrameTower ties a line: to the nearest member's two ends
        const std::array<double,3> at{{s.arm_offset(), y, 19.0}};
        const std::vector<std::size_t> ends = nearest_member_nodes(*b.frame, at);
        std::vector<double> loads(b.frame->num_dofs(), 0.0);
        RigidLink(*b.frame, at, 2, &ends, true).add_load({{0.0, 0.0, -P}}, loads);
        const FrameSolution r = b.frame->solve(loads, 0.0);
        double most = 0.0;
        for (std::size_t e = 0; e < b.frame->elements().size(); ++e) {
            if ((*b.designs)[b.frame->elements()[e].member].wood_width > 0.0) {
                for (const std::size_t d : {3u, 4u, 9u, 10u}) { most = std::max(most, std::abs(r.element_force[e][d])); }
            }
        }
        EXPECT_NEAR(most, P * a * (s.spacing - a) / s.spacing, 1e-3 * P * a) << share;
    }
    s.arm_loads = {0.5 * s.spacing};
    EXPECT_NE(s.validate().find("between the poles"), std::string::npos);
}

TEST(WoodHFrameTower, TheFramesStiffnessMarksIt)
{
    auto marks = [] (const TowerType& t) {
        const Built b = build(spec_of(t, 19.0));
        const FrameTower ft(standing(t, Real(19.0)), b.frame, g, b.designs, "test", b.links);
        return std::array<double,3>{{ft.mass(), ft.joint_sum(), ft.stiffness_sum()}};
    };
    const TowerType type = h_type();
    const auto m = marks(type);
    EXPECT_EQ(marks(type), m);
    TowerType turned = type, softer = type;
    std::swap(turned.brace_timber[0], turned.brace_timber[1]);
    softer.wood_modulus *= Real(0.5);
    for (const TowerType& t : {turned, softer}) {
        const auto o = marks(t);
        EXPECT_NEAR(o[0], m[0], 1e-9 * m[0]); EXPECT_NEAR(o[1], m[1], 1e-9 * m[1]);
        EXPECT_GT(std::abs(o[2] - m[2]), 1e-7 * m[2]);
    }
}

TEST(WoodHFrame, TheXBraceTurnsTheOverturningMomentIntoACoupleOfThePoles)
{
    // uniform poles, so that the bulletin's point of zero moment is midway between the base and the brace's foot
    TowerType type = h_type();
    type.base_width = Real(0.30); type.top_width = Real(0.30); type.peak = Real(0.0);
    ASSERT_TRUE(type.validate().empty()) << type.validate();
    const double h = 19.0, zb = 12.0;
    const WoodHFrameSpec s = spec_of(type, h);
    const Built b = build(s);
    ASSERT_TRUE(b.frame);
    const double Hy = 1.0e4;
    const FrameSolution r = b.frame->solve(load_at(*b.frame, b.in.interface_joints[0], {{0.0, Hy, 0.0}}), 0.0);
    // the reactions balance the load: forces, and moments about x at the base centre (the poles at y = +s/2 and -s/2)
    EXPECT_NEAR(r.reaction[0][1] + r.reaction[1][1], -Hy, 1e-8 * Hy);
    EXPECT_NEAR(r.reaction[0][2] + r.reaction[1][2], 0.0, 1e-8 * Hy);
    const double couple = 0.5 * s.spacing * (r.reaction[0][2] - r.reaction[1][2]);
    EXPECT_NEAR(r.reaction[0][3] + r.reaction[1][3] + couple, Hy * h, 1e-8 * Hy * h);
    // the pole the load pushes towards is pressed down, the other lifted
    EXPECT_GT(r.reaction[0][2], 0.0);
    EXPECT_LT(r.reaction[1][2], 0.0);
    // RUS Bulletin 1724E-200 section 13.e, the approximate method: zero moment at x0 = zb / 2, half the shear in each pole
    const double x0 = 0.5 * zb;
    const double M_hand = 0.5 * Hy * x0, V_hand = Hy * (h - x0) / s.spacing;
    for (std::size_t k = 0; k < 2; ++k) { EXPECT_NEAR(r.reaction[k][3], M_hand, 0.15 * M_hand) << k; }
    EXPECT_NEAR(r.reaction[0][2], V_hand, 0.15 * V_hand);
    EXPECT_NEAR(-r.reaction[1][2], V_hand, 0.15 * V_hand);
    // without the brace each foundation holds H h / 2: the brace takes most of it off
    EXPECT_LT(r.reaction[0][3], 0.4 * 0.5 * Hy * h);
}

TEST(WoodHFrame, ABraceAddsItsBendingRatioToItsAxialRatio)
{
    // a brace of 3-3/8 x 4-3/8 in with kl = 97.6 in: Pcr = 26,100 lb at E = 1.8e6 psi (Table 13-3), under F_b A
    MemberDesign d;
    d.member = 1;
    d.role = MemberRole::Wood;
    d.yield = 7400.0 * psi;
    d.wood_width = 3.375 * inch;
    d.wood_depth = 4.375 * inch;
    d.wood_buckling_length = 97.6 * inch;
    const double E = 1.8e6 * psi, A = d.wood_width * d.wood_depth;
    const double Pcr = wood_column_load(WoodSection{0.0, d.wood_width, d.wood_depth}, E, d.wood_buckling_length);
    EXPECT_NEAR(Pcr, 26100.0 * lbf, 0.003 * Pcr);
    // 10,000 lb of compression with 1000 N m bending the depth at one end: P / Pcr + (6 M / (b h^2)) / F_b
    const double P = 10000.0 * lbf, M = 1000.0;
    const double bending = 6.0 * M / (d.wood_width * d.wood_depth * d.wood_depth) / d.yield;
    const MemberCheck c = check_wood_member(d, 3.0, E, 0.0, 0.0, {WoodForces{-P, M, 0.0}, WoodForces{-P, 0.0, 0.0}});
    EXPECT_NEAR(c.compression_capacity, Pcr, 1e-12 * Pcr);
    EXPECT_NEAR(c.tension_capacity, d.yield * A, 1e-12 * d.yield * A);
    EXPECT_NEAR(c.utilisation, P / Pcr + bending, 1e-12);
    EXPECT_GT(bending, 0.1) << "the bending part is a real part of the sum";
    // in tension the capacity is F_b A, and the sum is the stress ratio of a cross-arm
    const MemberCheck t = check_wood_member(d, 3.0, E, 0.0, 0.0, {WoodForces{P, M, 0.0}});
    EXPECT_NEAR(t.utilisation, P / (d.yield * A) + bending, 1e-12);
    // hardware that holds 20,000 lb bounds both capacities
    d.wood_axial_capacity = 20000.0 * lbf;
    const MemberCheck h = check_wood_member(d, 3.0, E, 0.0, 0.0, {WoodForces{-P, M, 0.0}});
    EXPECT_NEAR(h.utilisation, 0.5 + bending, 1e-12);
    const MemberCheck ht = check_wood_member(d, 3.0, E, 0.0, 0.0, {WoodForces{P, M, 0.0}});
    EXPECT_NEAR(ht.utilisation, 0.5 + bending, 1e-12);
}

TEST(WoodHFrameTower, ItsFoundationsAndItsBracesAreChecked)
{
    TowerType type = h_type();
    ASSERT_TRUE(type.validate().empty()) << type.validate();
    const Real hR = Real(19.0);
    const double h = static_cast<double>(hR);
    Tower tw = standing(type, hR);
    const Built b = build(spec_of(type, h));
    FrameTower ft(tw, b.frame, g, b.designs, "the wood H-frame", b.links);
    ASSERT_TRUE(ft.has_member_checks());
    EXPECT_TRUE(ft.has_reducible());
    const double W = ft.mass() * g;
    // still air, no lines: each pole carries half the weight
    tw.set_loads(std::vector<Real>(3 * tw.nodes().size(), Real(0.0)));
    tw.set_line_loads({{{0.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}}}, tw.attachments());
    FoundationLoad L;
    ASSERT_TRUE(ft.foundation(tw, L));
    EXPECT_TRUE(L.two_poles);
    EXPECT_FALSE(L.single_base);
    EXPECT_NEAR(static_cast<double>(L.legs[0]), 0.5 * W, (1e-6 + tol) * W);
    EXPECT_NEAR(static_cast<double>(L.legs[1]), 0.5 * W, (1e-6 + tol) * W);
    EXPECT_EQ(L.legs[2], Real(0.0));
    EXPECT_EQ(L.legs[3], Real(0.0));
    EXPECT_NEAR(static_cast<double>(L.vertical), W, (1e-6 + tol) * W);
    EXPECT_EQ(L.max_uplift, Real(0.0));
    EXPECT_FALSE(L.over_allowable);
    // under the weight alone each pole's base holds half of the cross-arm's weight times its offset from the poles
    // (about the line across; the small moment in the poles' plane comes on top)
    {
        const double arm_weight = static_cast<double>(type.wood_density * type.arm_timber[0] * type.arm_timber[1] * type.arm_length) * g;
        const double own = 0.5 * arm_weight * 0.5 * static_cast<double>(type.top_width + type.arm_timber[0]);
        for (int k = 0; k < 2; ++k) {
            EXPECT_GT(static_cast<double>(L.pole_overturning[k]), (1.0 - 1e-3) * own);
            EXPECT_LT(static_cast<double>(L.pole_overturning[k]), 3.0 * own);
        }
    }
    // a transverse pull of 6 kN at each tip (along +y) and 3 kN down: the pole at +y is pressed, the other lifted
    const double F = 6.0e3, P = 3.0e3;
    tw.set_line_loads({{{0.0, static_cast<Real>(F), static_cast<Real>(-P)}}, {{0.0, static_cast<Real>(F), static_cast<Real>(-P)}}}, tw.attachments());
    ASSERT_TRUE(ft.foundation(tw, L));
    const double v0 = static_cast<double>(L.legs[0]), v1 = static_cast<double>(L.legs[1]);
    EXPECT_NEAR(v0 + v1, W + 2.0 * P, (1e-6 + 10.0 * tol) * W);
    EXPECT_GT(v0, 0.5 * W + P);
    EXPECT_LT(v1, 0.0) << "an uplift";
    EXPECT_NEAR(static_cast<double>(L.max_compression), v0, 0.0);
    EXPECT_NEAR(static_cast<double>(L.max_uplift), -v1, 0.0);
    // the whole structure's moment about the base centre is the pulls' at the cross-arm; the poles' own moments and the
    // couple of their vertical loads hold it
    // (the lines hang from the cross-arm, beside the poles' plane: the pulls' vertical part has that lever)
    const double lever = 0.5 * static_cast<double>(type.top_width + type.arm_timber[0]);
    const double M = std::hypot(2.0 * F * h, 2.0 * P * lever);
    EXPECT_NEAR(static_cast<double>(L.overturning), M, (1e-6 + 10.0 * tol) * M);
    const double m0 = static_cast<double>(L.pole_overturning[0]), m1 = static_cast<double>(L.pole_overturning[1]);
    const double spacing = static_cast<double>(type.pole_spacing);
    EXPECT_NEAR(m0 + m1 + 0.5 * spacing * (v0 - v1), M, 2e-3 * M) << "the weight's own small moments aside";
    EXPECT_GT(m0, 0.0);
    EXPECT_LT(m0 + m1, 0.5 * M);
    // each allowable flags its own
    {
        TowerType t2 = type; t2.allowable_uplift = static_cast<Real>(-0.9 * v1);
        Tower w2 = standing(t2, hR);
        FrameTower f2(w2, b.frame, g, b.designs, "the wood H-frame", b.links);
        w2.set_loads(std::vector<Real>(3 * w2.nodes().size(), Real(0.0)));
        w2.set_line_loads(tw.line_forces(), w2.attachments());
        FoundationLoad L2;
        ASSERT_TRUE(f2.foundation(w2, L2));
        EXPECT_TRUE(L2.over_allowable);
    }
    {
        TowerType t2 = type; t2.allowable_uplift = static_cast<Real>(-1.1 * v1); t2.allowable_compression = static_cast<Real>(1.1 * v0);
        t2.allowable_overturning = static_cast<Real>(1.1 * std::max(m0, m1));
        Tower w2 = standing(t2, hR);
        FrameTower f2(w2, b.frame, g, b.designs, "the wood H-frame", b.links);
        w2.set_loads(std::vector<Real>(3 * w2.nodes().size(), Real(0.0)));
        w2.set_line_loads(tw.line_forces(), w2.attachments());
        FoundationLoad L2;
        ASSERT_TRUE(f2.foundation(w2, L2));
        EXPECT_FALSE(L2.over_allowable);
    }
    {
        TowerType t2 = type; t2.allowable_compression = static_cast<Real>(0.9 * v0);
        Tower w2 = standing(t2, hR);
        FrameTower f2(w2, b.frame, g, b.designs, "the wood H-frame", b.links);
        w2.set_loads(std::vector<Real>(3 * w2.nodes().size(), Real(0.0)));
        w2.set_line_loads(tw.line_forces(), w2.attachments());
        FoundationLoad L2;
        ASSERT_TRUE(f2.foundation(w2, L2));
        EXPECT_TRUE(L2.over_allowable);
    }
    {
        // the overturning allowable is one pole's foundation's, not the whole structure's
        TowerType t2 = type; t2.allowable_overturning = static_cast<Real>(0.9 * std::max(m0, m1));
        Tower w2 = standing(t2, hR);
        FrameTower f2(w2, b.frame, g, b.designs, "the wood H-frame", b.links);
        w2.set_loads(std::vector<Real>(3 * w2.nodes().size(), Real(0.0)));
        w2.set_line_loads(tw.line_forces(), w2.attachments());
        FoundationLoad L2;
        ASSERT_TRUE(f2.foundation(w2, L2));
        EXPECT_TRUE(L2.over_allowable);
    }
    // the members: the bolts have a row and no utilisation; a brace is a column
    const auto checks = ft.member_checks(tw);
    ASSERT_EQ(checks.size(), b.designs->size());
    const std::size_t first_bolt = checks.size() - 6, first_brace = checks.size() - 4;
    for (std::size_t m = first_bolt; m < first_brace; ++m) {
        EXPECT_EQ(checks[m].role, MemberRole::Bolt);
        EXPECT_EQ(checks[m].utilisation, 0.0);
        EXPECT_EQ(checks[m].tension_capacity, 0.0);
        EXPECT_GT(checks[m].tension + checks[m].compression, 0.0) << "a bolt carries the cross-arm's load";
    }
    const WoodSection brace{0.0, 3.375 * inch, 5.375 * inch};
    const double kl = (*b.designs)[first_brace].wood_buckling_length;
    const double Pcr = wood_column_load(brace, static_cast<double>(type.wood_modulus), kl);
    const double cap = static_cast<double>(type.brace_capacity);
    EXPECT_NEAR(Pcr / lbf, 20200.0, 0.06 * 20200.0) << "Table 13-3's second brace, on this wood's E and these poles' diameter";
    int pressed = 0, pulled = 0;
    for (std::size_t m = first_brace; m < checks.size(); ++m) {
        const MemberCheck& c = checks[m];
        EXPECT_EQ(c.role, MemberRole::Wood);
        EXPECT_NEAR(c.compression_capacity, std::min({Pcr, cap, Fb * brace.area()}), 1e-9 * Pcr);
        EXPECT_NEAR(c.tension_capacity, std::min(cap, Fb * brace.area()), 1e-9 * cap);
        EXPECT_NEAR(c.effective, kl / (3.375 * inch / std::sqrt(12.0)), 1e-6 * c.effective);
        EXPECT_GE(c.utilisation, c.compression / c.compression_capacity);
        EXPECT_GE(c.utilisation, c.tension / c.tension_capacity);
        pressed += (c.compression > 1.0e3) ? 1 : 0;
        pulled += (c.tension > 1.0e3) ? 1 : 0;
    }
    EXPECT_EQ(pressed, 2) << "one diagonal in compression";
    EXPECT_EQ(pulled, 2) << "the other in tension";
    // a char depth of 10 mm on a brace: the column on the section left
    {
        std::vector<MemberChar> charred(checks.size());
        charred[first_brace].depth = 0.010; charred[first_brace].char_depth = 0.005;
        ft.set_check_char(charred);
        const auto hot = ft.member_checks(tw);
        const WoodSection left{0.0, 3.375 * inch - 0.020, 5.375 * inch - 0.020};
        const double Phot = wood_column_load(left, static_cast<double>(type.wood_modulus), kl);
        EXPECT_NEAR(hot[first_brace].compression_capacity, std::min(Phot, cap), tol * Phot);
        EXPECT_LT(Phot, 0.5 * Pcr);
        EXPECT_EQ(hot[first_brace + 1].compression_capacity, checks[first_brace + 1].compression_capacity);
        ft.set_check_char({});
    }
    // hardware that holds 500 N governs both ways
    {
        TowerType weak = type; weak.brace_capacity = Real(500.0);
        const Built bw = build(spec_of(weak, h));
        Tower w2 = standing(weak, hR);
        FrameTower f2(w2, bw.frame, g, bw.designs, "the wood H-frame", bw.links);
        w2.set_loads(std::vector<Real>(3 * w2.nodes().size(), Real(0.0)));
        w2.set_line_loads(tw.line_forces(), w2.attachments());
        const auto cw = f2.member_checks(w2);
        for (std::size_t m = first_brace; m < cw.size(); ++m) {
            EXPECT_EQ(cw[m].tension_capacity, 500.0);
            EXPECT_EQ(cw[m].compression_capacity, 500.0);
            // the axial force over the hardware's capacity, and the brace's small bending ratio on top of it
            const double axial = std::max(cw[m].tension, cw[m].compression) / 500.0;
            EXPECT_GT(cw[m].utilisation, axial);
            EXPECT_LT(cw[m].utilisation, axial + 0.2);
            EXPECT_GT(cw[m].utilisation, 2.0);
        }
    }
}

TEST(WoodHFrameTower, ItsDragNodesCarryBothPolesTheArmAndTheBraces)
{
    TowerType t = h_type();
    ASSERT_TRUE(t.validate().empty()) << t.validate();
    const Real h = Real(19.0);
    const Tower tw("h", t, P3{{10.0, 20.0, 5.0}}, h, P3{{0.0, 1.0, 0.0}});
    // per pole 10 shaft nodes and one for the 0.6 m peak; 2 + 4 + 2 on the cross-arm; 4 brace halves
    ASSERT_EQ(tw.nodes().size(), 22u + 8u + 4u);
    EXPECT_EQ(tw.num_body_nodes(), 22);
    const double s = static_cast<double>(t.pole_spacing);
    double shaft = 0.0;
    for (std::size_t i = 0; i < 22; ++i) {
        const MemberNode& n = tw.nodes()[i];
        EXPECT_NEAR(static_cast<double>(n.pos[0]), 10.0, 1e-6);
        EXPECT_NEAR(static_cast<double>(n.pos[1]), 20.0 + (i < 11 ? 0.5 : -0.5) * s, 1e-5);
        EXPECT_EQ(n.drag_coefficient, Real(1.0));
        EXPECT_EQ(n.axis[2], Real(1.0));
        shaft += static_cast<double>(n.drag_width) * static_cast<double>(n.length);
    }
    // two tapering shafts of 19 m and two peaks of 0.6 m at the top diameter
    EXPECT_NEAR(shaft, 2.0 * (0.5 * (0.40 + 0.22) * 19.0 + 0.22 * 0.6), 1e-4);
    double arm = 0.0;
    for (std::size_t i = 22; i < 30; ++i) {
        const MemberNode& n = tw.nodes()[i];
        EXPECT_NEAR(static_cast<double>(n.pos[2]), 24.0, 1e-5);
        // beside the poles: along the line (x here, the frame's own x axis for a cross-arm along y)
        EXPECT_NEAR(static_cast<double>(n.pos[0]), 10.0 + 0.5 * (0.22 + 0.092), 1e-5);
        EXPECT_EQ(n.drag_width, Real(0.238));
        EXPECT_NEAR(static_cast<double>(n.drag_coefficient), 1.5625, 1e-6);
        EXPECT_EQ(n.axis[1], Real(1.0));
        if (i > 22) { EXPECT_GT(n.pos[1], tw.nodes()[i - 1].pos[1]) << "from the tip at -across to the tip at +across"; }
        arm += static_cast<double>(n.length);
    }
    EXPECT_NEAR(arm, 8.0, 1e-5);
    double brace = 0.0;
    for (std::size_t i = 30; i < 34; ++i) {
        const MemberNode& n = tw.nodes()[i];
        EXPECT_NEAR(static_cast<double>(n.drag_width), 5.375 * inch, 1e-7);
        EXPECT_NEAR(static_cast<double>(n.drag_coefficient), 1.5625, 1e-6);
        EXPECT_NEAR(std::sqrt(static_cast<double>(n.axis[0] * n.axis[0] + n.axis[1] * n.axis[1] + n.axis[2] * n.axis[2])), 1.0, 1e-6);
        EXPECT_NEAR(std::abs(static_cast<double>(n.axis[1])), std::sqrt(0.5), 1e-5) << "at 45 degrees";
        EXPECT_EQ(n.axis[0], Real(0.0));
        EXPECT_NEAR(static_cast<double>(n.pos[0]), 10.0, 1e-6);
        EXPECT_NEAR(std::abs(static_cast<double>(n.pos[1]) - 20.0), 0.25 * s, 1e-5);
        brace += static_cast<double>(n.length);
    }
    EXPECT_NEAR(brace, 2.0 * std::sqrt(2.0) * s, 1e-4);
    // the drag nodes and the lines' attachments find the generated frame
    Tower lined = standing(t, h);
    const Built b = build(spec_of(t, static_cast<double>(h)));
    FrameTower ft(lined, b.frame, g, b.designs, "the wood H-frame", b.links);
    EXPECT_GT(static_cast<double>(ft.frequency()), 0.1);
}

TEST(TowerType, AnHFramesKeysAreChecked)
{
    auto refused = [] (const TowerType& t, const std::string& part) {
        const std::string err = t.validate();
        EXPECT_NE(err.find(part), std::string::npos) << "'" << err << "' lacks '" << part << "'";
    };
    const TowerType ok = h_type();
    ASSERT_TRUE(ok.validate().empty()) << ok.validate();
    EXPECT_TRUE(ok.is_h_frame());
    EXPECT_TRUE(ok.is_wood());
    EXPECT_TRUE(ok.is_pole());
    EXPECT_TRUE(ok.has_frame());
    EXPECT_TRUE(ok.braced());
    EXPECT_EQ(ok.shafts(), 2);
    EXPECT_NEAR(static_cast<double>(ok.brace_capacity), 20000.0 * lbf, 0.5) << "20,000 lb, RUS Bulletin 1724E-200 section 13.e(2)";
    // the foundations' allowables are an H-frame's, per pole
    { TowerType t = ok; t.allowable_uplift = Real(1.0e5); t.allowable_compression = Real(2.0e5); t.allowable_overturning = Real(3.0e5);
      EXPECT_TRUE(t.validate().empty()) << t.validate(); }
    { TowerType t = ok; t.allowable_uplift = Real(-1.0); refused(t, "conductors.hf.allowable_uplift must be finite and >= 0"); }
    { TowerType t = ok; t.allowable_compression = Real(-1.0); refused(t, "conductors.hf.allowable_compression must be finite and >= 0"); }
    { TowerType t = ok; t.pole_spacing = Real(0.0); refused(t, "conductors.hf.pole_spacing must be finite and exceed base_width"); }
    { TowerType t = ok; t.pole_spacing = Real(0.40); refused(t, "conductors.hf.pole_spacing must be finite and exceed base_width"); }
    { TowerType t = ok; t.arm_length = Real(4.9); refused(t, "conductors.hf.arm_length must exceed pole_spacing + top_width"); }
    { TowerType t = ok; t.x_brace = {Real(12.0)}; refused(t, "conductors.hf.x_brace needs two values"); }
    { TowerType t = ok; t.x_brace = {Real(0.0), Real(5.0)}; refused(t, "conductors.hf.x_brace's heights must be positive"); }
    { TowerType t = ok; t.x_brace = {Real(12.0), Real(12.04)}; refused(t, "conductors.hf.x_brace's heights must be positive, the head at least 0.05 m above"); }
    { TowerType t = ok; t.brace_timber.clear(); refused(t, "conductors.hf.brace_timber needs two values with conductors.hf.x_brace"); }
    { TowerType t = ok; t.brace_timber = {Real(0.09), Real(0.0)}; refused(t, "conductors.hf.brace_timber's width and depth must be finite and positive"); }
    { TowerType t = ok; t.brace_capacity = Real(-1.0); refused(t, "conductors.hf.brace_capacity must be in [0, 1e7]"); }
    { TowerType t = ok; t.brace_capacity = Real(2.0e7); refused(t, "conductors.hf.brace_capacity must be in [0, 1e7]"); }
    { TowerType t = ok; t.brace_capacity = Real(0.0); EXPECT_TRUE(t.validate().empty()) << t.validate(); }
    { TowerType t = ok; t.x_brace.clear(); refused(t, "conductors.hf.brace_timber needs conductors.hf.x_brace"); }
    { TowerType t = ok; t.x_brace.clear(); t.brace_timber.clear(); t.brace_capacity_given = true;
      refused(t, "conductors.hf.brace_capacity needs conductors.hf.x_brace"); }
    { TowerType t = ok; t.x_brace.clear(); t.brace_timber.clear(); EXPECT_TRUE(t.validate().empty()) << t.validate(); EXPECT_FALSE(t.braced()); }
    // a wood pole's and a steel pole's keys still hold
    { TowerType t = ok; t.wood_strength = Real(0.0); refused(t, "conductors.hf.wood_strength must be finite and positive with conductors.hf.structure = wood_h_frame"); }
    { TowerType t = ok; t.pole_wall = Real(0.01); refused(t, "conductors.hf.pole_wall is not given with conductors.hf.structure = wood_h_frame"); }
    { TowerType t = ok; t.leg_spacing = Real(3.0); refused(t, "each pole stands on its own foundation"); }
    // an H-frame's keys on another structure
    { TowerType t = ok; t.structure = "wood_pole"; t.x_brace.clear(); t.brace_timber.clear();
      refused(t, "conductors.hf.pole_spacing needs conductors.hf.structure = wood_h_frame"); }
    { TowerType t = ok; t.structure = "wood_pole"; t.pole_spacing = Real(0.0); refused(t, "conductors.hf.x_brace needs conductors.hf.structure = wood_h_frame"); }
    { TowerType t = ok; t.structure = "wood_pole"; t.pole_spacing = Real(0.0); t.x_brace.clear(); t.brace_timber.clear(); t.brace_capacity_given = true;
      refused(t, "conductors.hf.brace_capacity needs conductors.hf.structure = wood_h_frame"); }
    { TowerType t = ok; t.structure = "wood_pole"; t.pole_spacing = Real(0.0); t.x_brace.clear(); t.brace_timber.clear(); t.allowable_uplift = Real(1.0);
      refused(t, "conductors.hf.allowable_uplift is not given with conductors.hf.structure = wood_pole"); }
    {
        TowerType lattice;
        lattice.name = "hf"; lattice.base_width = Real(6.0); lattice.top_width = Real(2.0); lattice.solidity = Real(0.2); lattice.arm_length = Real(10.0);
        ASSERT_TRUE(lattice.validate().empty()) << lattice.validate();
        lattice.pole_spacing = Real(4.0);
        refused(lattice, "conductors.hf.pole_spacing needs conductors.hf.structure = wood_h_frame");
    }
    // a tower whose cross-arm is not above the brace's head is refused where it stands
    // (no death test: under MPI the forked child's abort may not return, see UnitTests.rst)
    const AbortThrows guard;
    std::string what;
    try {
        const Tower low("h", ok, P3{{0.0, 0.0, 0.0}}, Real(16.0), P3{{0.0, 1.0, 0.0}});
    } catch (const std::exception& e) {
        what = e.what();
    }
    EXPECT_NE(what.find("x_brace's head"), std::string::npos) << "'" << what << "'";
}

TEST(WoodChar, AnHFramesBoltsDoNotCharAndTheLogCountsWhatIsThroughAndThin)
{
    const TowerType type = h_type();
    const Real hR = Real(19.0);
    Tower tw = standing(type, hR);
    const Built b = build(spec_of(type, static_cast<double>(hR)));
    FrameTower ft(tw, b.frame, g, b.designs, "the wood H-frame", b.links);
    const std::size_t nm = b.designs->size();
    const std::string dir = (scratch() / "diag").string();
    std::filesystem::create_directories(dir);
    WoodCharSettings s;
    s.onset_flux = 12500.0;
    WoodChar wc({"h1"}, {s}, {*b.designs}, 0.05, dir);
    std::vector<FrameTower*> frames{&ft};
    tw.set_loads(std::vector<Real>(3 * tw.nodes().size(), Real(0.0)));
    tw.set_line_loads({{{0.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}}}, tw.attachments());
    // 20 kW/m^2 on every member, the bolts' too, for 50 min: 32.5 mm of char
    const std::vector<std::vector<double>> E{std::vector<double>(nm, 2.0e4)};
    wc.advance(0.0, 3000.0, frames, E, true);
    const std::size_t first_bolt = nm - 6, first_brace = nm - 4;
    for (std::size_t m = 0; m < nm; ++m) {
        if (m >= first_bolt && m < first_brace) {
            EXPECT_EQ(wc.depth(0, m), 0.0) << "a bolt does not char";
            EXPECT_EQ(wc.charred(0, m).depth, 0.0);
            EXPECT_EQ(ft.reduction()[m], 0.0);
        } else {
            EXPECT_NEAR(wc.depth(0, m), 0.0325, 1e-12);
            // the frame is on the depths the checks take: the char (1.23 times it on a timber) and the 7 mm layer
            const bool round_member = (*b.designs)[m].pole_diameter > 0.0;
            EXPECT_NEAR(ft.reduction()[m], (round_member ? 1.0 : 1.23) * 0.0325 + 0.007, 1e-12);
        }
    }
    EXPECT_EQ(wc.rebuilds(0), 1);
    // the checks: the 92 mm cross-arm and the 86 mm braces have lost 2 (1.23 x 32.5 + 7) = 94 mm, more than their width;
    // the poles (220 mm and more) have lost 79 mm of their diameter and are wider than Koenig's 2 d + 80 = 145 mm
    const auto checks = ft.member_checks(tw);
    int through = 0, thin = 0;
    for (std::size_t m = 0; m < nm; ++m) {
        const bool timber = m >= first_bolt - 4 && !(m >= first_bolt && m < first_brace);
        EXPECT_EQ(checks[m].through, timber) << m;
        EXPECT_EQ(checks[m].thin, timber) << m;
        through += checks[m].through ? 1 : 0;
        thin += checks[m].thin ? 1 : 0;
    }
    EXPECT_EQ(through, 8);
    EXPECT_EQ(thin, 8);
    // the log counts the same
    std::ifstream in(wc.log_files()[0]);
    std::string line, last;
    while (std::getline(in, line)) { last = line; }
    std::istringstream row(last);
    double t = 0.0, dmax = 0.0, xmax = 0.0, Emax = 0.0, left = 0.0;
    std::string name;
    int member = 0, log_through = -1, log_thin = -1;
    long rebuilds = 0;
    ASSERT_TRUE(row >> t >> name >> dmax >> member >> xmax >> Emax >> left >> rebuilds >> log_through >> log_thin) << last;
    EXPECT_EQ(name, "h1");
    EXPECT_NEAR(dmax, 0.0325, 1e-9);
    EXPECT_NEAR(left, 0.01, 1e-9) << "the checks' floor on a member charred through";
    EXPECT_EQ(log_through, 8);
    EXPECT_EQ(log_thin, 8);
}
