// Unit tests of the strength a conductor's aluminium strands lose by annealing (ERF_StrengthLoss.H).
//
// The values pinned to twelve digits come from Tests/test_files/Conductors_StrengthLoss/strength_loss_reference.py,
// which writes the two papers' formulas and their rules for a changing temperature out independently of the C++
// (Python, no shared code; it steps by the equivalent time, the C++ sums k(T) dt for Morgan).
//
// MorgansAppendixIsReproduced: the worked example of Morgan (1979), Appendix: an untensioned conductor with wires
//     reduced by 80 % in area, 1e5 h at 50 C, 1e4 h at 70 C, 1e3 h at 100 C, 1e3 h at 120 C and 10 h at 150 C: losses
//     of 2.091, 3.563, 6.469 and 7.01 % after the first, third, fourth and fifth period, and 27.93 % for a reduction
//     of 96 %, to the paper's printed digits. The paper prints 2.534 % after the second period; its own formula with
//     its own numbers gives 2.594 %, which is what the test holds, and the later values agree with the paper only
//     with 2.594 %.
// MorgansEquationGivesTheLossAfterOneExposure: eq (20b) with eq (21) for a 4.44 mm strand from a 9.5 mm rod
//     (R = 78.16 %) after 1 min, 6 min and 1 h at 150 to 400 C, and for 6201 alloy; the loss is 0 at time 0, never
//     above the fully annealed wire's (56 %, 60 %) and finite at 2000 C.
// MorgansLossDoesNotDependOnTheSteps: 3600 steps of 0.1 s and one of 6 min give the same loss; a history with heating,
//     cooling and heating again matches Morgan's equivalent-time rule; a cold period adds nothing measurable.
// HarveysExamplesAreReproduced: Harvey (1972), Examples 1 to 4 (3: an 18/19 ACAR, 88 %): 954 kcmil 61-strand SAC 97, 89, 88 %;
//     927.2 kcmil 37-strand AAAC 99, 91, 88 %; 954 kcmil 45/7 ACSR 88 % for the aluminium and 95 % for the conductor
//     with strengths of 18.3 and 8.6 of 26.9 kip, to the paper's printed digits.
// HarveysRuleHoldsForShortSteps: a conductor without loss has spent the formula's time without loss (0.526 h at 150 C
//     for a 4.44 mm strand), so 360 steps of 1 s lose what one step of 6 min loses; no loss below 95 C; a cooler
//     period never gives strength back; where the formula gives less than the fully annealed strand's strength
//     (Morgan's W_a) or none at all, the strands keep that strength.
// TheConductorKeepsItsSteelCoresShare: f (1 - W) + (1 - f) with morgan, min(1, f RS + 1.09 (1 - f)) with harvey.
// EveryKeyIsRangeChecked: each out-of-range value is refused, naming its key; a line without a rated strength is
//     not checked.
// TheInputsAreReadAndTheMissingOnesNamed: conductors.thermal.strength_loss selects the model; strand_diameter and
//     aluminum_strength_fraction are needed, strand_alloy and draw_rod_diameter are read, and a run with no rated
//     strength at all is refused.
// ALineWithAShareOfZeroIsLeftOut: aluminum_strength_fraction = 0 on one of two lines (a steel wire, ACSS): the line
//     needs no strand_diameter, is named at start-up as not followed, keeps a fraction of 1 at 600 C, has no rows in
//     the log, and its other keys are named as not used; a restart that follows it again starts it without loss, and
//     one that leaves a followed line out returns it to its rated strength. Every line with a rated strength at 0 is
//     refused by name, and a followed line's data with a share of 0 are refused.
// ASpanTakesItsWeakestNodeAndTheLogHoldsIt: on the stub, a two-span line with one hotter node per span: each span's
//     fraction is that node's, the insulator-free line's other nodes lose less, the log's rows hold the fraction, the
//     aluminium's loss, the node and its temperature, and a line without a rated strength has no rows and no loss;
//     the first node past the model's data and the first past 200 C on a steel-cored conductor are named once.
//     With harvey a node at 600 C keeps the fully annealed strength, with one note. A span that has let go at an end
//     is not followed further.
// OnlyTheSpansConductorIsFollowed: on a line with an insulator string the string's nodes are not stepped (600 C on
//     them brings no note with harvey); the last node of a span and the first of the next belong to their own spans;
//     a conductor without a steel core gets no note about one.
// ARestartWithOtherLinesIsTakenOrRefused: a line whose rated strength is taken away or added on the restart, another
//     number of lines or nodes, a negative state, a Harvey fraction above 1 or of 0.
// ARestartContinuesToTheBit: the checkpoint restores every node's state and the run continues to the bit for both
//     models; another model, another alloy and other lines are refused by name; a checkpoint without the file starts
//     without loss; a checkpoint that a full disk does not take stops the run.

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include <AMReX_ParmParse.H>

#include "ERF_ConductorInputs.H"
#include "ERF_ConductorLine.H"
#include "ERF_GTestFullDisk.H"
#include "ERF_GTestTempDir.H"
#include "ERF_GTestThrowOnAbort.H"
#include "ERF_StrengthLoss.H"

using namespace erf_conductors;

namespace gtest_strength_loss {

constexpr double inch = 0.0254;
// a 4.44 mm strand (795 kcmil 26/7 Drake) drawn from a 9.5 mm rod
constexpr double drake_R = 78.156675900277;

StrengthLossProps drake (double share = 0.5)
{
    StrengthLossProps p;
    p.on = true; p.strand_diameter = 4.44e-3; p.aluminum_strength_fraction = share;
    return p;
}

const std::filesystem::path& scratch ()
{
    struct Root {
        std::filesystem::path p;
        ~Root () { std::error_code ec; std::filesystem::remove_all(p, ec); }
    };
    static const Root root{[] {
        const std::filesystem::path p = erf_gtest_temp_path("erf_gtest_strengthloss");
        std::filesystem::create_directories(p);
        return p;
    }()};
    return root.p;
}

// a line of two 300 m spans on the stub, named `name`, with its files under `dir`
std::unique_ptr<ConductorLine> two_spans (const std::string& name, const ConductorInputs& in, double insulator = 0.0)
{
    LineInputs s;
    s.name = name;
    s.end_a = {{100.0, 500.0, 30.0}};
    s.end_b = {{700.0, 500.0, 30.0}};
    s.towers = {{{400.0, 500.0, 30.0}}};
    s.lengths = {301.5, 301.5}; s.diameter = 0.0281; s.mass_per_length = 1.628; s.axial_stiffness = 3.0e7;
    if (insulator > 0.0) { s.insulator_length = insulator; s.insulator_mass = 60.0; }
    s.output_root = in.diagnostics_dir + "/" + name;
    return std::make_unique<ConductorLine>(s, in, 9.81, in.diagnostics_dir + "/" + name + ".moordyn.txt");
}

ConductorInputs inputs_in (const std::string& sub)
{
    ConductorInputs in;
    in.air_density = 1.2;
    in.diagnostics_dir = (scratch() / sub).string();
    std::filesystem::create_directories(in.diagnostics_dir);
    return in;
}

// Harvey's steps 1 to 8 with the class's step: the fractions left after each (T, hours)
std::vector<double> harvey_history (const std::vector<std::pair<double, double>>& history, StrandAlloy alloy, double d)
{
    std::vector<double> out;
    double left = 1.0;
    for (const auto& h : history) {
        left = harvey_step(left, h.first, h.second, alloy, d);
        out.push_back(left);
    }
    return out;
}

} // namespace gtest_strength_loss
using namespace gtest_strength_loss;

TEST(StrengthLoss, MorgansAppendixIsReproduced)
{
    const std::vector<std::pair<double, double>> history{{50.0, 1.0e5}, {70.0, 1.0e4}, {100.0, 1.0e3}, {120.0, 1.0e3}, {150.0, 10.0}};
    std::vector<double> W;
    double Z = 0.0, Z96 = 0.0;
    for (const auto& h : history) {
        Z += morgan_rate(h.first, StrandAlloy::EC1350, 80.0) * h.second;
        Z96 += morgan_rate(h.first, StrandAlloy::EC1350, 96.0) * h.second;
        W.push_back(100.0 * morgan_loss(Z, StrandAlloy::EC1350));
    }
    // the paper's printed values (its second, 2.534 %, is 2.594 % by its own formula: see the top of the file)
    EXPECT_NEAR(W[0], 2.091, 5e-4);
    EXPECT_NEAR(W[2], 3.563, 5e-4);
    EXPECT_NEAR(W[3], 6.469, 5e-4);
    EXPECT_NEAR(W[4], 7.01, 5e-3);
    EXPECT_NEAR(100.0 * morgan_loss(Z96, StrandAlloy::EC1350), 27.93, 5e-3);
    // the independent calculation, by the equivalent time
    const double ref[] = {2.09084868964595, 2.59395326491179, 3.56267859052744, 6.46935251712373, 7.01437734481558};
    for (int n = 0; n < 5; ++n) { EXPECT_NEAR(W[static_cast<std::size_t>(n)], ref[n], 1e-11) << n; }
    EXPECT_NEAR(100.0 * morgan_loss(Z96, StrandAlloy::EC1350), 27.9259726714742, 1e-10);
}

TEST(StrengthLoss, MorgansEquationGivesTheLossAfterOneExposure)
{
    StrengthLossProps p = drake();
    EXPECT_NEAR(p.reduction_in_area(), drake_R, 1e-11);
    p.draw_rod_diameter = 12.7e-3;
    EXPECT_NEAR(p.reduction_in_area(), 87.7775435550871, 1e-11);
    const double hours[] = {1.0 / 60.0, 0.1, 1.0};
    const double T[] = {150.0, 200.0, 250.0, 300.0, 400.0};
    const double ref[5][3] = {{0.665439220047833, 1.10447611483594, 2.10942346689672},
                              {3.72275860969208, 6.06507242668641, 11.1018038931683},
                              {18.3064385596347, 27.046359770375, 40.2970468507612},
                              {50.2607938838571, 54.7422870768959, 55.962807281836},
                              {56.0, 56.0, 56.0}};
    for (int i = 0; i < 5; ++i) {
        for (int j = 0; j < 3; ++j) {
            EXPECT_NEAR(100.0 * morgan_loss_after(T[i], hours[j], StrandAlloy::EC1350, drake_R), ref[i][j], 1e-11 * ref[i][j]) << T[i] << " C, " << hours[j] << " h";
        }
    }
    EXPECT_NEAR(100.0 * morgan_loss_after(200.0, 0.1, StrandAlloy::A6201, 80.0), 0.793464410895119, 1e-12);
    EXPECT_NEAR(100.0 * morgan_loss_after(200.0, 1.0, StrandAlloy::A6201, 80.0), 4.72838068946905, 1e-12);
    // and a reduction of 90 per cent, where the alloy's K_13 = 18 acts
    EXPECT_NEAR(100.0 * morgan_loss_after(200.0, 0.1, StrandAlloy::A6201, 90.0), 6.29937011225153, 1e-12);
    // bounded by the fully annealed wire's loss, and finite far beyond the data
    EXPECT_EQ(morgan_loss_after(200.0, 0.0, StrandAlloy::EC1350, drake_R), 0.0);
    EXPECT_EQ(morgan_loss(0.0, StrandAlloy::EC1350), 0.0);
    EXPECT_DOUBLE_EQ(morgan_loss_after(2000.0, 100.0, StrandAlloy::EC1350, drake_R), 0.56);
    EXPECT_DOUBLE_EQ(morgan_loss_after(2000.0, 100.0, StrandAlloy::A6201, drake_R), 0.60);
    EXPECT_TRUE(std::isfinite(morgan_rate(1.0e6, StrandAlloy::EC1350, drake_R)));
    // hotter, longer and harder drawn each lose more
    EXPECT_GT(morgan_loss_after(210.0, 0.1, StrandAlloy::EC1350, drake_R), morgan_loss_after(200.0, 0.1, StrandAlloy::EC1350, drake_R));
    EXPECT_GT(morgan_loss_after(200.0, 0.2, StrandAlloy::EC1350, drake_R), morgan_loss_after(200.0, 0.1, StrandAlloy::EC1350, drake_R));
    EXPECT_GT(morgan_loss_after(200.0, 0.1, StrandAlloy::EC1350, 90.0), morgan_loss_after(200.0, 0.1, StrandAlloy::EC1350, drake_R));
}

TEST(StrengthLoss, MorgansLossDoesNotDependOnTheSteps)
{
    double Z = 0.0;
    for (int n = 0; n < 3600; ++n) { Z += morgan_rate(200.0, StrandAlloy::EC1350, drake_R) * (0.1 / 3600.0); }
    EXPECT_NEAR(100.0 * morgan_loss(Z, StrandAlloy::EC1350), 6.06507242668641, 1e-10);
    // heating, hotter, hotter, a cold half hour, hot again: Morgan's equivalent-time rule (independent calculation)
    const std::vector<std::pair<double, double>> fire{{120.0, 0.05}, {180.0, 0.05}, {240.0, 0.02}, {90.0, 0.5}, {210.0, 0.1}};
    const double ref[] = {0.319470085830446, 2.55658945004566, 14.2632644570994, 14.2632653295884, 14.6812524449742};
    Z = 0.0;
    for (std::size_t n = 0; n < fire.size(); ++n) {
        // each period in 500 steps
        for (int q = 0; q < 500; ++q) { Z += morgan_rate(fire[n].first, StrandAlloy::EC1350, drake_R) * (fire[n].second / 500.0); }
        EXPECT_NEAR(100.0 * morgan_loss(Z, StrandAlloy::EC1350), ref[n], 1e-9) << n;
    }
}

TEST(StrengthLoss, HarveysExamplesAreReproduced)
{
    // Example 1: 954 kcmil 61-strand SAC (strand 0.1251 in), 1000 h at 100 C, 100 h at 125 C, 10 h at 140 C
    const auto sac = harvey_history({{100.0, 1000.0}, {125.0, 100.0}, {140.0, 10.0}}, StrandAlloy::EC1350, 0.1251 * inch);
    EXPECT_NEAR(100.0 * sac[0], 97.0, 0.5);
    EXPECT_NEAR(100.0 * sac[1], 89.0, 0.5);
    EXPECT_NEAR(100.0 * sac[2], 88.0, 0.5);
    // Example 2: 927.2 kcmil 37-strand AAAC (strand 0.1583 in), 1000 h at 100 C, 100 h at 125 C, 10 h at 150 C
    const auto aaac = harvey_history({{100.0, 1000.0}, {125.0, 100.0}, {150.0, 10.0}}, StrandAlloy::A6201, 0.1583 * inch);
    EXPECT_NEAR(100.0 * aaac[0], 99.0, 0.5);
    EXPECT_NEAR(100.0 * aaac[1], 91.0, 0.5);
    EXPECT_NEAR(100.0 * aaac[2], 88.0, 0.5);
    // Example 4: 954 kcmil 45/7 ACSR (strand 0.1456 in), 10 000 h at 100 C, 100 h at 125 C, 10 h at 150 C; the
    // aluminium carries 18.3 of the conductor's 26.9 kip
    const auto acsr = harvey_history({{100.0, 1.0e4}, {125.0, 100.0}, {150.0, 10.0}}, StrandAlloy::EC1350, 0.1456 * inch);
    EXPECT_NEAR(100.0 * acsr[2], 88.0, 0.5);
    EXPECT_NEAR(100.0 * conductor_remaining(StrengthLossModel::Harvey, acsr[2], 18.3 / 26.9), 95.0, 0.5);
    // Example 3: 832.5 kcmil 18/19 ACAR (strand 0.150 in), 10 000 h at 100 C, 100 h at 125 C, 10 h at 150 C: 18 EC
    // strands at 88 % and 19 of 6201 at 87 % give 88 % by their numbers
    const auto acar_ec = harvey_history({{100.0, 1.0e4}, {125.0, 100.0}, {150.0, 10.0}}, StrandAlloy::EC1350, 0.150 * inch);
    const auto acar_6201 = harvey_history({{100.0, 1.0e4}, {125.0, 100.0}, {150.0, 10.0}}, StrandAlloy::A6201, 0.150 * inch);
    EXPECT_NEAR(100.0 * acar_ec[0], 97.0, 0.5);
    EXPECT_NEAR(100.0 * acar_ec[1], 91.0, 0.5);
    EXPECT_NEAR(100.0 * acar_ec[2], 88.0, 0.5);
    EXPECT_NEAR(100.0 * acar_6201[0], 99.0, 0.5);
    EXPECT_NEAR(100.0 * acar_6201[1], 91.0, 0.5);
    EXPECT_NEAR(100.0 * acar_6201[2], 87.0, 0.5);
    EXPECT_NEAR(100.0 * (18.0 * acar_ec[2] + 19.0 * acar_6201[2]) / 37.0, 88.0, 0.5);
    // the independent calculation (with the first hour at 100 C counted as spent, as the class counts it)
    const double ref_sac[] = {97.276482321132, 89.4775477926311, 88.2794751505617};
    const double ref_aaac[] = {99.1309298618957, 91.0827774092761, 87.8134748909295};
    const double ref_acsr[] = {96.8865713259896, 90.8626097561373, 87.9755858895367};
    for (std::size_t n = 0; n < 3; ++n) {
        EXPECT_NEAR(100.0 * sac[n], ref_sac[n], 1e-10) << n;
        EXPECT_NEAR(100.0 * aaac[n], ref_aaac[n], 1e-10) << n;
        EXPECT_NEAR(100.0 * acsr[n], ref_acsr[n], 1e-10) << n;
    }
    EXPECT_NEAR(conductor_remaining(StrengthLossModel::Harvey, acsr[2], 18.3 / 26.9), 0.946971457910231, 1e-12);
    // the formula itself, from a time of 0: capped at 100 % (150 C for 6 min), below it after half an hour at 170 C
    EXPECT_EQ(harvey_remaining(150.0, 0.1, StrandAlloy::EC1350, 4.44e-3), 1.0);
    EXPECT_NEAR(100.0 * harvey_remaining(170.0, 0.5, StrandAlloy::EC1350, 4.44e-3), 96.0133728684183, 1e-10);
    EXPECT_EQ(harvey_remaining(125.0, 0.5, StrandAlloy::EC1350, 0.1251 * inch), 1.0);
}

TEST(StrengthLoss, HarveysRuleHoldsForShortSteps)
{
    const double d = 4.44e-3;
    // 6 min at 150 C from a conductor without loss, in one step and in 360
    const double one = harvey_step(1.0, 150.0, 0.1, StrandAlloy::EC1350, d);
    EXPECT_NEAR(100.0 * one, 99.454050891879, 1e-10);
    double left = 1.0;
    for (int n = 0; n < 360; ++n) { left = harvey_step(left, 150.0, 1.0 / 3600.0, StrandAlloy::EC1350, d); }
    EXPECT_NEAR(left, one, 1e-12);
    EXPECT_LT(left, 1.0) << "steps of 1 s do lose strength";
    // below 141.7 C the formula's first factor is capped at 100 %: its first hour counts as spent
    EXPECT_NEAR(100.0 * harvey_step(1.0, 130.0, 0.1, StrandAlloy::EC1350, d), 99.8093469520774, 1e-10);
    // then 3 min at 170 C
    left = harvey_step(one, 170.0, 0.05, StrandAlloy::EC1350, d);
    EXPECT_NEAR(100.0 * left, 98.5842939777236, 1e-10);
    // no loss at or below 95 C (1350) and 98.3 C (6201), where the exponent is not positive; none in no time
    EXPECT_EQ(harvey_step(left, 95.0, 100.0, StrandAlloy::EC1350, d), left);
    EXPECT_EQ(harvey_step(left, -20.0, 100.0, StrandAlloy::EC1350, d), left);
    EXPECT_EQ(harvey_step(left, 98.0, 100.0, StrandAlloy::A6201, d), left);
    EXPECT_LT(harvey_step(left, 99.0, 100.0, StrandAlloy::A6201, d), left);
    EXPECT_EQ(harvey_step(left, 170.0, 0.0, StrandAlloy::EC1350, d), left);
    // a cooler period never gives strength back, and a long one at 96 C does not move a weakened conductor
    EXPECT_LE(harvey_step(left, 100.0, 1.0, StrandAlloy::EC1350, d), left);
    EXPECT_EQ(harvey_step(0.5, 96.0, 1.0, StrandAlloy::EC1350, d), 0.5);
    // the formula has no strength from 558.3 C (1350) and 338.5 C (6201)
    EXPECT_NEAR(harvey_no_strength_temperature(StrandAlloy::EC1350), 558.3333333333334, 1e-10);
    EXPECT_NEAR(harvey_no_strength_temperature(StrandAlloy::A6201), 338.46153846153845, 1e-10);
    // the formula has no lower bound: the strands keep the fully annealed strength (Morgan's W_a: 44 % and 40 % left)
    EXPECT_DOUBLE_EQ(harvey_floor(StrandAlloy::EC1350), 0.44);
    EXPECT_DOUBLE_EQ(harvey_floor(StrandAlloy::A6201), 0.40);
    EXPECT_EQ(harvey_step(1.0, 559.0, 1.0e-3, StrandAlloy::EC1350, d), harvey_floor(StrandAlloy::EC1350));
    EXPECT_EQ(harvey_step(1.0, 2000.0, 1.0, StrandAlloy::EC1350, d), harvey_floor(StrandAlloy::EC1350));
    EXPECT_EQ(harvey_step(1.0, 340.0, 1.0e-3, StrandAlloy::A6201, d), harvey_floor(StrandAlloy::A6201));
    // 1 s at 548 C: the formula alone would leave about 20 %
    EXPECT_EQ(harvey_step(1.0, 548.0, 1.0 / 3600.0, StrandAlloy::EC1350, d), harvey_floor(StrandAlloy::EC1350));
    // an hour at 450 C from new, in steps of 10 s, ends on the floor and stays there
    left = 1.0;
    for (int n = 0; n < 360; ++n) {
        const double next = harvey_step(left, 450.0, 10.0 / 3600.0, StrandAlloy::EC1350, d);
        EXPECT_LE(next, left);
        left = next;
    }
    EXPECT_EQ(left, harvey_floor(StrandAlloy::EC1350));
    EXPECT_EQ(harvey_step(left, 500.0, 1.0, StrandAlloy::EC1350, d), left);
    // a state below the floor (a hand-made one) is kept, not raised
    EXPECT_EQ(harvey_step(0.3, 500.0, 1.0, StrandAlloy::EC1350, d), 0.3);
    // above the floor the formula is untouched: 1 s at 508 C
    EXPECT_GT(harvey_step(1.0, 508.0, 1.0 / 3600.0, StrandAlloy::EC1350, d), harvey_floor(StrandAlloy::EC1350));
}

TEST(StrengthLoss, TheConductorKeepsItsSteelCoresShare)
{
    EXPECT_DOUBLE_EQ(conductor_remaining(StrengthLossModel::Morgan, 0.44, 1.0), 0.44);
    EXPECT_DOUBLE_EQ(conductor_remaining(StrengthLossModel::Morgan, 0.44, 0.5), 0.72);
    EXPECT_DOUBLE_EQ(conductor_remaining(StrengthLossModel::Morgan, 1.0, 0.5), 1.0);
    EXPECT_DOUBLE_EQ(conductor_remaining(StrengthLossModel::Harvey, 0.80, 1.0), 0.80);
    // Harvey's 1.09 for the steel: 0.5 x 0.8 + 1.09 x 0.5 = 0.945; never above the rated strength
    EXPECT_DOUBLE_EQ(conductor_remaining(StrengthLossModel::Harvey, 0.80, 0.5), 0.945);
    EXPECT_EQ(conductor_remaining(StrengthLossModel::Harvey, 0.99, 0.5), 1.0);
    EXPECT_EQ(conductor_remaining(StrengthLossModel::Harvey, 1.0, 0.68), 1.0);
}

TEST(StrengthLoss, EveryKeyIsRangeChecked)
{
    const double nan = std::numeric_limits<double>::quiet_NaN(), inf = std::numeric_limits<double>::infinity();
    for (const StrengthLossModel model : {StrengthLossModel::Morgan, StrengthLossModel::Harvey}) {
        EXPECT_EQ(StrengthLoss::check(model, "S1", drake()), "");
        auto with = [model] (auto f) { StrengthLossProps p = drake(); f(p); return StrengthLoss::check(model, "S1", p); };
        for (const double bad : {0.0, -4.0e-3, 0.9e-3, 6.1e-3, nan, inf}) {
            EXPECT_NE(with([bad] (StrengthLossProps& p) { p.strand_diameter = bad; }).find("conductors.S1.strand_diameter must be in [0.001, 0.006] m"), std::string::npos) << bad;
        }
        for (const double bad : {0.0, -0.1, 1.0001, nan, inf}) {
            // (0 with on = true is a followed line without aluminium: refused; the inputs turn a share of 0 into a line not followed)
            EXPECT_NE(with([bad] (StrengthLossProps& p) { p.aluminum_strength_fraction = bad; }).find("conductors.S1.aluminum_strength_fraction must be in [0, 1]"),
                      std::string::npos) << bad;
        }
        EXPECT_EQ(with([] (StrengthLossProps& p) { p.strand_diameter = 1.0e-3; p.draw_rod_diameter = 5.0e-3; }), "");
        EXPECT_EQ(with([] (StrengthLossProps& p) { p.strand_diameter = 6.0e-3; p.draw_rod_diameter = 12.7e-3; }), "");
        EXPECT_EQ(with([] (StrengthLossProps& p) { p.aluminum_strength_fraction = 1.0; }), "");
        // a line without a rated strength is not followed, so not checked
        EXPECT_EQ(with([] (StrengthLossProps& p) { p.on = false; p.strand_diameter = 0.0; p.aluminum_strength_fraction = 0.0; }), "");
    }
    auto morgan = [] (auto f) { StrengthLossProps p = drake(); f(p); return StrengthLoss::check(StrengthLossModel::Morgan, "S1", p); };
    for (const double bad : {0.0, 4.9e-3, 2.1e-2, nan, inf}) {
        EXPECT_NE(morgan([bad] (StrengthLossProps& p) { p.draw_rod_diameter = bad; }).find("conductors.S1.draw_rod_diameter must be in [0.005, 0.02] m"), std::string::npos) << bad;
    }
    // a 6 mm strand from a 6.5 mm rod: a reduction of 14.8 %; a 1 mm strand from a 20 mm rod: 99.75 %
    EXPECT_NE(morgan([] (StrengthLossProps& p) { p.strand_diameter = 6.0e-3; p.draw_rod_diameter = 6.5e-3; }).find("in [70, 99] %"), std::string::npos);
    EXPECT_NE(morgan([] (StrengthLossProps& p) { p.strand_diameter = 1.0e-3; p.draw_rod_diameter = 2.0e-2; }).find("in [70, 99] %"), std::string::npos);
    // Morgan's data cover reductions of 70 % and more: 5.2 mm from the default 9.5 mm rod is 70.04 %, 5.3 mm is 68.9 %
    EXPECT_EQ(morgan([] (StrengthLossProps& p) { p.strand_diameter = 5.2e-3; }), "");
    EXPECT_NE(morgan([] (StrengthLossProps& p) { p.strand_diameter = 5.3e-3; }).find("conductors.S1.strand_diameter and draw_rod_diameter"), std::string::npos);
    EXPECT_EQ(morgan([] (StrengthLossProps& p) { p.strand_diameter = 5.3e-3; p.draw_rod_diameter = 12.7e-3; }), "");
    // harvey does not use the rod
    StrengthLossProps p = drake();
    p.draw_rod_diameter = 0.0;
    EXPECT_EQ(StrengthLoss::check(StrengthLossModel::Harvey, "S1", p), "");
    // the constructor aborts with the same text
    p = drake();
    p.aluminum_strength_fraction = 1.5;
    const std::string msg = erf_gtest::abort_message([&] { StrengthLoss bad(StrengthLossModel::Morgan, {"S1"}, std::vector<StrengthLossProps>{p}, "."); });
    EXPECT_NE(msg.find("conductors.S1.aluminum_strength_fraction must be in [0, 1]"), std::string::npos) << msg;
}

TEST(StrengthLoss, TheInputsAreReadAndTheMissingOnesNamed)
{
    amrex::ParmParse pt("conductors.thermal"), pa("conductors.La"), pb("conductors.Lb");
    EXPECT_EQ(StrengthLoss::selected(), StrengthLossModel::None);
    pt.add("strength_loss", std::string("Harvey"));
    EXPECT_EQ(StrengthLoss::selected(), StrengthLossModel::Harvey);
    pt.remove("strength_loss");
    pt.add("strength_loss", std::string("larson_miller"));
    std::string msg = erf_gtest::abort_message([] { StrengthLoss::selected(); });
    EXPECT_NE(msg.find("conductors.thermal.strength_loss must be none, morgan or harvey, got 'larson_miller'"), std::string::npos) << msg;
    pt.remove("strength_loss");
    pt.add("strength_loss", std::string("morgan"));
    EXPECT_EQ(StrengthLoss::selected(), StrengthLossModel::Morgan);
    EXPECT_STREQ(strength_loss_name(StrengthLossModel::Morgan), "morgan");
    EXPECT_STREQ(strength_loss_name(StrengthLossModel::Harvey), "harvey");
    EXPECT_STREQ(strength_loss_name(StrengthLossModel::None), "none");

    const std::vector<std::string> names{"La", "Lb"};
    auto make = [&] (StrengthLossModel model, const std::vector<bool>& on) {
        std::string out;
        const std::string err = erf_gtest::abort_message([&] {
            ::testing::internal::CaptureStdout();
            try { StrengthLoss s(model, names, on, "."); } catch (...) { ::testing::internal::GetCapturedStdout(); throw; }
            out = ::testing::internal::GetCapturedStdout();
        });
        return std::make_pair(err, out);
    };
    // no line has a rated strength
    msg = make(StrengthLossModel::Morgan, {false, false}).first;
    EXPECT_NE(msg.find("conductors.thermal.strength_loss = morgan needs a line with a rated_breaking_strength"), std::string::npos) << msg;
    // the two keys without a default: the aluminium's share first (0 leaves the line out), then the strand
    msg = make(StrengthLossModel::Morgan, {true, false}).first;
    EXPECT_NE(msg.find("conductors.La.aluminum_strength_fraction is needed with conductors.thermal.strength_loss"), std::string::npos) << msg;
    EXPECT_NE(msg.find("0 for a conductor whose strength the model does not follow, such as a steel wire or ACSS"), std::string::npos) << msg;
    pa.add("strand_diameter", 4.44e-3);
    msg = make(StrengthLossModel::Morgan, {true, false}).first;
    EXPECT_NE(msg.find("conductors.La.aluminum_strength_fraction is needed with conductors.thermal.strength_loss"), std::string::npos) << msg;
    pa.remove("strand_diameter");
    pa.add("aluminum_strength_fraction", 0.55);
    msg = make(StrengthLossModel::Morgan, {true, false}).first;
    EXPECT_NE(msg.find("conductors.La.strand_diameter is needed with conductors.thermal.strength_loss"), std::string::npos) << msg;
    pa.add("strand_diameter", 4.44e-3);
    auto made = make(StrengthLossModel::Morgan, {true, false});
    EXPECT_EQ(made.first, "");
    EXPECT_NE(made.second.find("strength lost to heating by Morgan (1979) on La (1350 strands of 4.44 mm, 55 % of the rated strength"), std::string::npos) << made.second;
    EXPECT_EQ(made.second.find("Lb ("), std::string::npos) << "Lb has no rated strength";
    EXPECT_EQ(made.second.find("not followed"), std::string::npos) << "no line has a share of 0";
    // a strand above 3.5 mm without its rod is named: the default is the 9.5 mm rod
    EXPECT_NE(made.second.find("conductors.La.draw_rod_diameter is not given: the strands of 4.44 mm are taken as drawn from 9.5 mm rod"), std::string::npos) << made.second;
    // the line that is not followed names the keys it does not use
    pb.add("strand_diameter", 3.0e-3);
    made = make(StrengthLossModel::Morgan, {true, false});
    EXPECT_NE(made.second.find("WARNING conductors.Lb.strand_diameter is not used: the line has no rated_breaking_strength"), std::string::npos) << made.second;
    // every key is read into the data
    pb.add("aluminum_strength_fraction", 1.0);
    pb.add("strand_alloy", std::string("6201"));
    pb.add("draw_rod_diameter", 12.7e-3);
    {
        ::testing::internal::CaptureStdout();
        const StrengthLoss s(StrengthLossModel::Morgan, names, std::vector<bool>{true, true}, ".");
        ::testing::internal::GetCapturedStdout();
        EXPECT_EQ(s.model(), StrengthLossModel::Morgan);
        EXPECT_EQ(s.props(0).strand_diameter, 4.44e-3);
        EXPECT_EQ(s.props(0).aluminum_strength_fraction, 0.55);
        EXPECT_EQ(s.props(0).alloy, StrandAlloy::EC1350);
        EXPECT_EQ(s.props(0).draw_rod_diameter, 9.5e-3);
        EXPECT_EQ(s.props(1).strand_diameter, 3.0e-3);
        EXPECT_EQ(s.props(1).aluminum_strength_fraction, 1.0);
        EXPECT_EQ(s.props(1).alloy, StrandAlloy::A6201);
        EXPECT_EQ(s.props(1).draw_rod_diameter, 12.7e-3);
    }
    // 3 mm strands without a rod: no note
    pb.remove("draw_rod_diameter");
    made = make(StrengthLossModel::Morgan, {true, true});
    EXPECT_EQ(made.second.find("conductors.Lb.draw_rod_diameter is not given"), std::string::npos) << made.second;
    pb.add("draw_rod_diameter", 12.7e-3);
    // harvey names the rod as not used; a wrong alloy and an out-of-range value are refused by key
    made = make(StrengthLossModel::Harvey, {true, true});
    EXPECT_EQ(made.first, "");
    EXPECT_NE(made.second.find("WARNING conductors.Lb.draw_rod_diameter is not used with conductors.thermal.strength_loss = harvey"), std::string::npos) << made.second;
    pb.remove("strand_alloy");
    pb.add("strand_alloy", std::string("7075"));
    msg = make(StrengthLossModel::Morgan, {true, true}).first;
    EXPECT_NE(msg.find("conductors.Lb.strand_alloy must be 1350 or 6201, got '7075'"), std::string::npos) << msg;
    pb.remove("strand_alloy");
    pb.remove("strand_diameter");
    pb.add("strand_diameter", 3.0);
    msg = make(StrengthLossModel::Morgan, {true, true}).first;
    EXPECT_NE(msg.find("conductors.Lb.strand_diameter must be in [0.001, 0.006] m"), std::string::npos) << msg;
    for (const char* k : {"strand_diameter", "aluminum_strength_fraction"}) { pa.remove(k); pb.remove(k); }
    pb.remove("draw_rod_diameter");
    pt.remove("strength_loss");
}

TEST(StrengthLoss, ALineWithAShareOfZeroIsLeftOut)
{
    amrex::ParmParse pa("conductors.Xa"), pb("conductors.Xb");
    // ParmParse is global to the test binary: this test's keys go when it ends, also at an ASSERT that returns early
    struct Cleanup {
        ~Cleanup ()
        {
            amrex::ParmParse a("conductors.Xa"), b("conductors.Xb");
            for (const char* k : {"strand_diameter", "aluminum_strength_fraction", "strand_alloy", "draw_rod_diameter"}) { a.remove(k); b.remove(k); }
        }
    } cleanup;
    const ConductorInputs in = inputs_in("left_out");
    std::vector<std::unique_ptr<ConductorLine>> lines;
    lines.push_back(two_spans("Xa", in));
    lines.push_back(two_spans("Xb", in));
    const unsigned nn = lines[0]->num_nodes();
    const std::vector<std::string> names{"Xa", "Xb"};
    auto make = [&] (const std::vector<bool>& on) {
        std::string out;
        const std::string err = erf_gtest::abort_message([&] {
            ::testing::internal::CaptureStdout();
            try { StrengthLoss s(StrengthLossModel::Morgan, names, on, in.diagnostics_dir); } catch (...) { ::testing::internal::GetCapturedStdout(); throw; }
            out = ::testing::internal::GetCapturedStdout();
        });
        return std::make_pair(err, out);
    };
    // Xa is followed; Xb has a rated strength and a share of 0, and no strand_diameter
    pa.add("strand_diameter", 4.44e-3);
    pa.add("aluminum_strength_fraction", 0.6);
    pb.add("aluminum_strength_fraction", 0.0);
    auto made = make({true, true});
    EXPECT_EQ(made.first, "");
    EXPECT_NE(made.second.find("on Xa (1350 strands of 4.44 mm, 60 % of the rated strength"), std::string::npos) << made.second;
    EXPECT_NE(made.second.find("; not followed (aluminum_strength_fraction = 0, rated strength kept): Xb; each span's capacity"), std::string::npos) << made.second;
    EXPECT_EQ(made.second.find("Xb ("), std::string::npos) << made.second;
    EXPECT_EQ(made.second.find("WARNING"), std::string::npos) << made.second;
    // the keys such a line does not use are named
    pb.add("strand_diameter", 3.0e-3);
    pb.add("strand_alloy", std::string("6201"));
    pb.add("draw_rod_diameter", 12.7e-3);
    made = make({true, true});
    EXPECT_EQ(made.first, "");
    for (const char* k : {"strand_diameter", "strand_alloy", "draw_rod_diameter"}) {
        EXPECT_NE(made.second.find(std::string("WARNING conductors.Xb.") + k + " is not used: conductors.Xb.aluminum_strength_fraction = 0, so the line's "
                                   "strength is not followed"), std::string::npos) << made.second;
        pb.remove(k);
    }
    {
        ::testing::internal::CaptureStdout();
        StrengthLoss sl(StrengthLossModel::Morgan, names, std::vector<bool>{true, true}, in.diagnostics_dir);
        ::testing::internal::GetCapturedStdout();
        EXPECT_TRUE(sl.props(0).on);
        EXPECT_FALSE(sl.props(0).exempt);
        EXPECT_FALSE(sl.props(1).on);
        EXPECT_TRUE(sl.props(1).exempt);
        // 6 min with Xa at 220 C and Xb at 600 C: Xb keeps its rated strength, and no note names it
        const std::vector<std::vector<double>> T{std::vector<double>(nn, 220.0), std::vector<double>(nn, 600.0)};
        ::testing::internal::CaptureStdout();
        for (int n = 0; n < 360; ++n) { sl.advance(n * 1.0, 1.0, lines, T, n == 359); }
        const std::string notes = ::testing::internal::GetCapturedStdout();
        EXPECT_EQ(notes.find("Xb"), std::string::npos) << notes;
        EXPECT_NEAR(sl.span_remaining(0, 0, lines), 1.0 - 0.6 * 0.115434084875705, 1e-11);
        for (int k = 0; k < lines[1]->num_spans(); ++k) { EXPECT_EQ(sl.span_remaining(1, k, lines), 1.0) << k; }
        for (unsigned m = 0; m < nn; ++m) { EXPECT_EQ(sl.aluminium_remaining(1, m), 1.0) << m; }
        // the log has Xa's rows only
        std::ifstream log(sl.log_file());
        ASSERT_TRUE(log.good());
        std::stringstream all;
        all << log.rdbuf();
        EXPECT_NE(all.str().find(" Xa "), std::string::npos);
        EXPECT_EQ(all.str().find("Xb"), std::string::npos) << all.str();

        // a restart from this checkpoint that follows Xb: Xb starts without loss, and the run says so
        const std::string chk = (scratch() / "chk_left_out").string();
        std::filesystem::remove_all(chk);
        std::filesystem::create_directories(chk);
        sl.write_checkpoint(chk);
        StrengthLoss both(StrengthLossModel::Morgan, names, std::vector<StrengthLossProps>{drake(0.6), drake(1.0)}, in.diagnostics_dir);
        ::testing::internal::CaptureStdout();
        both.restore(chk, lines);
        const std::string said = ::testing::internal::GetCapturedStdout();
        EXPECT_NE(said.find("the checkpoint holds no strength for line Xb; its spans start the restart at their rated_breaking_strength"),
                  std::string::npos) << said;
        EXPECT_EQ(both.aluminium_remaining(0, 3), sl.aluminium_remaining(0, 3));
        EXPECT_EQ(both.aluminium_remaining(1, 3), 1.0);
        // and the reverse: both followed in the checkpoint, Xb left out on the restart
        both.advance(360.0, 360.0, lines, T, false);
        EXPECT_LT(both.span_remaining(1, 0, lines), 0.5);
        both.write_checkpoint(chk);
        StrengthLossProps left_out;
        left_out.exempt = true;
        StrengthLoss one(StrengthLossModel::Morgan, names, std::vector<StrengthLossProps>{drake(0.6), left_out}, in.diagnostics_dir);
        ::testing::internal::CaptureStdout();
        one.restore(chk, lines);
        EXPECT_EQ(::testing::internal::GetCapturedStdout(), "");
        EXPECT_EQ(one.aluminium_remaining(0, 3), both.aluminium_remaining(0, 3));
        EXPECT_EQ(one.span_remaining(1, 0, lines), 1.0);
    }
    // every line with a rated strength has a share of 0: nothing to follow
    const std::string nothing = "conductors.thermal.strength_loss = morgan: every line with a rated_breaking_strength has "
                                "aluminum_strength_fraction = 0, so the model has nothing to follow";
    EXPECT_NE(make({false, true}).first.find(nothing), std::string::npos);
    pa.remove("aluminum_strength_fraction");
    pa.add("aluminum_strength_fraction", 0.0);
    made = make({true, true});
    EXPECT_NE(made.first.find(nothing), std::string::npos) << made.first;
    // a followed line's data with a share of 0 are refused
    StrengthLossProps p = drake(0.0);
    const std::string msg = erf_gtest::abort_message([&] { StrengthLoss bad(StrengthLossModel::Morgan, {"Xa"}, std::vector<StrengthLossProps>{p}, "."); });
    EXPECT_NE(msg.find("conductors.Xa.aluminum_strength_fraction must be in [0, 1]"), std::string::npos) << msg;
}

TEST(StrengthLoss, ASpanTakesItsWeakestNodeAndTheLogHoldsIt)
{
    const ConductorInputs in = inputs_in("weakest");
    std::vector<std::unique_ptr<ConductorLine>> lines;
    lines.push_back(two_spans("W1", in));
    lines.push_back(two_spans("W2", in));
    ASSERT_EQ(lines[0]->num_spans(), 2);
    const unsigned nn = lines[0]->num_nodes();
    const unsigned a = lines[0]->span_first_node(0) + 3, b = lines[0]->span_first_node(1) + 2;
    ASSERT_LT(b, nn);
    // W1 is followed (60 % of its strength in the aluminium); W2 has no rated strength
    StrengthLossProps off;
    StrengthLoss sl(StrengthLossModel::Morgan, {"W1", "W2"}, std::vector<StrengthLossProps>{drake(0.6), off}, in.diagnostics_dir);
    EXPECT_FALSE(sl.started());
    EXPECT_EQ(sl.span_remaining(0, 0, lines), 1.0) << "before the first step";
    // 180 C everywhere, 220 C at one node of the first span and 260 C at one of the second, for 6 min in steps of 1 s
    std::vector<std::vector<double>> T{std::vector<double>(nn, 180.0), {}};
    T[0][a] = 220.0;
    T[0][b] = 260.0;
    ::testing::internal::CaptureStdout();
    for (int n = 0; n < 360; ++n) { sl.advance(n * 1.0, 1.0, lines, T, n == 359); }
    const std::string notes = ::testing::internal::GetCapturedStdout();
    EXPECT_TRUE(sl.started());
    // the first node past the model's data and the first past 200 C on a steel-cored conductor are named, once each
    const std::string past = "WARNING node " + std::to_string(b) + " of line W1 is at 260 C at time 1 s, above the 250 C that the data of "
                             "conductors.thermal.strength_loss = morgan reach";
    const std::string steel = "WARNING node " + std::to_string(a) + " of line W1 is at 220 C at time 1 s: a steel core loses strength from about 200 C";
    for (const std::string& note : {past, steel}) {
        EXPECT_NE(notes.find(note), std::string::npos) << notes;
    }
    EXPECT_EQ(std::count(notes.begin(), notes.end(), '\n'), 2) << notes;
    // the independent calculation: 11.54, 3.10 and 34.04 % of the aluminium's strength
    EXPECT_NEAR(1.0 - sl.aluminium_remaining(0, a), 0.115434084875705, 1e-11);
    EXPECT_NEAR(1.0 - sl.aluminium_remaining(0, a + 1), 0.0309871498422486, 1e-11);
    EXPECT_NEAR(1.0 - sl.aluminium_remaining(0, b), 0.340392752587629, 1e-11);
    unsigned at = nn;
    EXPECT_NEAR(sl.span_remaining(0, 0, lines, &at), 1.0 - 0.6 * 0.115434084875705, 1e-11);
    EXPECT_EQ(at, a);
    EXPECT_NEAR(sl.span_remaining(0, 1, lines, &at), 1.0 - 0.6 * 0.340392752587629, 1e-11);
    EXPECT_EQ(at, b);
    // the line without a rated strength
    EXPECT_EQ(sl.span_remaining(1, 0, lines, &at), 1.0);
    EXPECT_EQ(at, lines[1]->span_first_node(0));
    EXPECT_EQ(sl.aluminium_remaining(1, 4), 1.0);
    // 3 min more with the second span's node at 260 C and the rest cold: only that node moves
    std::vector<std::vector<double>> T2{std::vector<double>(nn, 20.0), {}};
    T2[0][b] = 260.0;
    const double before = sl.aluminium_remaining(0, a);
    for (int n = 0; n < 90; ++n) { sl.advance(360.0 + 2.0 * n, 2.0, lines, T2, n == 89); }
    EXPECT_NEAR(sl.aluminium_remaining(0, a), before, 1e-9) << "20 C adds nothing";
    EXPECT_NEAR(1.0 - sl.aluminium_remaining(0, b), morgan_loss_after(260.0, 0.15, StrandAlloy::EC1350, drake_R), 1e-11);

    // the log: a header and one row per span of W1 at the first step (1 s), at 360 s and at 540 s
    std::ifstream log(sl.log_file());
    ASSERT_TRUE(log.good());
    std::string line;
    std::getline(log, line);
    EXPECT_EQ(line, "# time line span strength_fraction aluminium_loss_percent weakest_node T_weakest_node_C");
    struct Row { double t; std::string name; int k; double left, loss; unsigned node; double T; };
    std::vector<Row> rows;
    while (std::getline(log, line)) {
        std::istringstream is(line);
        Row r{};
        ASSERT_TRUE(static_cast<bool>(is >> r.t >> r.name >> r.k >> r.left >> r.loss >> r.node >> r.T)) << line;
        rows.push_back(r);
    }
    ASSERT_EQ(rows.size(), 6u);
    for (const Row& r : rows) { EXPECT_EQ(r.name, "W1"); }
    EXPECT_EQ(rows[0].t, 1.0) << "the first step always has a row";
    EXPECT_EQ(rows[1].t, 1.0);
    EXPECT_NEAR(rows[1].loss, 100.0 * morgan_loss_after(260.0, 1.0 / 3600.0, StrandAlloy::EC1350, drake_R), 1e-8);
    rows.erase(rows.begin(), rows.begin() + 2);
    EXPECT_EQ(rows[0].t, 360.0);
    EXPECT_EQ(rows[0].k, 0);
    EXPECT_NEAR(rows[0].left, 1.0 - 0.6 * 0.115434084875705, 1e-9);
    EXPECT_NEAR(rows[0].loss, 11.5434084875705, 1e-8);
    EXPECT_EQ(rows[0].node, a);
    EXPECT_EQ(rows[0].T, 220.0);
    EXPECT_EQ(rows[1].k, 1);
    EXPECT_NEAR(rows[1].left, 1.0 - 0.6 * 0.340392752587629, 1e-9);
    EXPECT_EQ(rows[1].node, b);
    EXPECT_EQ(rows[1].T, 260.0);
    EXPECT_EQ(rows[2].t, 540.0);
    EXPECT_EQ(rows[2].node, a);
    EXPECT_EQ(rows[2].T, 20.0) << "the weakest node's temperature now, not its hottest";
    EXPECT_NEAR(rows[3].left, sl.span_remaining(0, 1, lines), 1e-9);

    // harvey on the same line: 6 min at 150 C, then 3 min at 170 C at one node
    StrengthLoss hv(StrengthLossModel::Harvey, {"W1", "W2"}, std::vector<StrengthLossProps>{drake(0.6), off}, in.diagnostics_dir);
    std::vector<std::vector<double>> Th{std::vector<double>(nn, 150.0), {}};
    for (int n = 0; n < 360; ++n) { hv.advance(n * 1.0, 1.0, lines, Th, false); }
    EXPECT_NEAR(hv.aluminium_remaining(0, a), 0.99454050891879, 1e-11);
    Th[0].assign(nn, 60.0);
    Th[0][a] = 170.0;
    for (int n = 0; n < 180; ++n) { hv.advance(360.0 + n, 1.0, lines, Th, false); }
    EXPECT_NEAR(hv.aluminium_remaining(0, a), 0.985842939777236, 1e-11);
    EXPECT_NEAR(hv.aluminium_remaining(0, a + 1), 0.99454050891879, 1e-11);
    // 0.6 x 0.9858 + 1.09 x 0.4 is above 1: Harvey's steel factor hides a loss this small
    EXPECT_EQ(hv.span_remaining(0, 0, lines, &at), 1.0);
    EXPECT_EQ(at, a);
    // a temperature that is not finite stops the run, naming the node
    Th[0][a] = std::numeric_limits<double>::quiet_NaN();
    const std::string msg = erf_gtest::abort_message([&] { hv.advance(540.0, 1.0, lines, Th, false); });
    EXPECT_NE(msg.find("conductors.W1: the temperature of node " + std::to_string(a) + " is not finite"), std::string::npos) << msg;
    // 600 C, where Harvey's formula has no strength: the node keeps the fully annealed strength, and the run says so once
    Th[0].assign(nn, 170.0);
    Th[0][b] = 600.0;
    ::testing::internal::CaptureStdout();
    hv.advance(540.0, 1.0, lines, Th, false);
    hv.advance(541.0, 1.0, lines, Th, false);
    const std::string floor_note = ::testing::internal::GetCapturedStdout();
    EXPECT_EQ(hv.aluminium_remaining(0, b), harvey_floor(StrandAlloy::EC1350));
    EXPECT_DOUBLE_EQ(hv.aluminium_remaining(0, b), 0.44);
    const std::string floor_text = "WARNING node " + std::to_string(b) + " of line W1 is at 600 C at time 541 s: Harvey's formula gives less than "
                                   "the fully annealed strand's strength (44 % of the new strand's";
    const auto first_note = floor_note.find(floor_text);
    ASSERT_NE(first_note, std::string::npos) << floor_note;
    EXPECT_EQ(floor_note.find("Harvey's formula gives less", first_note + floor_text.size()), std::string::npos) << "once";
    EXPECT_DOUBLE_EQ(hv.span_remaining(0, 1, lines), 0.6 * 0.44 + 1.09 * 0.4);
    // a span that has let go at an end is not followed further; the span that still hangs goes on losing strength
    StrengthLoss mg(StrengthLossModel::Morgan, {"W1", "W2"}, std::vector<StrengthLossProps>{drake(0.6), off}, in.diagnostics_dir);
    Th[0].assign(nn, 220.0);
    mg.advance(0.0, 60.0, lines, Th, false);
    lines[0]->release_span_end(1, 1);
    ASSERT_FALSE(lines[0]->span_end_attached(1, 1));
    const double held = mg.aluminium_remaining(0, b), hanging = mg.aluminium_remaining(0, a);
    EXPECT_LT(held, 1.0);
    mg.advance(60.0, 60.0, lines, Th, false);
    EXPECT_EQ(mg.aluminium_remaining(0, b), held);
    EXPECT_LT(mg.aluminium_remaining(0, a), hanging);
}

TEST(StrengthLoss, ARestartContinuesToTheBit)
{
    const ConductorInputs in = inputs_in("restart");
    std::vector<std::unique_ptr<ConductorLine>> lines;
    lines.push_back(two_spans("C1", in));
    const unsigned nn = lines[0]->num_nodes();
    std::vector<std::vector<double>> T{std::vector<double>(nn, 0.0)};
    for (unsigned m = 0; m < nn; ++m) { T[0][m] = 120.0 + 3.0 * m; }
    for (const StrengthLossModel model : {StrengthLossModel::Morgan, StrengthLossModel::Harvey}) {
        const std::string chk = (scratch() / (std::string("chk_") + strength_loss_name(model))).string();
        // a repeated run of this test starts without the last run's checkpoint
        std::filesystem::remove_all(chk);
        std::filesystem::create_directories(chk);
        const std::vector<StrengthLossProps> props{drake(0.6)};
        StrengthLoss whole(model, {"C1"}, props, in.diagnostics_dir);
        // nothing is written before the first step
        whole.write_checkpoint(chk);
        EXPECT_FALSE(std::filesystem::exists(chk + "/strength_loss"));
        for (int n = 0; n < 40; ++n) { whole.advance(n * 0.5, 0.5, lines, T, true); }
        whole.write_checkpoint(chk);
        ASSERT_TRUE(std::filesystem::exists(chk + "/strength_loss"));
        StrengthLoss back(model, {"C1"}, props, in.diagnostics_dir);
        ::testing::internal::CaptureStdout();
        back.restore(chk, lines);
        EXPECT_EQ(::testing::internal::GetCapturedStdout(), "");
        ASSERT_TRUE(back.started());
        for (unsigned m = 0; m < nn; ++m) { EXPECT_EQ(back.aluminium_remaining(0, m), whole.aluminium_remaining(0, m)) << m; }
        for (int n = 40; n < 80; ++n) {
            whole.advance(n * 0.5, 0.5, lines, T, true);
            back.advance(n * 0.5, 0.5, lines, T, true);
        }
        for (unsigned m = 0; m < nn; ++m) { EXPECT_EQ(back.aluminium_remaining(0, m), whole.aluminium_remaining(0, m)) << m; }
        EXPECT_LT(back.span_remaining(0, 1, lines), model == StrengthLossModel::Morgan ? 0.999 : 1.0001);
        EXPECT_LT(back.aluminium_remaining(0, nn - 1), 0.999) << "the hot end has lost strength";

        // the other model's checkpoint is refused by the key
        const StrengthLossModel other_model = (model == StrengthLossModel::Morgan) ? StrengthLossModel::Harvey : StrengthLossModel::Morgan;
        StrengthLoss other(other_model, {"C1"}, props, in.diagnostics_dir);
        std::string msg = erf_gtest::abort_message([&] { other.restore(chk, lines); });
        EXPECT_NE(msg.find(std::string("conductors.thermal.strength_loss = ") + strength_loss_name(other_model) + ", but the checkpoint"), std::string::npos) << msg;
        EXPECT_NE(msg.find(std::string("was written with ") + strength_loss_name(model)), std::string::npos) << msg;
        // another alloy and another line
        std::vector<StrengthLossProps> alloy{drake(0.6)};
        alloy[0].alloy = StrandAlloy::A6201;
        StrengthLoss a6201(model, {"C1"}, alloy, in.diagnostics_dir);
        msg = erf_gtest::abort_message([&] { a6201.restore(chk, lines); });
        EXPECT_NE(msg.find("conductors.C1.strand_alloy = 6201, but the checkpoint"), std::string::npos) << msg;
        StrengthLoss renamed(model, {"C2"}, props, in.diagnostics_dir);
        msg = erf_gtest::abort_message([&] { renamed.restore(chk, lines); });
        EXPECT_NE(msg.find("line C1 does not match line C2 of this run"), std::string::npos) << msg;
        // a truncated file
        {
            std::ifstream is(chk + "/strength_loss");
            std::stringstream all;
            all << is.rdbuf();
            const std::string cut = (scratch() / (std::string("cut_") + strength_loss_name(model))).string();
            std::filesystem::create_directories(cut);
            std::ofstream os(cut + "/strength_loss");
            os << all.str().substr(0, all.str().size() / 2);
            os.close();
            StrengthLoss half(model, {"C1"}, props, in.diagnostics_dir);
            msg = erf_gtest::abort_message([&] { half.restore(cut, lines); });
            EXPECT_NE(msg.find("malformed conductor checkpoint"), std::string::npos) << msg;
        }
        // a checkpoint written without the strength loss: every node starts without loss, and the run says so
        const std::string none = (scratch() / (std::string("none_") + strength_loss_name(model))).string();
        std::filesystem::create_directories(none);
        StrengthLoss fresh(model, {"C1"}, props, in.diagnostics_dir);
        ::testing::internal::CaptureStdout();
        fresh.restore(none, lines);
        const std::string out = ::testing::internal::GetCapturedStdout();
        EXPECT_NE(out.find("holds no conductor strength; every span starts the restart at its rated_breaking_strength"), std::string::npos) << out;
        EXPECT_FALSE(fresh.started());
        EXPECT_EQ(fresh.span_remaining(0, 0, lines), 1.0);
#ifdef ERF_GTEST_HAS_FULL_DISK
        std::string full;
        {
            const erf_gtest::FullDisk disk;
            ASSERT_TRUE(disk.on());
            full = erf_gtest::abort_message([&] { whole.write_checkpoint(chk); });
        }
        EXPECT_NE(full.find("cannot write the conductor checkpoint"), std::string::npos) << full;
#endif
    }
}

TEST(StrengthLoss, OnlyTheSpansConductorIsFollowed)
{
    const ConductorInputs in = inputs_in("strings");
    std::vector<std::unique_ptr<ConductorLine>> lines;
    lines.push_back(two_spans("I1", in, 2.5));
    ASSERT_EQ(lines[0]->num_insulators(), 1);
    const unsigned nn = lines[0]->num_nodes(), first_string = lines[0]->span_first_node(lines[0]->num_spans());
    ASSERT_LT(first_string, nn) << "the string's nodes follow the spans'";
    // the string's nodes at 600 C and the conductor at 100 C: the strings are not stepped, so no note
    std::vector<std::vector<double>> T{std::vector<double>(nn, 100.0)};
    for (unsigned m = first_string; m < nn; ++m) { T[0][m] = 600.0; }
    StrengthLoss hv(StrengthLossModel::Harvey, {"I1"}, std::vector<StrengthLossProps>{drake(1.0)}, in.diagnostics_dir);
    ::testing::internal::CaptureStdout();
    hv.advance(0.0, 60.0, lines, T, false);
    EXPECT_EQ(::testing::internal::GetCapturedStdout(), "");
    for (unsigned m = first_string; m < nn; ++m) { EXPECT_EQ(hv.aluminium_remaining(0, m), 1.0) << m; }
    // the last node of the first span and the first of the second are conductor: each span takes its own
    const unsigned last0 = lines[0]->span_first_node(0) + lines[0]->span_num_nodes(0) - 1, first1 = lines[0]->span_first_node(1);
    ASSERT_EQ(first1, last0 + 1);
    StrengthLoss mg(StrengthLossModel::Morgan, {"I1"}, std::vector<StrengthLossProps>{drake(1.0)}, in.diagnostics_dir);
    T[0].assign(nn, 100.0);
    T[0][last0] = 260.0;
    ::testing::internal::CaptureStdout();
    mg.advance(0.0, 360.0, lines, T, false);
    const std::string notes = ::testing::internal::GetCapturedStdout();
    unsigned at = nn;
    EXPECT_NEAR(mg.span_remaining(0, 0, lines, &at), 1.0 - 0.340392752587629, 1e-11);
    EXPECT_EQ(at, last0);
    EXPECT_GT(mg.span_remaining(0, 1, lines, &at), 0.99);
    T[0][last0] = 100.0;
    T[0][first1] = 260.0;
    mg.advance(360.0, 360.0, lines, T, false);
    // (its 6 min at 100 C before add 2e-10)
    EXPECT_NEAR(mg.span_remaining(0, 1, lines, &at), 1.0 - 0.340392752587629, 1e-9);
    EXPECT_EQ(at, first1);
    // a conductor without a steel core (f = 1) past 250 C: the note about the model's data, none about a steel core
    EXPECT_NE(notes.find("above the 250 C that the data of conductors.thermal.strength_loss = morgan reach"), std::string::npos) << notes;
    EXPECT_EQ(notes.find("steel core"), std::string::npos) << notes;
}

TEST(StrengthLoss, ARestartWithOtherLinesIsTakenOrRefused)
{
    const ConductorInputs in = inputs_in("restart_lines");
    std::vector<std::unique_ptr<ConductorLine>> lines;
    lines.push_back(two_spans("P1", in));
    lines.push_back(two_spans("P2", in));
    const unsigned nn = lines[0]->num_nodes();
    const std::vector<std::vector<double>> T{std::vector<double>(nn, 220.0), std::vector<double>(nn, 240.0)};
    const std::vector<std::string> names{"P1", "P2"};
    StrengthLossProps off;
    // both lines followed
    const std::string chk = (scratch() / "chk_lines").string();
    std::filesystem::create_directories(chk);
    StrengthLoss both(StrengthLossModel::Morgan, names, std::vector<StrengthLossProps>{drake(1.0), drake(1.0)}, in.diagnostics_dir);
    both.advance(0.0, 360.0, lines, T, false);
    both.write_checkpoint(chk);
    const double left1 = both.aluminium_remaining(0, 3), left2 = both.aluminium_remaining(1, 3);
    EXPECT_LT(left2, left1);
    auto restore = [&] (StrengthLoss& s, const std::string& dir, std::vector<std::unique_ptr<ConductorLine>>& l) {
        std::string out;
        const std::string err = erf_gtest::abort_message([&] {
            ::testing::internal::CaptureStdout();
            try { s.restore(dir, l); } catch (...) { ::testing::internal::GetCapturedStdout(); throw; }
            out = ::testing::internal::GetCapturedStdout();
        });
        return std::make_pair(err, out);
    };
    // P2's rated strength taken away on the restart: P1 comes back, P2 is not followed
    {
        StrengthLoss s(StrengthLossModel::Morgan, names, std::vector<StrengthLossProps>{drake(1.0), off}, in.diagnostics_dir);
        const auto r = restore(s, chk, lines);
        EXPECT_EQ(r.first, "");
        EXPECT_EQ(s.aluminium_remaining(0, 3), left1);
        EXPECT_EQ(s.aluminium_remaining(1, 3), 1.0);
        EXPECT_EQ(s.span_remaining(1, 0, lines), 1.0);
    }
    // a checkpoint where only P1 was followed, restarted with both: P2 starts without loss, and the run says so
    const std::string chk1 = (scratch() / "chk_one_followed").string();
    std::filesystem::create_directories(chk1);
    {
        StrengthLoss one(StrengthLossModel::Morgan, names, std::vector<StrengthLossProps>{drake(1.0), off}, in.diagnostics_dir);
        one.advance(0.0, 360.0, lines, {T[0], {}}, false);
        one.write_checkpoint(chk1);
        StrengthLoss s(StrengthLossModel::Morgan, names, std::vector<StrengthLossProps>{drake(1.0), drake(1.0)}, in.diagnostics_dir);
        const auto r = restore(s, chk1, lines);
        EXPECT_EQ(r.first, "");
        EXPECT_NE(r.second.find("the checkpoint holds no strength for line P2; its spans start the restart at their rated_breaking_strength"),
                  std::string::npos) << r.second;
        EXPECT_EQ(s.aluminium_remaining(0, 3), left1);
        EXPECT_EQ(s.aluminium_remaining(1, 3), 1.0);
        s.advance(360.0, 360.0, lines, T, false);
        EXPECT_NEAR(1.0 - s.aluminium_remaining(1, 3), morgan_loss_after(240.0, 0.1, StrandAlloy::EC1350, drake_R), 1e-12);
    }
    // another number of lines
    {
        std::vector<std::unique_ptr<ConductorLine>> one_line;
        one_line.push_back(two_spans("P1", in));
        StrengthLoss s(StrengthLossModel::Morgan, {"P1"}, std::vector<StrengthLossProps>{drake(1.0)}, in.diagnostics_dir);
        const auto r = restore(s, chk, one_line);
        EXPECT_NE(r.first.find("holds 2 line(s), this run has 1; conductors.lines must match the run being restarted"), std::string::npos) << r.first;
    }
    // files by hand: another node count, a negative Z, a Harvey fraction above 1 and of 0, a count that is not a number
    auto hand = [&] (const std::string& sub, const std::string& text) {
        const std::string dir = (scratch() / sub).string();
        std::filesystem::create_directories(dir);
        std::ofstream os(dir + "/strength_loss");
        os << text;
        return dir;
    };
    std::vector<std::unique_ptr<ConductorLine>> p1;
    p1.push_back(two_spans("P1", in));
    std::string zeros, ones;
    for (unsigned m = 0; m < nn; ++m) { zeros += "0 "; ones += "1 "; }
    {
        StrengthLoss s(StrengthLossModel::Morgan, {"P1"}, std::vector<StrengthLossProps>{drake(1.0)}, in.diagnostics_dir);
        auto r = restore(s, hand("h_count", "strength_loss morgan 1\nP1 " + std::to_string(nn + 1) + " 1350\n" + zeros + "0 \n"), p1);
        EXPECT_NE(r.first.find("line P1 has " + std::to_string(nn + 1) + " node(s), this run's has " + std::to_string(nn)), std::string::npos) << r.first;
        r = restore(s, hand("h_huge", "strength_loss morgan 1\nP1 99999999999999 1350\n"), p1);
        EXPECT_NE(r.first.find("node(s), this run's has " + std::to_string(nn)), std::string::npos) << r.first;
        r = restore(s, hand("h_negative", "strength_loss morgan 1\nP1 " + std::to_string(nn) + " 1350\n-1 " + zeros.substr(2) + "\n"), p1);
        EXPECT_NE(r.first.find("malformed conductor checkpoint"), std::string::npos) << r.first;
        r = restore(s, hand("h_ok", "strength_loss morgan 1\nP1 " + std::to_string(nn) + " 1350\n" + zeros + "\n"), p1);
        EXPECT_EQ(r.first, "");
        r = restore(s, hand("h_tag", "strengthloss morgan 1\nP1 " + std::to_string(nn) + " 1350\n" + zeros + "\n"), p1);
        EXPECT_NE(r.first.find("malformed conductor checkpoint"), std::string::npos) << r.first;
    }
    {
        StrengthLoss s(StrengthLossModel::Harvey, {"P1"}, std::vector<StrengthLossProps>{drake(1.0)}, in.diagnostics_dir);
        auto r = restore(s, hand("h_above", "strength_loss harvey 1\nP1 " + std::to_string(nn) + " 1350\n1.5 " + ones.substr(2) + "\n"), p1);
        EXPECT_NE(r.first.find("malformed conductor checkpoint"), std::string::npos) << r.first;
        r = restore(s, hand("h_zero", "strength_loss harvey 1\nP1 " + std::to_string(nn) + " 1350\n0 " + ones.substr(2) + "\n"), p1);
        EXPECT_NE(r.first.find("malformed conductor checkpoint"), std::string::npos) << r.first;
        r = restore(s, hand("h_ones", "strength_loss harvey 1\nP1 " + std::to_string(nn) + " 1350\n" + ones + "\n"), p1);
        EXPECT_EQ(r.first, "");
        EXPECT_EQ(s.aluminium_remaining(0, 2), 1.0);
    }
}
