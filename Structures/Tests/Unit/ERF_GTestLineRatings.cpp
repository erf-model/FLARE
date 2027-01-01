// Unit tests of the ratings along a line route (Structures/Ratings/ERF_LineRatings.H, erf.structures.model = line_ratings).
// They run in the serial unit executable and, on 2 ranks, in the parallel one: every result must be the same on every rank.
//
// ARouteFileIsReadAndAMalformedOneRefused: blanks, commas and comments; every kind of bad row, by its message.
// ASpanIsDividedIntoEqualStepsNoLongerThanTheSpacing.
// TheSpansHangAsParabolasBetweenSupportsOnASlope: the points' x, y and z against the closed form, over a sloping terrain,
//     with supports of different heights; two spans share their support's point.
// AFixedHeightFollowsTheGround: span_shape = fixed_height over the slope; and over an immersed terrain's surface.
// EachSpanTakesItsWorstPointsRating: a wind that changes along the route, a wire that changes along the line: each span's
//     rating, point and weather against steady_rating() at the wind computed here; the limiting span in line_limit.dat.
// AFireLowersTheRatingAndTheOtherColumnKeepsIt: against the point-source sum written out here; a fire without
//     radiative_fraction or cutoff_radius is refused, naming line_ratings' key.
// TheOutputIntervalCarriesOverARestart: output_int = 2 from a checkpoint at an odd step, on the logs of a longer run.
// TheSunFollowsTheDate: line_ratings.solar_model = clear_sky on 21 June 2026 at 40 N: at 06:00 UTC the east-west spans
//     receive about sin(23.44 deg) of IEEE 738's 578 W/m^2 for a sun 14.8 deg up, each rating is the balance's with the flux logged for its point, and
//     line_rating.dat carries that flux in a last column; at midnight the flux is 0 and the ratings are those without a
//     sun; the constant model keeps solar_flux and the log's twelve columns; a restart with the same setting is
//     taken, one with another start_datetime or with the other model is refused by its key.
// ASpanOnTheGroundOrOutOfTheDomainIsRefused.
// EveryInputIsChecked: a missing key and a value out of range, each by its name.
// TheTieGoesToTheFirstSpan.

#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>

#include <ERF_EOS.H>
#include <ERF_IndexDefines.H>
#include <ERF_StructureModel.H>

#include "ERF_GTestTempDir.H"
#include "ERF_GTestThrowOnAbort.H"
#include "ERF_LineRatings.H"

using namespace erf_ratings;
using amrex::Real;

// Named, not anonymous: on Windows CUDA takes a device lambda only in a function with external linkage
namespace gtest_line_ratings {

constexpr double half_pi = 1.57079632679489661923;
constexpr double slope = 0.02;
constexpr double theta = 310.0;
constexpr double rho = 1.1;
// a tolerance for values that pass through ERF's Real
constexpr double tol = (sizeof(Real) == 8) ? 1.0e-6 : 0.3;

/** v(x) = 2 + x / 250 across the route, on y faces; nothing else moves. */
void fill (amrex::MultiFab& u, amrex::MultiFab& v, amrex::MultiFab& w, amrex::MultiFab& cons, const amrex::Geometry& geom)
{
    u.setVal(0.0);
    w.setVal(0.0);
    cons.setVal(0.0);
    cons.setVal(static_cast<Real>(rho), Rho_comp, 1, 1);
    cons.setVal(static_cast<Real>(rho * theta), RhoTheta_comp, 1, 1);
    const Real dx = geom.CellSize(0);
    for (amrex::MFIter mfi(v); mfi.isValid(); ++mfi) {
        auto a = v.array(mfi);
        amrex::ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            a(i, j, k) = Real(2.0) + (static_cast<Real>(i) + Real(0.5)) * dx / Real(250.0);
        });
    }
}

/** A terrain that rises by `slope` in x under a mesh whose levels follow it. */
void fill_heights (amrex::MultiFab& z, const amrex::Geometry& geom)
{
    const Real dx = geom.CellSize(0), dz = geom.CellSize(2);
    for (amrex::MFIter mfi(z); mfi.isValid(); ++mfi) {
        auto a = z.array(mfi);
        amrex::ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            a(i, j, k) = static_cast<Real>(slope) * static_cast<Real>(i) * dx + static_cast<Real>(k) * dz;
        });
    }
}

/** One burning cell, (20, 25) of a 20 m grid: its centre is (410, 510). */
void fill_burning (amrex::MultiFab& q)
{
    q.setVal(0.0);
    q.setVal(Real(5.0e5), amrex::Box(amrex::IntVect(20, 25, 0), amrex::IntVect(20, 25, 0)), 0, 1);
}

/** 1000 x 1000 x 200 m, cells of 50 x 50 x 10 m in boxes of 10 cells. */
struct Mesh
{
    amrex::Geometry geom;
    amrex::BoxArray ba;
    amrex::DistributionMapping dm;
    amrex::MultiFab u, v, w, cons, znd;
    Mesh ()
    {
        const amrex::Box dom(amrex::IntVect(0, 0, 0), amrex::IntVect(19, 19, 19));
        geom.define(dom, amrex::RealBox({0.0, 0.0, 0.0}, {1000.0, 1000.0, 200.0}), 0, {0, 0, 0});
        ba = amrex::BoxArray(dom);
        ba.maxSize(10);
        dm.define(ba);
        u.define(amrex::convert(ba, amrex::IntVect(1, 0, 0)), dm, 1, 1);
        v.define(amrex::convert(ba, amrex::IntVect(0, 1, 0)), dm, 1, 1);
        w.define(amrex::convert(ba, amrex::IntVect(0, 0, 1)), dm, 1, 1);
        cons.define(ba, dm, RhoTheta_comp + 1, 1);
        znd.define(amrex::convert(ba, amrex::IntVect(1, 1, 1)), dm, 1, 1);
        fill(u, v, w, cons, geom);
        fill_heights(znd, geom);
    }
};

std::string scratch (const std::string& name)
{
    struct Root {
        std::filesystem::path p;
        ~Root () { std::error_code ec; std::filesystem::remove_all(p, ec); }
    };
    static const Root root{erf_gtest_temp_path("erf_gtest_lineratings")};   // the same on every rank
    const std::string dir = (root.p / name).string();
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::filesystem::remove_all(dir);
        std::filesystem::create_directories(dir);
    }
    amrex::ParallelDescriptor::Barrier();
    return dir;
}

void write_file (const std::string& f, const std::string& text)
{
    if (amrex::ParallelDescriptor::IOProcessor()) { std::ofstream(f) << text; }
    amrex::ParallelDescriptor::Barrier();
}

std::vector<std::vector<std::string>> rows (const std::string& f)
{
    amrex::ParallelDescriptor::Barrier();
    std::ifstream in(f);
    std::vector<std::vector<std::string>> out;
    for (std::string l; std::getline(in, l);) {
        std::istringstream s(l);
        std::vector<std::string> r;
        for (std::string c; s >> c;) { r.push_back(c); }
        out.push_back(r);
    }
    return out;
}

using Keys = std::vector<std::pair<std::string, std::vector<double>>>;

const Keys drake_keys {
    {"drake.diameter", {0.0281}}, {"drake.absorptivity", {0.5}}, {"drake.emissivity", {0.5}},
    {"drake.resistance", {7.283e-5, 8.688e-5}}, {"drake.resistance_temperatures", {25.0, 75.0}},
    {"drake.max_operating_temperature", {100.0}}, {"drake.mass_per_length", {1.628}}, {"drake.horizontal_tension", {3.0e4}}};

/** Clears line_ratings.* and sets the route, the Drake wire, a second wire that may only reach 75 C, and `more`. */
std::string inputs (const std::string& name, const std::string& route, const Keys& more = {}, const std::string& without = "")
{
    const std::string dir = scratch(name);
    write_file(dir + "/route.txt", route);
    for (const std::string& e : amrex::ParmParse::getEntries("line_ratings")) { amrex::ParmParse().remove(e.c_str()); }
    amrex::ParmParse pp("line_ratings");
    pp.add("route_file", dir + "/route.txt");
    pp.add("diagnostics_dir", dir + "/out");
    Keys all = drake_keys;
    for (const auto& k : drake_keys) { all.emplace_back("cool" + k.first.substr(5), k.second); }
    for (auto& k : all) { if (k.first == "cool.max_operating_temperature") { k.second = {75.0}; } }
    for (const auto& k : more) {
        bool found = false;
        for (auto& a : all) { if (a.first == k.first) { a.second = k.second; found = true; } }
        if (!found) { all.push_back(k); }
    }
    for (const auto& k : all) {
        if (k.first == without) { continue; }
        if (k.first == "output_int" || k.first == "anchor_level") { pp.add(k.first.c_str(), static_cast<int>(k.second[0])); }
        else if (k.second.size() == 1) { pp.add(k.first.c_str(), k.second[0]); }
        else { pp.addarr(k.first.c_str(), k.second); }
    }
    return dir;
}

erf_conductors::LineThermalProps drake ()
{
    erf_conductors::LineThermalProps p;
    p.diameter = 0.0281; p.absorptivity = 0.5; p.emissivity = 0.5;
    p.resistance = {{7.283e-5, 8.688e-5}}; p.resistance_temperatures = {{25.0, 75.0}};
    return p;
}

double air_temperature () { return static_cast<double>(getTgivenRandRTh(static_cast<Real>(rho), static_cast<Real>(rho * theta))) - 273.15; }

/** Every rank must hold v, bit for bit. */
void expect_same_on_ranks (double v)
{
    double lo = v, hi = v;
    amrex::ParallelAllReduce::Min(lo, amrex::ParallelDescriptor::Communicator());
    amrex::ParallelAllReduce::Max(hi, amrex::ParallelDescriptor::Communicator());
    EXPECT_EQ(lo, hi);
}

const char* const route = "# line wire x y height\n"
                          "A drake 100 510 30\n"
                          "A cool 400 510 40\n"
                          "A - 700, 510 , 30   # the last support\n"
                          "\n"
                          "B,drake,100,200,30\n"
                          "B,drake,900,200,30\n";

} // namespace gtest_line_ratings
using namespace gtest_line_ratings;

TEST(LineRatings, ARouteFileIsReadAndAMalformedOneRefused)
{
    const std::vector<RouteLine> l = parse_route(route, "r");
    ASSERT_EQ(l.size(), 2u);
    EXPECT_EQ(l[0].name, "A"); EXPECT_EQ(l[1].name, "B");
    ASSERT_EQ(l[0].supports.size(), 3u); ASSERT_EQ(l[1].supports.size(), 2u);
    EXPECT_EQ(l[0].supports[1].wire, "cool"); EXPECT_EQ(l[0].supports[2].wire, "-");
    EXPECT_EQ(l[0].supports[1].x, 400.0); EXPECT_EQ(l[0].supports[1].y, 510.0); EXPECT_EQ(l[0].supports[1].height, 40.0);
    auto refused = [] (const std::string& text) { return erf_gtest::abort_message([&] { parse_route(text, "r"); }); };
    const std::vector<std::pair<std::string,std::string>> bad{
        {"", "holds no supports"},
        {"# only a comment\n", "holds no supports"},
        {"A w 0 0 30\nA w 1 0\n", "row 2: a support has five fields"},
        {"A w 0 0 30\nA w 1 0 30 5\n", "row 2: a support has five fields"},
        {"A,w,0,0,30\nA,,1,0,30\n", "row 2: an empty field"},
        {"A,w,0,0,30,\n", "row 1: an empty field"},
        {"A w 0 0 30\nA w 1 zero 30\n", "row 2: y must be a finite number"},
        {"A w 0 0 30\nA w 1x 0 30\n", "row 2: x must be a finite number"},
        {"A w nan 0 30\n", "row 1: x must be a finite number"},
        {"A w 0 0 0\n", "row 1: the height of the conductor"},
        {"A.b w 0 0 30\n", "row 1: the line's name"},
        {"A w/2 0 0 30\n", "row 1: the wire's name"},
        {"A w 0 0 30\n", "line A: it has one support"},
        {"A w 0 0 30\nB w 0 0 30\nB w 1 0 30\n", "line A: it has one support"},
        {"A w 0 0 30\nA w 1 0 30\nB w 0 0 30\nB w 1 0 30\nA w 2 0 30\n", "row 5: line A has rows further up"},
        {"A w 0 0 30\nA w 0 0 40\n", "row 2: the support is at the same place"},
        {"A - 0 0 30\nA w 1 0 30\n", "row 2: the support before it has no wire"},
        {"A w 0 0 30\nA other 1 0 30\n", "line A: no span starts at its last support"}};
    for (const auto& b : bad) { EXPECT_NE(refused(b.first).find(b.second), std::string::npos) << b.first << " gave: " << refused(b.first); }
}

TEST(LineRatings, ASpanIsDividedIntoEqualStepsNoLongerThanTheSpacing)
{
    EXPECT_EQ(span_steps(300.0, 25.0), 12);
    EXPECT_EQ(span_steps(300.1, 25.0), 13);
    EXPECT_EQ(span_steps(10.0, 25.0), 2) << "the ends and the middle at least";
    EXPECT_EQ(span_steps(4.2, 0.7), 6) << "4.2 / 0.7 is above 6 in floating point";
    // IEEE Std 738's Drake at 30 kN over 300 m: 1.628 * 9.81 * 300^2 / (8 * 30000) = 5.989 m
    EXPECT_NEAR(parabola_sag(1.628 * 9.81, 3.0e4, 300.0), 5.98901, 1e-5);
}

TEST(LineRatings, TheSpansHangAsParabolasBetweenSupportsOnASlope)
{
    inputs("shape", route, {{"point_spacing", {50.0}}, {"drake.horizontal_tension", {3.0e5}}});
    Mesh m;
    LineRatings r(0);
    r.place(m.ba, &m.znd, m.geom);
    const std::vector<Real>& p = r.points();
    // A: 6 + 6 steps, 13 points with the shared support; B: 16 steps, 17 points
    ASSERT_EQ(p.size(), 3u * (13u + 17u));
    const double w = 1.628 * 9.81;
    for (std::size_t n = 0; n < 13; ++n) {
        const double x = 100.0 + 50.0 * static_cast<double>(n);
        const bool first = n < 6;
        const double x0 = first ? 100.0 : 400.0, z0 = slope * x0 + (first ? 30.0 : 40.0), z1 = slope * (x0 + 300.0) + (first ? 40.0 : 30.0);
        const double f = (x - x0) / 300.0, sag = w * 300.0 * 300.0 / (8.0 * (first ? 3.0e5 : 3.0e4));   // each wire's own tension
        EXPECT_NEAR(p[3*n], x, tol); EXPECT_NEAR(p[3*n+1], 510.0, tol);
        EXPECT_NEAR(p[3*n+2], z0 + f * (z1 - z0) - 4.0 * sag * f * (1.0 - f), 1e-3) << "point " << n;
    }
}

TEST(LineRatings, AFixedHeightFollowsTheGround)
{
    inputs("fixed", route, {{"height_above_ground", {12.0}}}, "drake.horizontal_tension");   // no tension needed
    amrex::ParmParse("line_ratings").add("span_shape", std::string("fixed_height"));
    Mesh m;
    {
        LineRatings r(0);
        r.place(m.ba, &m.znd, m.geom);
        for (std::size_t n = 0; n < r.points().size() / 3; ++n) {
            EXPECT_NEAR(r.points()[3*n+2], slope * static_cast<double>(r.points()[3*n]) + 12.0, 1e-3);
        }
    }
    // an immersed terrain: a flat mesh, and the surface at the nodes, here y / 100
    amrex::FArrayBox surface(amrex::Box(amrex::IntVect(-3, -3, 0), amrex::IntVect(23, 23, 0)), 1, amrex::The_Pinned_Arena());
    const auto s = surface.array();
    for (int j = -3; j <= 23; ++j) { for (int i = -3; i <= 23; ++i) { s(i, j, 0) = Real(0.5) * static_cast<Real>(j); } }
    LineRatings r(0);
    r.set_ground_surface(surface, m.geom);
    r.place(m.ba, nullptr, m.geom);
    for (std::size_t n = 0; n < r.points().size() / 3; ++n) {
        EXPECT_NEAR(r.points()[3*n+2], 0.01 * static_cast<double>(r.points()[3*n+1]) + 12.0, 1e-3);
    }
}

TEST(LineRatings, EachSpanTakesItsWorstPointsRating)
{
    const std::string dir = inputs("rate", route, {{"point_spacing", {50.0}}, {"drake.horizontal_tension", {3.0e5}}});
    Mesh m;
    LineRatings r(0);
    r.place(m.ba, &m.znd, m.geom);
    const std::vector<SpanResult> s = r.rate(0, m.u, m.v, m.w, m.cons, &m.znd, m.geom, nullptr, 0.0);
    ASSERT_EQ(s.size(), 3u);
    const double T = air_temperature();
    // the wind blows across the route and is weakest where a span begins
    const std::vector<double> x0{100.0, 400.0, 100.0}, T_max{100.0, 75.0, 100.0}, point{0.0, 6.0, 0.0};
    for (std::size_t i = 0; i < 3; ++i) {
        const double V = 2.0 + x0[i] / 250.0;
        const double I = erf_conductors::steady_rating(drake(), {}, T_max[i], T, T, V, half_pi, 0.0);
        EXPECT_NEAR(s[i].rating, I, 100.0 * tol) << "span " << i;
        EXPECT_EQ(s[i].point, point[i]) << "span " << i << ": counted along its line";
        EXPECT_NEAR(s[i].wind, V, tol); EXPECT_NEAR(s[i].T_air, T, 10.0 * tol); EXPECT_NEAR(s[i].angle, 90.0, 0.1);
        EXPECT_EQ(s[i].E_fire, 0.0); EXPECT_EQ(s[i].rating_no_fire, s[i].rating);
        expect_same_on_ranks(s[i].rating);
    }
    // the second span has more wind and still the lower rating: its wire may only reach 75 C
    ASSERT_LT(s[1].rating, s[0].rating);
    r.advance(0, 7.5, m.u, m.v, m.w, m.cons, &m.znd, m.geom, nullptr);
    const auto log = rows(dir + "/out/line_rating.dat"), lim = rows(dir + "/out/line_limit.dat");
    ASSERT_EQ(log.size(), 4u); ASSERT_EQ(lim.size(), 3u);
    for (std::size_t i = 1; i < 4; ++i) {
        ASSERT_EQ(log[i].size(), 12u);
        ASSERT_EQ(log[0].size(), 13u) << "a # and a name per column";
        EXPECT_EQ(log[i][0], "7.5") << "the time of the state that is rated";
        EXPECT_NEAR(std::stod(log[i][4]), s[i-1].rating, 1e-6);
    }
    EXPECT_EQ(log[2][1], "A"); EXPECT_EQ(log[2][2], "1"); EXPECT_EQ(log[2][3], "75"); EXPECT_EQ(log[2][5], "6");
    ASSERT_EQ(lim[1].size(), 10u); ASSERT_EQ(lim[0].size(), 11u);
    EXPECT_EQ(lim[1][1], "A"); EXPECT_EQ(lim[1][2], log[2][4]); EXPECT_EQ(lim[1][3], "1"); EXPECT_EQ(lim[1][4], "6");
    EXPECT_NEAR(std::stod(lim[1][5]), 400.0, tol); EXPECT_NEAR(std::stod(lim[1][6]), 510.0, tol);
    EXPECT_NEAR(std::stod(lim[1][7]), slope * 400.0 + 40.0, 1e-3); EXPECT_EQ(lim[1][9], "1");
    EXPECT_EQ(lim[2][1], "B"); EXPECT_EQ(lim[2][3], "0");
}

TEST(LineRatings, ACoveredWireIsRatedThroughItsCover)
{
    inputs("covered", route, {{"point_spacing", {50.0}}, {"drake.horizontal_tension", {3.0e5}},
                              {"drake.cover_thickness", {4.0e-3}}, {"drake.cover_conductivity", {0.29}}});
    Mesh m;
    LineRatings r(0);
    r.place(m.ba, &m.znd, m.geom);
    const std::vector<SpanResult> s = r.rate(0, m.u, m.v, m.w, m.cons, &m.znd, m.geom, nullptr, 0.0);
    ASSERT_EQ(s.size(), 3u);
    const double T = air_temperature(), V = 2.4;
    erf_conductors::LineThermalProps p = drake();
    const double bare = erf_conductors::steady_rating(p, {}, 100.0, T, T, V, half_pi, 0.0);
    p.cover.on = true; p.cover.thickness = 4.0e-3; p.cover.conductivity = 0.29;
    const double covered = erf_conductors::steady_rating(p, {}, 100.0, T, T, V, half_pi, 0.0);
    EXPECT_LT(covered, 0.95 * bare);
    EXPECT_NEAR(s[0].rating, covered, 100.0 * tol);
    // the wire without the keys stays bare
    EXPECT_NEAR(s[1].rating, erf_conductors::steady_rating(drake(), {}, 75.0, T, T, 3.6, half_pi, 0.0), 100.0 * tol);
    // the keys' checks
    inputs("covered", route, {{"drake.cover_thickness", {4.0e-3}}});
    EXPECT_NE(erf_gtest::abort_message([] { LineRatings q(0); }).find("line_ratings.drake.cover_conductivity is needed with cover_thickness"), std::string::npos);
    inputs("covered", route, {{"drake.cover_thickness", {0.015}}, {"drake.cover_conductivity", {0.29}}});
    EXPECT_NE(erf_gtest::abort_message([] { LineRatings q(0); }).find("line_ratings.drake.cover_thickness must be"), std::string::npos);
}

TEST(LineRatings, AFireLowersTheRatingAndTheOtherColumnKeepsIt)
{
    const Keys fire_keys{{"point_spacing", {50.0}}, {"drake.horizontal_tension", {3.0e5}}, {"radiative_fraction", {0.3}},
                         {"cutoff_radius", {250.0}}, {"source_height", {2.0}}};
    inputs("fire", route, fire_keys);
    Mesh m;
    const amrex::Geometry fg(amrex::Box(amrex::IntVect(0, 0, 0), amrex::IntVect(49, 49, 0)),
                             amrex::RealBox({0.0, 0.0, 0.0}, {1000.0, 1000.0, 200.0}), 0, {0, 0, 0});
    amrex::BoxArray fba(fg.Domain());
    fba.maxSize(25);
    amrex::MultiFab q(fba, amrex::DistributionMapping(fba), 1, 0);
    fill_burning(q);
    const StructureFire fire{fg, 0, 0.0, &q, nullptr, [] () { return Real(-1.0); }};
    LineRatings r(0);
    r.place(m.ba, &m.znd, m.geom);
    const auto off = r.rate(0, m.u, m.v, m.w, m.cons, &m.znd, m.geom, nullptr, 0.0);
    const auto on = r.rate(0, m.u, m.v, m.w, m.cons, &m.znd, m.geom, &fire, 0.0);
    // the source stands 2 m above the slope at (410, 510); the line's support at x = 400 is point 6, the first of span 1
    const std::vector<Real>& p = r.points();
    const std::array<double,3> ray{{static_cast<double>(p[18]) - 410.0, 0.0, static_cast<double>(p[20]) - (slope * 410.0 + 2.0)}};
    const double R2 = ray[0] * ray[0] + ray[2] * ray[2];
    std::array<double,3> t{{static_cast<double>(p[21] - p[18]), 0.0, static_cast<double>(p[23] - p[20])}};
    const double tl = std::sqrt(t[0] * t[0] + t[2] * t[2]);
    const double sin_psi = std::abs(t[2] * ray[0] - t[0] * ray[2]) / (tl * std::sqrt(R2));
    const double E = 0.3 * 5.0e5 * 400.0 * sin_psi / (8.0 * half_pi * R2);
    ASSERT_GT(E, 1000.0);
    EXPECT_EQ(on[1].point, 6.0);
    EXPECT_NEAR(on[1].E_fire, E, 1e-3 * E * (sizeof(Real) == 8 ? 1e-3 : 1.0));
    const double T = air_temperature();
    EXPECT_NEAR(on[1].rating, erf_conductors::steady_rating(drake(), {}, 75.0, T, T, on[1].wind, on[1].angle * half_pi / 90.0, on[1].E_fire), 1e-6);
    EXPECT_LT(on[1].rating, 0.9 * off[1].rating);
    for (std::size_t i = 0; i < 3; ++i) { EXPECT_EQ(on[i].rating_no_fire, off[i].rating); EXPECT_EQ(on[i].point_no_fire, off[i].point); }
    EXPECT_EQ(on[2].rating, off[2].rating) << "the other line is farther than the cutoff";
    for (const std::string key : {"radiative_fraction", "cutoff_radius"}) {
        inputs("fire_" + key, route, fire_keys, key);
        LineRatings n(0);
        n.place(m.ba, &m.znd, m.geom);
        const std::string msg = erf_gtest::abort_message([&] { n.rate(0, m.u, m.v, m.w, m.cons, &m.znd, m.geom, &fire, 0.0); });
        EXPECT_NE(msg.find("line_ratings." + key + " is needed"), std::string::npos) << msg;
    }
}

TEST(LineRatings, TheOutputIntervalCarriesOverARestart)
{
    const std::string dir = inputs("restart", route, {{"output_int", {2.0}}, {"drake.horizontal_tension", {3.0e5}}});
    Mesh m;
    auto steps = [&] (LineRatings& r, int first, int end) {
        for (int n = first; n < end; ++n) { r.advance(0, 0.5 * n, m.u, m.v, m.w, m.cons, &m.znd, m.geom, nullptr); }
    };
    const std::string chk = dir + "/chk";
    if (amrex::ParallelDescriptor::IOProcessor()) { std::filesystem::create_directories(chk); }
    amrex::ParallelDescriptor::Barrier();
    LineRatings a(0);
    a.place(m.ba, &m.znd, m.geom);
    steps(a, 0, 5);
    a.write_checkpoint(chk);
    steps(a, 5, 9);
    const auto whole = rows(dir + "/out/line_rating.dat"), whole_lim = rows(dir + "/out/line_limit.dat");
    ASSERT_EQ(whole.size(), 1u + 3u * 5u) << "steps 0, 2, 4, 6 and 8";
    LineRatings b(0);
    b.place(m.ba, &m.znd, m.geom);
    b.restore(chk, 2.5);
    EXPECT_EQ(rows(dir + "/out/line_rating.dat").size(), 1u + 3u * 3u) << "the rows after the checkpoint go";
    steps(b, 5, 9);
    EXPECT_EQ(rows(dir + "/out/line_rating.dat"), whole);
    EXPECT_EQ(rows(dir + "/out/line_limit.dat"), whole_lim);
    // from a checkpoint on an output step, that step's row is written again, once
    LineRatings c(0);
    c.place(m.ba, &m.znd, m.geom);
    write_file(chk + "/line_ratings", "step = 6\n");
    c.restore(chk, 3.0);
    steps(c, 6, 9);
    EXPECT_EQ(rows(dir + "/out/line_rating.dat"), whole);
    // a checkpoint written without the ratings: they start there
    LineRatings d(0);
    d.place(m.ba, &m.znd, m.geom);
    d.restore(dir, 3.5);
    steps(d, 7, 8);
    EXPECT_EQ(rows(dir + "/out/line_rating.dat").back()[0], "3.5");
}

TEST(LineRatings, TheSunFollowsTheDate)
{
    const Keys more{{"point_spacing", {50.0}}, {"drake.horizontal_tension", {3.0e5}}};
    const std::string dir = inputs("sun", route, more);
    // the keys go when the test ends, also when an assertion ends it early
    struct Keys_guard {
        ~Keys_guard () {
            amrex::ParmParse().remove("start_datetime");
            amrex::ParmParse("erf").remove("rad_cons_lat");
            amrex::ParmParse("erf").remove("rad_cons_lon");
            amrex::ParmParse("line_ratings").remove("solar_model");
        }
    } keys_guard;
    const std::string chk = dir + "/chk";
    if (amrex::ParallelDescriptor::IOProcessor()) { std::filesystem::create_directories(chk); }
    amrex::ParallelDescriptor::Barrier();
    amrex::ParmParse("line_ratings").add("solar_model", std::string("clear_sky"));
    amrex::ParmParse().add("start_datetime", std::string("2026-06-21 00:00:00"));
    amrex::ParmParse("erf").add("rad_cons_lat", 40.0);
    amrex::ParmParse("erf").add("rad_cons_lon", 0.0);
    Mesh m;
    const double T = air_temperature();
    const std::vector<double> T_max{100.0, 75.0, 100.0};
    {
        LineRatings r(0);
        r.place(m.ba, &m.znd, m.geom);
        // 6 h after the start: the sun is in the east, 14.8 degrees up; the spans run east-west
        const std::vector<SpanResult> s = r.rate(0, m.u, m.v, m.w, m.cons, &m.znd, m.geom, nullptr, 21600.0);
        ASSERT_EQ(s.size(), 3u);
        for (std::size_t i = 0; i < 3; ++i) {
            // a level east-west conductor receives sin(23.44 deg) = 0.398 of the 578 W/m^2, 230 W/m^2; the spans' slope
            // moves it a little
            EXPECT_GT(s[i].E_sun, 190.0) << "span " << i;
            EXPECT_LT(s[i].E_sun, 272.0) << "span " << i;
            erf_conductors::ThermalSettings sn;
            sn.solar_flux = s[i].E_sun;
            EXPECT_NEAR(s[i].rating, erf_conductors::steady_rating(drake(), sn, T_max[i], T, T, s[i].wind, half_pi, 0.0), 100.0 * tol);
            expect_same_on_ranks(s[i].rating);
            expect_same_on_ranks(s[i].E_sun);
        }
        // midnight
        const std::vector<SpanResult> night = r.rate(0, m.u, m.v, m.w, m.cons, &m.znd, m.geom, nullptr, 0.0);
        for (std::size_t i = 0; i < 3; ++i) {
            EXPECT_EQ(night[i].E_sun, 0.0);
            EXPECT_NEAR(night[i].rating, erf_conductors::steady_rating(drake(), {}, T_max[i], T, T, night[i].wind, half_pi, 0.0), 100.0 * tol);
            EXPECT_GT(night[i].rating, s[i].rating + 1.0) << "span " << i;
        }
        r.advance(0, 21600.0, m.u, m.v, m.w, m.cons, &m.znd, m.geom, nullptr);
        const auto log = rows(dir + "/out/line_rating.dat");
        ASSERT_EQ(log.size(), 4u);
        EXPECT_EQ(log[0].back(), "E_sun_W_m2");
        for (std::size_t i = 1; i < 4; ++i) {
            ASSERT_EQ(log[i].size(), 13u);
            EXPECT_NEAR(std::stod(log[i][12]), s[i-1].E_sun, 1e-6);
            EXPECT_NEAR(std::stod(log[i][4]), s[i-1].rating, 1e-6);
        }
        // a restart with the same model and start is taken; one from another start of the run is refused
        r.write_checkpoint(chk);
        LineRatings same(0);
        same.place(m.ba, &m.znd, m.geom);
        EXPECT_EQ(erf_gtest::abort_message([&] { same.restore(chk, 21600.0); }), "");
        amrex::ParmParse().remove("start_datetime");
        amrex::ParmParse().add("start_datetime", std::string("2026-06-22 00:00:00"));
        LineRatings moved(0);
        moved.place(m.ba, &m.znd, m.geom);
        // one rank: the refusal comes from the rank that reads the file, before it tells the others
        if (amrex::ParallelDescriptor::NProcs() == 1) {
            const std::string msg = erf_gtest::abort_message([&] { moved.restore(chk, 21600.0); });
            EXPECT_NE(msg.find("start_datetime = \"2026-06-22 00:00:00\", but the checkpoint"), std::string::npos) << msg;
        }
    }
    // the constant model: solar_flux on every span at every time, and the log as it was
    amrex::ParmParse("line_ratings").remove("solar_model");
    amrex::ParmParse("line_ratings").add("solar_flux", 1000.0);
    {
        LineRatings r(0);
        r.place(m.ba, &m.znd, m.geom);
        const std::vector<SpanResult> s = r.rate(0, m.u, m.v, m.w, m.cons, &m.znd, m.geom, nullptr, 0.0);
        erf_conductors::ThermalSettings sn;
        sn.solar_flux = 1000.0;
        for (std::size_t i = 0; i < 3; ++i) {
            EXPECT_EQ(s[i].E_sun, 1000.0);
            EXPECT_NEAR(s[i].rating, erf_conductors::steady_rating(drake(), sn, T_max[i], T, T, s[i].wind, half_pi, 0.0), 100.0 * tol);
        }
        r.advance(0, 0.0, m.u, m.v, m.w, m.cons, &m.znd, m.geom, nullptr);
        const auto log = rows(dir + "/out/line_rating.dat");
        ASSERT_EQ(log.size(), 4u);
        EXPECT_EQ(log[1].size(), 12u);
        // the clear-sky checkpoint is refused by the constant model: its rows have another width
        if (amrex::ParallelDescriptor::NProcs() == 1) {
            const std::string msg = erf_gtest::abort_message([&] { r.restore(chk, 0.0); });
            EXPECT_NE(msg.find("line_ratings.solar_model = constant, but the checkpoint '" + chk + "/line_ratings' was written with clear_sky"),
                      std::string::npos) << msg;
        }
    }
}

TEST(LineRatings, ASpanOnTheGroundOrOutOfTheDomainIsRefused)
{
    Mesh m;
    auto refused = [&] (const std::string& text, const Keys& more = {}) {
        inputs("refused", text, more);
        LineRatings r(0);
        return erf_gtest::abort_message([&] { r.place(m.ba, &m.znd, m.geom); });
    };
    // 800 m at 30 kN sags by 42.6 m between supports of 30 m
    std::string msg = refused("B drake 100 200 30\nB - 900 200 30\n");
    EXPECT_NE(msg.find("line B, span 0 touches the ground"), std::string::npos) << msg;
    EXPECT_NE(msg.find("line_ratings.drake.horizontal_tension"), std::string::npos) << msg;
    msg = refused("B drake 100 200 30\nB drake 300 200 30\nB - 1000.5 200 30\n", {{"drake.horizontal_tension", {3.0e5}}});
    EXPECT_NE(msg.find("line B, span 1 leaves the domain: x"), std::string::npos) << msg;
    msg = refused("B drake 100 200 30\nB - 100 -1 30\n");
    EXPECT_NE(msg.find("line B, span 0 leaves the domain: y"), std::string::npos) << msg;
    msg = refused("B drake 100 200 250\nB - 200 200 250\n");
    EXPECT_NE(msg.find("rises above the domain's top"), std::string::npos) << msg;
    // a level whose grids hold only part of the route
    inputs("refused", route, {{"drake.horizontal_tension", {3.0e5}}});
    LineRatings r(0);
    const amrex::BoxArray part(amrex::Box(amrex::IntVect(0, 0, 0), amrex::IntVect(9, 19, 19)));
    msg = erf_gtest::abort_message([&] { r.place(part, &m.znd, m.geom); });
    EXPECT_NE(msg.find("line_ratings.anchor_level: the grids of level 0 do not cover"), std::string::npos) << msg;
}

TEST(LineRatings, EveryInputIsChecked)
{
    auto message = [&] (const Keys& more, const std::string& without) {
        inputs("inputs", route, more, without);
        return erf_gtest::abort_message([] { LineRatings r(0); });
    };
    EXPECT_EQ(message({}, ""), "");
    for (const auto& k : drake_keys) {
        const std::string msg = message({}, k.first);
        EXPECT_NE(msg.find("line_ratings." + k.first + " is needed"), std::string::npos) << msg;
    }
    const Keys bad{
        {"drake.diameter", {0.0}}, {"drake.absorptivity", {1.1}}, {"drake.emissivity", {-0.1}}, {"drake.max_operating_temperature", {301.0}},
        {"drake.resistance", {7.0e-5}}, {"drake.resistance", {0.0, 7.0e-5}}, {"drake.resistance", {1.0e-3, 1.0e-6}},
        {"drake.resistance_temperatures", {75.0, 25.0}}, {"drake.mass_per_length", {0.0}}, {"drake.horizontal_tension", {0.0}},
        {"point_spacing", {0.0}}, {"output_int", {0.0}}, {"anchor_level", {1.0}}, {"anchor_level", {-2.0}}, {"radiative_fraction", {0.0}},
        {"source_height", {-1.0}}, {"cutoff_radius", {-1.0}}, {"elevation", {1.0e4}}, {"solar_flux", {-1.0}}, {"height_above_ground", {10.0}}};
    for (const auto& k : bad) {
        const std::string msg = message({k}, "");
        EXPECT_NE(msg.find("line_ratings." + k.first), std::string::npos) << k.first << " gave: " << msg;
    }
    inputs("inputs", route);
    amrex::ParmParse("line_ratings").add("span_shape", std::string("catenary"));
    EXPECT_NE(erf_gtest::abort_message([] { LineRatings r(0); }).find("line_ratings.span_shape must be sag or fixed_height"), std::string::npos);
    inputs("inputs", route);
    amrex::ParmParse("line_ratings").remove("route_file");
    EXPECT_NE(erf_gtest::abort_message([] { LineRatings r(0); }).find("name their file in line_ratings.route_file"), std::string::npos);
    amrex::ParmParse("line_ratings").add("route_file", std::string("/no/such/route.txt"));
    EXPECT_NE(erf_gtest::abort_message([] { LineRatings r(0); }).find("cannot open '/no/such/route.txt'"), std::string::npos);
}

TEST(LineRatings, TheTieGoesToTheFirstSpan)
{
    std::vector<SpanResult> r(4);
    const std::vector<double> a{1.0, 5.0, 3.0, 3.0}, b{1.0, 2.0, 2.0, 9.0};
    for (std::size_t i = 0; i < 4; ++i) { r[i].rating = a[i]; r[i].rating_no_fire = b[i]; }
    EXPECT_EQ(limiting_span(r, 1, 3, true), 2u);
    EXPECT_EQ(limiting_span(r, 1, 3, false), 1u);
}
