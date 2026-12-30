#include <gtest/gtest.h>
#include <AMReX_REAL.H>
#include <AMReX_Box.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <cmath>
#include <string>

#include "ERF_FireParams.H"
#include "ERF_AlbiniSpotting.H"

/**
 * @file ERF_GTestSpotLaunch.cpp
 * @brief The launch chance of the spotting model, the fireline length its
 *        launch rate is counted along, the stamp of a landing, and the counts
 *        of one pass.
 *
 * erf.fire.spotting.launch_rate [brands per metre of fireline per second]
 * makes the expected brand count follow the fireline length and the elapsed
 * time; with P_base alone it follows the number of launch cells and of
 * passes, so halving the cell or the step doubles it. A landing stamps the
 * cell it falls in whatever spot_radius is (until December 2026 a radius
 * below the distance to the cell centre stamped nothing).
 */

using namespace amrex;

namespace gtest_spot_launch {

constexpr Real LX = 400.0, LY = 400.0;      // domain [m]
constexpr Real Z_REF = 6.1, Z0 = 0.1;
constexpr Real I_B = 2.0e3;                 // above the 100 kW/m threshold; FM13 lofts to 33 m and drifts about 180 m
constexpr double PI_D = 3.14159265358979323846;

/// A fire grid of n x n cells over the 400 m square with a burned region
/// given by a signed function s(x, y) < 0, burning at I_B everywhere inside
struct Front
{
    int n; Real h;
    BoxArray ba; DistributionMapping dm; Geometry geom;
    MultiFab phi, data, wind, intensity;

    template <class F>
    Front (int n_in, int max_box, F&& s, int per_x = 0) : n(n_in), h(LX / n_in)
    {
        Box domain(IntVect(0, 0, 0), IntVect(n - 1, n - 1, 0));
        ba = BoxArray(domain);
        ba.maxSize(IntVect(max_box, max_box, 1));
        dm = DistributionMapping(ba);
        geom = Geometry(domain, RealBox(0.0, 0.0, 0.0, LX, LY, 1.0), CoordSys::cartesian, {per_x, 0, 0});
        phi.define(ba, dm, 1, 1); data.define(ba, dm, 4, 0); wind.define(ba, dm, 2, 0);
        intensity.define(ba, dm, 1, 0);
        // ghost cells are left at a value the model must not rely on
        phi.setVal(-7.0_rt); data.setVal(0.0_rt); wind.setVal(2.0_rt, 0, 1); wind.setVal(0.0_rt, 1, 1);
        intensity.setVal(0.0_rt);
        for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
            auto p = phi.array(mfi);
            auto I = intensity.array(mfi);
            const Box& bx = mfi.validbox();
            for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
                for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                    const Real v = s((i + 0.5_rt) * h, (j + 0.5_rt) * h);
                    p(i, j, 0) = (v < 0.0_rt) ? -1.0_rt : 1.0_rt;
                    I(i, j, 0) = (v < 0.0_rt) ? I_B : 0.0_rt;
                }
            }
        }
    }

    static FireParams::SpottingParams rate_params (Real rate)
    {
        FireParams::SpottingParams sp;
        sp.enable = true; sp.I_B_min = 100.0; sp.terminal_velocity = 0.5; sp.n_traj_steps = 20;
        sp.spot_radius = 10.0; sp.random_seed = 11;
        sp.launch_from = "front"; sp.front_band = 1; sp.launch_rate = rate;
        sp.P_catch = 0.0;   // no brand ignites, so the front stays as it is from pass to pass
        return sp;
    }

    AlbiniSpotCounts pass (const FireParams::SpottingParams& sp, int step, Real pass_dt, bool normalized = true)
    {
        AlbiniSpotCounts c;
        compute_albini_spotting(phi, data, wind, intensity, geom, sp, step,
                                nullptr, nullptr, 0.5_rt, nullptr, "13", 13, Z_REF, Z0,
                                false, nullptr, nullptr, nullptr, normalized, nullptr, nullptr,
                                nullptr, nullptr, nullptr, pass_dt, &c);
        return c;
    }
};

/// Brands launched over `passes` passes of pass_dt each
Long launched_over (Front& f, const FireParams::SpottingParams& sp, int passes, Real pass_dt)
{
    Long n = 0;
    for (int s = 0; s < passes; ++s) { n += f.pass(sp, 1000 + s, pass_dt).launched; }
    return n;
}

/// Cells of the valid region with phi < 0
Long burned_cells (const MultiFab& phi)
{
    Long n = 0;
    for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
        auto p = phi.const_array(mfi);
        const Box& bx = mfi.validbox();
        for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
            for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                if (p(i, j, 0) < 0.0_rt) { ++n; }
            }
        }
    }
    ParallelDescriptor::ReduceLongSum(n);
    return n;
}

} // namespace gtest_spot_launch

using namespace gtest_spot_launch;

TEST(SpotLaunch, TheChanceIsPBaseOrThePoissonChanceOfTheLength)
{
    const double tol = (sizeof(Real) == 8) ? 1.0e-14 : 1.0e-6;
    // no rate: P_base, whatever the length and the step
    EXPECT_EQ(albini_launch_probability(0.3_rt, 0.0_rt, 10.0_rt, 2.0_rt), 0.3_rt);
    EXPECT_EQ(albini_launch_probability(0.3_rt, 0.0_rt, 0.0_rt, 0.0_rt), 0.3_rt);
    // 0.01 brands/m/s on 10 m for 2 s: 1 - exp(-0.2) = 0.181269246922
    EXPECT_NEAR(albini_launch_probability(0.3_rt, 0.01_rt, 10.0_rt, 2.0_rt), 0.181269246922, (sizeof(Real) == 8) ? 1.0e-12 : 1.0e-6);
    // two passes of half the step leave the same chance of no brand
    const Real p1 = albini_launch_probability(0.0_rt, 0.01_rt, 10.0_rt, 2.0_rt);
    const Real ph = albini_launch_probability(0.0_rt, 0.01_rt, 10.0_rt, 1.0_rt);
    EXPECT_NEAR(1.0 - (1.0 - ph) * (1.0 - ph), p1, tol);
    // and two cells of half the length
    const Real pc = albini_launch_probability(0.0_rt, 0.01_rt, 5.0_rt, 2.0_rt);
    EXPECT_NEAR(1.0 - (1.0 - pc) * (1.0 - pc), p1, tol);
    // a small product is the expected count itself
    EXPECT_NEAR(albini_launch_probability(0.0_rt, 1.0e-4_rt, 10.0_rt, 0.5_rt), 5.0e-4, 2.0e-7);
}

TEST(SpotLaunch, ACellStandsForItsShareOfTheFireline)
{
    const double tol = (sizeof(Real) == 8) ? 1.0e-13 : 1.0e-5;
    // front along y (normal along x): one cell is dy of fireline; along x: dx
    EXPECT_NEAR(albini_front_length_share(3.0_rt, 0.0_rt, 10.0_rt, 20.0_rt), 20.0, tol * 20.0);
    EXPECT_NEAR(albini_front_length_share(0.0_rt, -0.2_rt, 10.0_rt, 20.0_rt), 10.0, tol * 10.0);
    // diagonal of square cells: h / sqrt(2), since two rows of cells line it
    EXPECT_NEAR(albini_front_length_share(1.0_rt, -1.0_rt, 10.0_rt, 10.0_rt), 10.0 / std::sqrt(2.0), tol * 10.0);
    // only the direction counts
    EXPECT_NEAR(albini_front_length_share(1.0_rt, 2.0_rt, 10.0_rt, 10.0_rt),
                albini_front_length_share(50.0_rt, 100.0_rt, 10.0_rt, 10.0_rt), tol * 10.0);
    // normal (3, 4)/5 on 10 x 20 m cells: 200 / (10 0.6 + 20 0.8) = 9.0909...
    EXPECT_NEAR(albini_front_length_share(3.0_rt, 4.0_rt, 10.0_rt, 20.0_rt), 200.0 / 22.0, tol * 10.0);
    // no direction: the side of a square cell of the same area
    EXPECT_NEAR(albini_front_length_share(0.0_rt, 0.0_rt, 10.0_rt, 40.0_rt), 20.0, tol * 20.0);
}

TEST(SpotLaunch, TheFrontCellsSumToTheFirelineLength)
{
    const double tol = (sizeof(Real) == 8) ? 1.0e-10 : 1.0e-4;
    const FireParams::SpottingParams sp = Front::rate_params(1.0e-6_rt);
    // a straight front across the domain, x = 130.3 m: 400 m, on 10 m and on 5 m cells
    for (int n : {40, 80}) {
        Front f(n, n / 2, [] (Real x, Real) { return x - 130.3_rt; });
        const AlbiniSpotCounts c = f.pass(sp, 1, 1.0_rt);
        EXPECT_EQ(c.launch_cells, n) << "one row of front cells";
        EXPECT_NEAR(c.front_length, 400.0, tol * 400.0) << "n = " << n;
    }
    // a front along x on eight boxes (the indicator's ghost cells are filled by the model)
    {
        Front f(80, 20, [] (Real, Real y) { return 222.2_rt - y; });
        EXPECT_NEAR(f.pass(sp, 1, 1.0_rt).front_length, 400.0, tol * 400.0);
    }
    // a 45 degree front through the domain's corners: 400 sqrt(2) m
    for (int n : {40, 80}) {
        Front f(n, n, [] (Real x, Real y) { return x - y - 0.01_rt; });
        const AlbiniSpotCounts c = f.pass(sp, 1, 1.0_rt);
        EXPECT_NEAR(c.front_length, 400.0 * std::sqrt(2.0), 0.03 * 400.0 * std::sqrt(2.0)) << "n = " << n;
    }
    // a 30 degree front and a circle of radius 120.2 m, within 3 % on 5 m and 2.5 m cells
    for (int n : {80, 160}) {
        Front f(n, n / 2, [] (Real x, Real y) {
            return (x - 200.37_rt) * std::cos(Real(PI_D / 6.0)) + (y - 200.11_rt) * std::sin(Real(PI_D / 6.0)); });
        // chord of the line through the square: limited by y in [0, 400], length 400 / cos(30 deg)
        const double L = 400.0 / std::cos(PI_D / 6.0);
        EXPECT_NEAR(f.pass(sp, 1, 1.0_rt).front_length, L, 0.03 * L) << "n = " << n;
        Front g(n, n / 2, [] (Real x, Real y) {
            return std::sqrt((x - 200.37_rt) * (x - 200.37_rt) + (y - 200.11_rt) * (y - 200.11_rt)) - 120.2_rt; });
        const double C = 2.0 * PI_D * 120.2;
        EXPECT_NEAR(g.pass(sp, 1, 1.0_rt).front_length, C, 0.03 * C) << "n = " << n;
    }
}

TEST(SpotLaunch, AFrontOnAPeriodicSeamIsCounted)
{
    // burned for x > 360 m: one front at x = 360 m and, with a periodic x, a
    // second on the seam at x = 400 m, where the unburned cells are the first
    // column across it. Without the periodic x the domain face is no front.
    const double tol = (sizeof(Real) == 8) ? 1.0e-10 : 1.0e-4;
    const FireParams::SpottingParams sp = Front::rate_params(1.0e-6_rt);
    auto band = [] (Real x, Real) { return 360.0_rt - x; };
    Front open_x(40, 20, band, 0), periodic_x(40, 20, band, 1);
    const AlbiniSpotCounts a = open_x.pass(sp, 1, 1.0_rt);
    const AlbiniSpotCounts b = periodic_x.pass(sp, 1, 1.0_rt);
    EXPECT_EQ(a.launch_cells, 40);
    EXPECT_NEAR(a.front_length, 400.0, tol * 400.0);
    EXPECT_EQ(b.launch_cells, 80);
    EXPECT_NEAR(b.front_length, 800.0, tol * 800.0);
    // without the rate the launch set keeps to the cells inside the domain
    FireParams::SpottingParams pb = sp;
    pb.launch_rate = 0.0; pb.P_base = 1.0;
    EXPECT_EQ(periodic_x.pass(pb, 1, 0.0_rt).launch_cells, 40);
}

TEST(SpotLaunch, TheRateGivesTheSameBrandCountOnHalfTheCellAndHalfTheStep)
{
    // 0.002 brands per metre per second on a 400 m front for 1000 s: 800
    // brands expected (less the chance of two in one cell and pass, 1 to 2 % here).
    // The draws are seeded, so the counts are fixed numbers; the tolerance is
    // four standard deviations of the Poisson count, 4 sqrt(800) = 113.
    const Real rate = 0.002_rt;
    const FireParams::SpottingParams sp = Front::rate_params(rate);
    const double expected = rate * 400.0 * 1000.0;
    auto front = [] (Real x, Real) { return x - 130.3_rt; };
    Front coarse(40, 40, front), fine(80, 40, front);
    const Long n_base = launched_over(coarse, sp, 500, 2.0_rt);
    const Long n_half_dt = launched_over(coarse, sp, 1000, 1.0_rt);
    const Long n_half_dx = launched_over(fine, sp, 500, 2.0_rt);
    EXPECT_NEAR(static_cast<double>(n_base), expected, 113.0);
    EXPECT_NEAR(static_cast<double>(n_half_dt), expected, 113.0);
    EXPECT_NEAR(static_cast<double>(n_half_dx), expected, 113.0);

    // P_base (no rate): the count follows the cells and the passes
    FireParams::SpottingParams pb = sp;
    pb.launch_rate = 0.0; pb.P_base = 0.04;
    const Long m_base = launched_over(coarse, pb, 500, 2.0_rt);       // 40 cells x 500 x 0.04 = 800
    const Long m_half_dt = launched_over(coarse, pb, 1000, 1.0_rt);   // 1600
    const Long m_half_dx = launched_over(fine, pb, 500, 2.0_rt);      // 1600
    EXPECT_NEAR(static_cast<double>(m_base), 800.0, 113.0);
    EXPECT_NEAR(static_cast<double>(m_half_dt), 1600.0, 160.0);
    EXPECT_NEAR(static_cast<double>(m_half_dx), 1600.0, 160.0);
}

TEST(SpotLaunch, TheLaunchChanceDoesNotRiseAboveTheThreshold)
{
    // every cell at or above I_B_min launches with P_base: 40 cells, P_base 1
    FireParams::SpottingParams sp = Front::rate_params(0.0_rt);
    sp.P_base = 1.0;
    Front f(40, 40, [] (Real x, Real) { return x - 130.3_rt; });
    EXPECT_EQ(f.pass(sp, 1, 0.0_rt).launched, 40);
    // just above the threshold as well (the lofting height is 0 below it)
    f.intensity.setVal(100.0_rt);
    EXPECT_EQ(f.pass(sp, 1, 0.0_rt).launched, 40);
    f.intensity.setVal(99.0_rt);
    EXPECT_EQ(f.pass(sp, 1, 0.0_rt).launched, 0);
}

TEST(SpotLaunch, ALandingStampsItsCellWhateverTheRadius)
{
    const double tol = (sizeof(Real) == 8) ? 1.0e-12 : 1.0e-5;
    // the stamp: inside the disc the disc's distance; the landing cell always
    EXPECT_NEAR(albini_spot_stamp(4.0_rt, 10.0_rt, false, 10.0_rt, false), -6.0, tol * 10.0);
    EXPECT_NEAR(albini_spot_stamp(4.0_rt, 10.0_rt, true, 10.0_rt, true), -0.6, tol);
    EXPECT_GT(albini_spot_stamp(6.0_rt, 2.5_rt, false, 10.0_rt, false), 0.0_rt) << "outside the disc, not the landing cell";
    EXPECT_NEAR(albini_spot_stamp(6.0_rt, 2.5_rt, true, 10.0_rt, false), -5.0, tol * 10.0) << "half the cell side";
    EXPECT_NEAR(albini_spot_stamp(6.0_rt, 2.5_rt, true, 10.0_rt, true), -1.0, tol) << "-5 / 2.5 held at -1";
    EXPECT_NEAR(albini_spot_stamp(6.0_rt, 8.0_rt, true, 10.0_rt, true), -0.25, tol) << "inside the disc: (6 - 8) / 8";
    EXPECT_NEAR(albini_spot_stamp(6.0_rt, 5.5_rt, true, 10.0_rt, true), -5.0 / 5.5, tol);

    // 40 front cells on 10 m cells launch one brand each; with a radius of
    // 0.5 m a landing more than 0.5 m from its cell centre used to stamp
    // nothing. Every spot fire now burns its landing cell.
    for (bool normalized : {true, false}) {
        FireParams::SpottingParams sp = Front::rate_params(0.0_rt);
        sp.P_base = 1.0; sp.P_catch = 1.0; sp.spot_radius = 0.5;
        Front f(40, 20, [] (Real x, Real) { return x - 130.3_rt; });
        const Long before = burned_cells(f.phi);
        const AlbiniSpotCounts c = f.pass(sp, 1, 0.0_rt, normalized);
        ASSERT_EQ(c.accepted, 40);
        // the 40 brands fall in 40 different cells (one per row, no drift across the wind)
        EXPECT_EQ(burned_cells(f.phi) - before, 40) << "normalized = " << normalized;
        EXPECT_NEAR(f.phi.min(0), normalized ? -1.0 : -5.0, 5.0 * tol);
    }
    // a radius that reaches the centre from anywhere in the cell (above half
    // the diagonal, 7.07 m) stamps the same cells as before
    {
        FireParams::SpottingParams sp = Front::rate_params(0.0_rt);
        sp.P_base = 1.0; sp.P_catch = 1.0; sp.spot_radius = 7.5;
        Front f(40, 20, [] (Real x, Real) { return x - 130.3_rt; });
        const Long before = burned_cells(f.phi);
        f.pass(sp, 1, 0.0_rt, false);
        EXPECT_GE(burned_cells(f.phi) - before, 40);
        EXPECT_GE(f.phi.min(0), -7.5_rt);
    }
}

TEST(SpotLaunch, TheCountsOfAPassAddUp)
{
    // 40 front cells, every one launches; half are caught on average
    FireParams::SpottingParams sp = Front::rate_params(0.0_rt);
    sp.P_base = 1.0; sp.P_catch = 0.5;
    Front f(40, 20, [] (Real x, Real) { return x - 130.3_rt; });
    const AlbiniSpotCounts c = f.pass(sp, 1, 0.0_rt);
    EXPECT_EQ(c.launch_cells, 40);
    EXPECT_EQ(c.launched, 40);
    EXPECT_EQ(c.lost, 0);
    EXPECT_GT(c.not_caught, 5);
    EXPECT_GT(c.accepted, 5);
    EXPECT_EQ(c.lost + c.not_caught + c.rejected + c.accepted, c.launched);
    EXPECT_EQ(c.front_length, 0.0_rt) << "no rate, no length";

    // a wind out of the domain: every brand is lost
    Front g(40, 20, [] (Real x, Real) { return x - 130.3_rt; });
    g.wind.setVal(-30.0_rt, 0, 1);
    sp.P_catch = 1.0;
    const AlbiniSpotCounts d = g.pass(sp, 1, 0.0_rt);
    EXPECT_EQ(d.launched, 40);
    EXPECT_EQ(d.lost, 40);
    EXPECT_EQ(d.accepted, 0);

    // FM1's 200 m cap (uniform fuel 1 here through the fuel id) is counted:
    // 6500 kW/m lofts to 55 m and the brand drifts about 300 m, inside the domain
    Front k(40, 20, [] (Real x, Real) { return x - 30.3_rt; });
    k.intensity.setVal(6500.0_rt);
    AlbiniSpotCounts e;
    compute_albini_spotting(k.phi, k.data, k.wind, k.intensity, k.geom, sp, 1,
                            nullptr, nullptr, 0.5_rt, nullptr, "13", 1, Z_REF, Z0,
                            false, nullptr, nullptr, nullptr, true, nullptr, nullptr,
                            nullptr, nullptr, nullptr, 0.0_rt, &e);
    EXPECT_EQ(e.launched, 40);
    EXPECT_EQ(e.capped, 40) << "2 m/s from a 55 m loft drifts past 200 m";
    EXPECT_EQ(e.accepted, 40);
}

TEST(SpotLaunch, TheLandingFiltersRejectMaskedAndConsumedCells)
{
    // 40 brands, all caught, land 200 m downwind (the FM1 cap, as above).
    //  - on a non-burnable mask every landing is rejected, counted in
    //    ember_landings, and no cell burns;
    //  - on fuel burned down to 2 % of its load (reentry_fuel_thresh is 5 %)
    //    every landing is rejected;
    //  - on full fuel every landing is accepted.
    FireParams::SpottingParams sp = Front::rate_params(0.0_rt);
    sp.P_base = 1.0; sp.P_catch = 1.0;
    auto run = [&] (Real mask, Real load, AlbiniSpotCounts& c, Real& embers, Long& burned_more) {
        Front k(40, 20, [] (Real x, Real) { return x - 30.3_rt; });
        k.intensity.setVal(6500.0_rt);
        MultiFab msk(k.ba, k.dm, 1, 0), fuel(k.ba, k.dm, 1, 0), emb(k.ba, k.dm, 1, 0);
        msk.setVal(mask); fuel.setVal(load); emb.setVal(0.0_rt);
        const Long before = burned_cells(k.phi);
        compute_albini_spotting(k.phi, k.data, k.wind, k.intensity, k.geom, sp, 1,
                                &fuel, nullptr, 0.5_rt, nullptr, "13", 1, Z_REF, Z0,
                                false, nullptr, &msk, &emb, true, nullptr, nullptr,
                                nullptr, nullptr, nullptr, 0.0_rt, &c);
        embers = emb.sum(0);
        burned_more = burned_cells(k.phi) - before;
    };
    AlbiniSpotCounts c; Real embers = 0.0_rt; Long more = 0;

    run(1.0_rt, 0.5_rt, c, embers, more);
    EXPECT_EQ(c.launched, 40);
    EXPECT_EQ(c.rejected, 40) << "non-burnable landing cells";
    EXPECT_EQ(c.accepted, 0);
    EXPECT_EQ(embers, 40.0_rt) << "each dropped brand is counted where it landed";
    EXPECT_EQ(more, 0) << "a masked cell is not stamped";

    run(0.0_rt, 0.01_rt, c, embers, more);
    EXPECT_EQ(c.rejected, 40) << "2 % of the load is below reentry_fuel_thresh";
    EXPECT_EQ(c.accepted, 0);
    EXPECT_EQ(embers, 0.0_rt);
    EXPECT_EQ(more, 0);

    run(0.0_rt, 0.5_rt, c, embers, more);
    EXPECT_EQ(c.rejected, 0);
    EXPECT_EQ(c.accepted, 40);
    EXPECT_GT(more, 0);
}
