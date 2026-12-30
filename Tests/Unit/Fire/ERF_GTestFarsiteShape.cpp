#include <gtest/gtest.h>
#include <AMReX_REAL.H>
#include <AMReX_Box.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <cmath>
#include <string>

#include "ERF_FarsiteEllipse.H"

/**
 * @file ERF_GTestFarsiteShape.cpp
 * @brief The spread shape of the FARSITE front-cell update: with
 *        erf.fire.farsite.shape = ellipse (the default) a cell spreads with the
 *        Richards (1990) / Alexander (1985) Huygens ellipse of its wind, so a
 *        point source burns the first upwind cell at h HB / R and the first
 *        cell across the wind at h LB sqrt(HB) / R, with HB = (LB + sqrt(LB^2 -
 *        1))^2; the rectangle kept as shape = rectangle burns them at 5 h / R
 *        and 2 LB h / (1.2 R). The ellipse is the disc at zero wind, so a
 *        vanishing wind leaves the arrival times unchanged, where the
 *        rectangle's fixed head-to-back ratio of 5 made them jump.
 */

using namespace amrex;

namespace {

const Real tol_t = (sizeof(Real) == 8) ? 1.0e-9 : 1.0e-3;

/// Anderson (1983) as fitted in FARSITE (Finney 1998, RMRS-RP-4, eq. 13), U the
/// midflame wind in m/s. The arrival checks below are exact, so this is the code's
/// own form; until November 2026 both this helper and the code fed it mi/h. The
/// BehavePlus mi/h form pins the unit separately (LevelSetEllipse test).
double anderson_lb (double U_mps)
{
    return std::max(1.0, std::min(8.0, 0.936 * std::exp(0.2566 * U_mps) + 0.461 * std::exp(-0.1548 * U_mps) - 0.397));
}

double hb_of (double LB) { const double s = std::sqrt(LB * LB - 1.0); return (LB + s) * (LB + s); }

Real arrival_at (const MultiFab& at, int i, int j)
{
    for (MFIter mfi(at); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(IntVect(i, j, 0))) { return at.const_array(mfi)(i, j, 0); }
    }
    return -2.0_rt;
}

/// 21x21 cells of 10 m, one burned cell at the centre, R = 0.1 m/s, wind U along +x, n steps of 10 s
MultiFab point_source (Real U, const FarsiteParams& fp, int nsteps)
{
    Box domain(IntVect(0, 0, 0), IntVect(20, 20, 0));
    BoxArray ba(domain);
    DistributionMapping dm(ba);
    Geometry geom(domain, RealBox(0.0, 0.0, 0.0, 210.0, 210.0, 1.0), CoordSys::cartesian, {false, false, false});
    MultiFab phi(ba, dm, 1, 1), work(ba, dm, 2, 0), disp(ba, dm, 4, 0), at(ba, dm, 1, 0);
    MultiFab vel(ba, dm, 2, 0), ros(ba, dm, 1, 0);
    phi.setVal(1.0_rt); work.setVal(0.0_rt); disp.setVal(0.0_rt); disp.setVal(-1.0_rt, 3, 1); at.setVal(-1.0_rt);
    vel.setVal(U, 0, 1); vel.setVal(0.0_rt, 1, 1); ros.setVal(0.1_rt);
    for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
        phi.array(mfi)(10, 10, 0) = -1.0_rt;
        at.array(mfi)(10, 10, 0)  = 0.0_rt;
    }
    for (int n = 0; n < nsteps; ++n) {
        advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, 10.0_rt, n * 10.0_rt, fp);
    }
    return at;
}

} // namespace

TEST(FarsiteShape, EllipseRatesFromTheLengthToWidthRatio)
{
    const Real R = 0.2_rt;
    for (double LB : {1.0, 1.5, 3.0, 8.0}) {
        const SpreadEllipse e = spread_ellipse_from_lw(R, Real(LB));
        const double HB = hb_of(LB);
        EXPECT_NEAR(e.b + e.c, R, 1.0e3 * tol_t) << "head rate, LB " << LB;
        EXPECT_NEAR(e.b - e.c, R / HB, 1.0e3 * tol_t) << "back rate, LB " << LB;
        EXPECT_NEAR(e.a, e.b / LB, 1.0e3 * tol_t) << "flank semi-axis, LB " << LB;
        EXPECT_NEAR(e.HB, HB, 1.0e3 * tol_t * HB) << "LB " << LB;
    }
    const SpreadEllipse disc = spread_ellipse_from_lw(R, 1.0_rt);
    EXPECT_NEAR(disc.a, R, tol_t);
    EXPECT_NEAR(disc.c, 0.0, tol_t);
    EXPECT_NEAR(ellipse_normal_speed(disc, 0.3_rt, std::sqrt(0.91_rt)), R, 1.0e3 * tol_t);
}

TEST(FarsiteShape, GaugeIsTheEllipseTravelTime)
{
    const double LB = 2.0, HB = hb_of(LB);
    const SpreadEllipse e = spread_ellipse_from_lw(1.0_rt, Real(LB));
    farsite_front::Shape s;
    s.wx = 1.0_rt; s.wy = 0.0_rt; s.a = e.a; s.b = e.b; s.c = e.c; s.sx = 0.0_rt; s.sy = 0.0_rt;
    s.isotropic = false; s.ellipse = true;
    EXPECT_NEAR(farsite_front::gauge( 7.0_rt, 0.0_rt, s), 7.0, 1.0e3 * tol_t) << "straight ahead at the head rate";
    EXPECT_NEAR(farsite_front::gauge(-7.0_rt, 0.0_rt, s), 7.0 * HB, 1.0e3 * tol_t) << "straight behind at R / HB";
    EXPECT_NEAR(farsite_front::gauge(0.0_rt, 7.0_rt, s), 7.0 * LB * std::sqrt(HB), 1.0e3 * tol_t) << "across the wind";
    // a point on the ellipse grown for time t: (c + b cos th, a sin th) t
    const double t = 3.0, th = 1.0;
    const Real px = Real(t * (e.c + e.b * std::cos(th))), py = Real(t * e.a * std::sin(th));
    EXPECT_NEAR(farsite_front::gauge(px, py, s), t, 1.0e3 * tol_t);
    EXPECT_NEAR(farsite_front::gauge(px, -py, s), t, 1.0e3 * tol_t);
    // a slope lengthens the travel by the ground distance
    s.sx = 0.75_rt;
    EXPECT_NEAR(farsite_front::gauge(7.0_rt, 0.0_rt, s), 7.0 * 1.25, 1.0e3 * tol_t);
}

TEST(FarsiteShape, HeadBackAndFlankFromAPointSource)
{
    const Real U = 0.5_rt, R = 0.1_rt, h = 10.0_rt;
    const double LB = anderson_lb(U), HB = hb_of(LB);
    FarsiteParams fp;
    ASSERT_EQ(fp.shape, farsite_shape::ellipse) << "the ellipse is the default";
    const MultiFab at = point_source(U, fp, 50);
    for (int m = 1; m <= 5; ++m) {
        EXPECT_NEAR(arrival_at(at, 10 + m, 10), m * h / R, m * 100.0 * tol_t) << "head cell " << m;
    }
    EXPECT_NEAR(arrival_at(at, 9, 10),  h * HB / R, 0.5) << "backing cell at h HB / R";
    EXPECT_NEAR(arrival_at(at, 10, 11), h * LB * std::sqrt(HB) / R, 0.5) << "flank cell +y";
    EXPECT_NEAR(arrival_at(at, 10, 9),  h * LB * std::sqrt(HB) / R, 0.5) << "flank cell -y";
    // the rectangle of the same wind: back at h / (0.2 R), flank at 2 LB h / (1.2 R)
    fp.shape = farsite_shape::rectangle;
    const MultiFab rect = point_source(U, fp, 60);
    EXPECT_NEAR(arrival_at(rect, 9, 10),  h / (0.2_rt * R), 0.5);
    EXPECT_NEAR(arrival_at(rect, 10, 11), 2.0 * LB * h / (1.2 * R), 0.5);
    EXPECT_NEAR(arrival_at(rect, 11, 10), h / R, 100.0 * tol_t);
}

/**
 * From a single burning cell under wind every cell within the nine-cell source
 * stencil is reached by the direct Huygens path, so its arrival time is the
 * point-source value gauge(x, y) / R exactly (a chain through another cell
 * can only be later, by the triangle inequality of the convex gauge); the
 * quadrant update alone lagged the flank by a factor of three at L/W = 2.1.
 * 41 x 41 cells of 10 m, R = 0.1 m/s, a 1.5 m/s wind (L/W = 1.34; 2.09 until
 * November 2026, when the ratio was fed mi/h), 1200 s: the head reaches 12
 * cells, the flank 5 rows.
 */
void point_source_arrivals_are_exact (bool stamp_by_update, Real angle_deg = 0.0_rt, Real U = 1.5_rt, int min_checked = 40)
{
    const Real R = 0.1_rt, h = 10.0_rt;
    const Real cw = std::cos(angle_deg * 3.14159265358979323846_rt / 180.0_rt);
    const Real sw = std::sin(angle_deg * 3.14159265358979323846_rt / 180.0_rt);
    Box domain(IntVect(0, 0, 0), IntVect(40, 40, 0));
    BoxArray ba(domain);
    ba.maxSize(IntVect(14, 14, 1));   // nine boxes: the sources cross box edges
    DistributionMapping dm(ba);
    Geometry geom(domain, RealBox(0.0, 0.0, 0.0, 410.0, 410.0, 1.0), CoordSys::cartesian, {false, false, false});
    MultiFab phi(ba, dm, 1, 1), work(ba, dm, 2, 0), disp(ba, dm, 4, 0), at(ba, dm, 1, 0);
    MultiFab vel(ba, dm, 2, 0), ros(ba, dm, 1, 0);
    phi.setVal(1.0_rt); work.setVal(0.0_rt); disp.setVal(0.0_rt); disp.setVal(-1.0_rt, 3, 1); at.setVal(-1.0_rt);
    vel.setVal(U * cw, 0, 1); vel.setVal(U * sw, 1, 1); ros.setVal(R);
    for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(IntVect(20, 20, 0))) {
            phi.array(mfi)(20, 20, 0) = -1.0_rt;
            // a spot landing or a scheduled ignition leaves phi < 0 without an
            // arrival time; the update dates it t0 and takes the clock there
            if (!stamp_by_update) { at.array(mfi)(20, 20, 0) = 0.0_rt; }
        }
    }
    FarsiteParams fp;
    for (int n = 0; n < 120; ++n) {
        advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, 10.0_rt, n * 10.0_rt, fp);
    }
    // the shape of the test's own wind, as the update builds it
    const double LB = anderson_lb(U);
    const SpreadEllipse e = spread_ellipse_from_lw(1.0_rt, Real(LB));
    farsite_front::Shape s;
    s.wx = cw; s.wy = sw; s.a = e.a; s.b = e.b; s.c = e.c; s.sx = 0.0_rt; s.sy = 0.0_rt;
    s.isotropic = false; s.ellipse = true;

    BoxArray one(domain);
    MultiFab all(one, DistributionMapping(one), 1, 0);
    all.ParallelCopy(at, 0, 0, 1);
    int n_checked = 0, n_flank = 0;
    Real err = 0.0_rt;
    for (MFIter mfi(all); mfi.isValid(); ++mfi) {
        auto a = all.const_array(mfi);
        for (int j = 0; j <= 40; ++j) {
            for (int i = 0; i <= 40; ++i) {
                const int di = i - 20, dj = j - 20;
                if (a(i, j, 0) < 0.0_rt) { continue; }
                if (std::abs(dj) == 3) { ++n_flank; }
                if (std::abs(di) > 9 || std::abs(dj) > 9) { continue; }
                const Real T_exact = farsite_front::gauge(di * h, dj * h, s) / R;
                err = amrex::max(err, std::abs(a(i, j, 0) - T_exact) / amrex::max(T_exact, 1.0_rt));
                ++n_checked;
            }
        }
    }
    EXPECT_GT(n_checked, min_checked);
    EXPECT_LT(err, 1.0e-6) << "every burned cell within the stencil carries its point-source arrival";
    if (angle_deg == 0.0_rt && U == 1.5_rt) {
        // the flank: the third row across the wind is reached (semi-minor rate
        // a = 0.446 R puts it at 673 s; a = 0.255 R and 1180 s with the ratio of a
        // mi/h wind until November 2026; the across-wind rate alone would need 4200 s)
        EXPECT_GE(n_flank, 1) << "the ellipse's flank grows at its semi-minor rate";
        EXPECT_NEAR(e.a, 0.446, 0.01);
    }
}

TEST(FarsiteShape, PointSourceArrivalsAreExactWithinTheStencil) { point_source_arrivals_are_exact(false); }

/// The same from a cell the update itself dates (phi < 0, no arrival time):
/// its clock at burn is the clock at t0, so the direct paths from it are exact
TEST(FarsiteShape, ACellTheUpdateDatesIsAnExactSource) { point_source_arrivals_are_exact(true); }

/// A wind at 45 degrees to the grid, 3 m/s (L/W = 1.91; 5.0 with the mi/h ratio
/// used until November 2026): the ellipse reaches the
/// diagonal cell (21, 21) at 141 s (the head rate along the diagonal), before
/// any face neighbour of it burns, so a candidate test on the face neighbours
/// alone burned nothing for 1200 s; the direct sources must be tried on every
/// cell with a burned cell in its stencil
TEST(FarsiteShape, AnObliqueWindReachesTheDiagonalCellsFirst)
{
    // more than 20 cells burn in 1200 s; the defect burned none
    point_source_arrivals_are_exact(false, 45.0_rt, 3.0_rt, 20);
}

/**
 * A cell another writer dates (a spot landing stamps the arrival time itself, a
 * scheduled polygon dates its interior) carries no clock at burn: the update
 * must take it from the cell's own clock at that time, so that the direct
 * paths from it start at its arrival. Until 2026-10 the stamp loop skipped
 * every dated cell and the clock at burn stayed at its initial value, which
 * credited the whole run's R t to the spot's neighbours: a brand landing at
 * 1000 s burned its nine-cell stencil at once. 41 x 41 cells of 10 m, a
 * point source at the centre from t = 0; at 1000 s a second cell far from
 * the first fire is set burned and dated 1000 s with the clock at burn left
 * at the -1 sentinel; its stencil must arrive at 1000 s + gauge / R.
 */
TEST(FarsiteShape, ACellDatedByAnotherWriterSpreadsFromItsOwnTime)
{
    const Real U = 1.5_rt, R = 0.1_rt, h = 10.0_rt, t_spot = 1000.0_rt;
    Box domain(IntVect(0, 0, 0), IntVect(40, 40, 0));
    BoxArray ba(domain);
    ba.maxSize(IntVect(14, 14, 1));
    DistributionMapping dm(ba);
    Geometry geom(domain, RealBox(0.0, 0.0, 0.0, 410.0, 410.0, 1.0), CoordSys::cartesian, {false, false, false});
    MultiFab phi(ba, dm, 1, 1), work(ba, dm, 2, 0), disp(ba, dm, 4, 0), at(ba, dm, 1, 0);
    MultiFab vel(ba, dm, 2, 0), ros(ba, dm, 1, 0);
    phi.setVal(1.0_rt); work.setVal(0.0_rt); disp.setVal(0.0_rt); at.setVal(-1.0_rt);
    disp.setVal(-1.0_rt, 3, 1);   // the clock at burn: unset until the update stamps it, as FireLayer allocates it
    vel.setVal(U, 0, 1); vel.setVal(0.0_rt, 1, 1); ros.setVal(R);
    for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(IntVect(20, 20, 0))) { phi.array(mfi)(20, 20, 0) = -1.0_rt; at.array(mfi)(20, 20, 0) = 0.0_rt; }
    }
    FarsiteParams fp;
    int n = 0;
    for (; n < 100; ++n) { advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, 10.0_rt, n * 10.0_rt, fp); }
    // the second cell: 15 cells upwind and 15 across of the first, which the
    // first fire (10 cells downwind, 3 rows across by now) never reaches
    const int is = 5, js = 35;
    for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(IntVect(is, js, 0))) { phi.array(mfi)(is, js, 0) = -1.0_rt; at.array(mfi)(is, js, 0) = t_spot; }
    }
    for (; n < 200; ++n) { advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, 10.0_rt, n * 10.0_rt, fp); }
    const double LB = anderson_lb(U);
    const SpreadEllipse e = spread_ellipse_from_lw(1.0_rt, Real(LB));
    farsite_front::Shape s;
    s.wx = 1.0_rt; s.wy = 0.0_rt; s.a = e.a; s.b = e.b; s.c = e.c; s.sx = 0.0_rt; s.sy = 0.0_rt;
    s.isotropic = false; s.ellipse = true;
    BoxArray one(domain);
    MultiFab all(one, DistributionMapping(one), 1, 0);
    all.ParallelCopy(at, 0, 0, 1);
    int n_checked = 0;
    Real err = 0.0_rt;
    for (MFIter mfi(all); mfi.isValid(); ++mfi) {
        auto a = all.const_array(mfi);
        for (int dj = -5; dj <= 5; ++dj) {
            for (int di = -5; di <= 9; ++di) {
                const int i = is + di, j = js + dj;
                if (i < 0 || j > 40 || (di == 0 && dj == 0) || a(i, j, 0) < 0.0_rt) { continue; }
                const Real T_exact = t_spot + farsite_front::gauge(di * h, dj * h, s) / R;
                err = amrex::max(err, std::abs(a(i, j, 0) - T_exact) / T_exact);
                ++n_checked;
            }
        }
    }
    EXPECT_GT(n_checked, 20);
    EXPECT_LT(err, 1.0e-6) << "the stencil of a cell dated by its writer arrives at its time plus the point-source travel time";
    // the defect's signature: the cell three downwind arrived at 1000 or 1010 s
    EXPECT_GT(arrival_at(at, is + 3, js), t_spot + 0.5_rt * farsite_front::gauge(3 * h, 0.0_rt, s) / R);
}

/**
 * A fuel boundary across the wind: slow fuel (R = 0.25 m/s) up to x = 300 m,
 * fast fuel (0.5 m/s) beyond. The head row's cells in the fast fuel burn at
 * T_boundary + k h / R_fast, the planar-front rate, and no earlier: a direct
 * source in the slow fuel may not lend the fast cell its own clock (which
 * would credit the slow fuel's history at the fast rate and burn the ninth
 * cell 100 s early).
 */
TEST(FarsiteShape, AFuelBoundaryDoesNotLendTheSlowFuelsClock)
{
    const int nx = 60, ny = 5;
    const Real h = 10.0_rt, U = 1.0_rt, R_slow = 0.25_rt, R_fast = 0.5_rt;
    Box domain(IntVect(0, 0, 0), IntVect(nx - 1, ny - 1, 0));
    BoxArray ba(domain);
    ba.maxSize(IntVect(20, ny, 1));
    DistributionMapping dm(ba);
    Geometry geom(domain, RealBox(0.0, 0.0, 0.0, nx * h, ny * h, 1.0), CoordSys::cartesian, {false, false, false});
    MultiFab phi(ba, dm, 1, 1), work(ba, dm, 2, 0), disp(ba, dm, 4, 0), at(ba, dm, 1, 0);
    MultiFab vel(ba, dm, 2, 0), ros(ba, dm, 1, 0);
    phi.setVal(1.0_rt); work.setVal(0.0_rt); disp.setVal(0.0_rt); at.setVal(-1.0_rt);
    vel.setVal(U, 0, 1); vel.setVal(0.0_rt, 1, 1);
    for (MFIter mfi(ros); mfi.isValid(); ++mfi) {
        auto r = ros.array(mfi);
        auto p = phi.array(mfi);
        auto a = at.array(mfi);
        const Box& bx = mfi.validbox();
        for (int j = bx.smallEnd()[1]; j <= bx.bigEnd()[1]; ++j)
            for (int i = bx.smallEnd()[0]; i <= bx.bigEnd()[0]; ++i) {
                r(i, j, 0) = (i < 30) ? R_slow : R_fast;
                if (i <= 2) { p(i, j, 0) = -1.0_rt; a(i, j, 0) = 0.0_rt; }   // a line ignition
            }
    }
    FarsiteParams fp;
    for (int n = 0; n < 160; ++n) {
        advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, 10.0_rt, n * 10.0_rt, fp);
    }
    const Real T30 = arrival_at(at, 30, 2);
    ASSERT_GT(T30, 1000.0_rt) << "the boundary cell burns at about (27.5 cells) 10 m / 0.25 m/s";
    for (int k = 1; k <= 12; ++k) {
        const Real T = arrival_at(at, 30 + k, 2);
        ASSERT_GE(T, 0.0_rt) << "cell " << 30 + k << " burned";
        EXPECT_NEAR(T, T30 + k * h / R_fast, 1.0e3 * tol_t) << "fast cell " << k << " runs at the fast fuel's rate from the boundary";
    }
}

/**
 * A strip with no rate of its own across a line fire's path, not in the
 * non-burnable mask (fuel above its moisture of extinction): the front stops
 * at it with every shape, as the level set's does. Until December 2026 the
 * quadrant paths entered such a cell at the burned neighbour's rate and the
 * fire went on behind it. The strip then dries at 1400 s and its cells burn
 * one cell-crossing time later, h / R = 40 s, not at once from the time the
 * front has waited, and the cell behind it one more crossing time later.
 * With the ellipse that needs the path bound of the direct sources: the
 * distance clocks of the cells behind the strip ran while it was wet, and
 * without the bound they burned in the substep the strip dried (1400 s).
 */
TEST(FarsiteShape, AZeroRateStripStopsTheFrontUntilItsRateRises)
{
    const int nx = 60, ny = 5, strip = 30;
    const Real h = 10.0_rt, R = 0.25_rt, t_dry = 1400.0_rt;
    for (int shape : {farsite_shape::ellipse, farsite_shape::rectangle}) {
        for (Real U : {0.0_rt, 1.0_rt}) {
            Box domain(IntVect(0, 0, 0), IntVect(nx - 1, ny - 1, 0));
            BoxArray ba(domain);
            ba.maxSize(IntVect(20, ny, 1));
            DistributionMapping dm(ba);
            Geometry geom(domain, RealBox(0.0, 0.0, 0.0, nx * h, ny * h, 1.0), CoordSys::cartesian, {false, false, false});
            MultiFab phi(ba, dm, 1, 1), work(ba, dm, 2, 0), disp(ba, dm, 4, 0), at(ba, dm, 1, 0);
            MultiFab vel(ba, dm, 2, 0), ros(ba, dm, 1, 0);
            phi.setVal(1.0_rt); work.setVal(0.0_rt); disp.setVal(0.0_rt); disp.setVal(-1.0_rt, 3, 1); at.setVal(-1.0_rt);
            vel.setVal(U, 0, 1); vel.setVal(0.0_rt, 1, 1);
            auto set_rate = [&] (Real r_strip) {
                for (MFIter mfi(ros); mfi.isValid(); ++mfi) {
                    auto r = ros.array(mfi);
                    const Box& bx = mfi.validbox();
                    for (int j = bx.smallEnd()[1]; j <= bx.bigEnd()[1]; ++j)
                        for (int i = bx.smallEnd()[0]; i <= bx.bigEnd()[0]; ++i) { r(i, j, 0) = (i == strip) ? r_strip : R; }
                }
            };
            for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
                auto p = phi.array(mfi);
                auto a = at.array(mfi);
                const Box& bx = mfi.validbox();
                for (int j = bx.smallEnd()[1]; j <= bx.bigEnd()[1]; ++j)
                    for (int i = bx.smallEnd()[0]; i <= bx.bigEnd()[0]; ++i) {
                        if (i >= 20 && i <= 22) { p(i, j, 0) = -1.0_rt; a(i, j, 0) = 0.0_rt; }   // a line ignition
                    }
            }
            FarsiteParams fp;
            fp.shape = shape;
            set_rate(0.0_rt);
            int n = 0;
            for (; n < 140; ++n) { advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, 10.0_rt, n * 10.0_rt, fp); }
            const std::string what = "shape " + std::to_string(shape) + ", wind " + std::to_string(U);
            ASSERT_GE(arrival_at(at, strip - 1, 2), 0.0_rt) << what << ": the front reaches the strip";
            ASSERT_LT(arrival_at(at, strip - 1, 2), 1000.0_rt) << what;
            for (int j = 0; j < ny; ++j) {
                EXPECT_LT(arrival_at(at, strip, j), 0.0_rt) << what << ": the zero-rate cell (" << strip << ", " << j << ") does not burn";
                EXPECT_LT(arrival_at(at, strip + 1, j), 0.0_rt) << what << ": nothing burns behind the strip";
            }
            if (U > 0.0_rt) { continue; }   // the crossing time below is the calm, grid-aligned one
            set_rate(R);
            for (; n < 160; ++n) { advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, 10.0_rt, n * 10.0_rt, fp); }
            EXPECT_NEAR(arrival_at(at, strip, 2), t_dry + h / R, 10.0) << what << ": the dried cell burns one crossing time after it dries";
            EXPECT_NEAR(arrival_at(at, strip + 1, 2), t_dry + 2.0 * h / R, 10.0) << what << ": and the next cell one more";
        }
    }
}

/**
 * A one-cell fire line across the wind four cells downwind of a point source:
 * the line's cells never burn, so nothing beyond it may burn either. The
 * direct Huygens sources know nothing of what lies between source and
 * target, and with every cell within nine cells of a burned cell a
 * candidate (2026-10) the fire jumped the line until the straight path was
 * checked for non-burnable and zero-rate cells (FireSuppression's farsite
 * decks burned 249 m past a line held at 200 m).
 */
TEST(FarsiteShape, AFireLineBlocksTheDirectSources)
{
    const Real U = 1.5_rt, R = 0.1_rt;
    Box domain(IntVect(0, 0, 0), IntVect(40, 40, 0));
    BoxArray ba(domain);
    ba.maxSize(IntVect(14, 14, 1));
    DistributionMapping dm(ba);
    Geometry geom(domain, RealBox(0.0, 0.0, 0.0, 410.0, 410.0, 1.0), CoordSys::cartesian, {false, false, false});
    MultiFab phi(ba, dm, 1, 1), work(ba, dm, 2, 0), disp(ba, dm, 4, 0), at(ba, dm, 1, 0), msk(ba, dm, 1, 0);
    MultiFab vel(ba, dm, 2, 0), ros(ba, dm, 1, 0);
    phi.setVal(1.0_rt); work.setVal(0.0_rt); disp.setVal(0.0_rt); disp.setVal(-1.0_rt, 3, 1); at.setVal(-1.0_rt); msk.setVal(0.0_rt);
    vel.setVal(U, 0, 1); vel.setVal(0.0_rt, 1, 1); ros.setVal(R);
    for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(IntVect(20, 20, 0))) { phi.array(mfi)(20, 20, 0) = -1.0_rt; at.array(mfi)(20, 20, 0) = 0.0_rt; }
        const Box& bx = mfi.validbox();
        auto m = msk.array(mfi);
        for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) { if (bx.contains(IntVect(24, j, 0))) { m(24, j, 0) = 1.0_rt; } }
    }
    FarsiteParams fp;
    for (int n = 0; n < 120; ++n) { advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, 10.0_rt, n * 10.0_rt, fp, nullptr, &msk); }
    BoxArray one(domain);
    MultiFab all(one, DistributionMapping(one), 1, 0);
    all.ParallelCopy(at, 0, 0, 1);
    int beyond = 0, before = 0;
    for (MFIter mfi(all); mfi.isValid(); ++mfi) {
        auto a = all.const_array(mfi);
        for (int j = 0; j <= 40; ++j) { for (int i = 0; i <= 40; ++i) { if (a(i, j, 0) >= 0.0_rt) { if (i >= 24) { ++beyond; } else { ++before; } } } }
    }
    EXPECT_GT(before, 10) << "the fire runs up to the line";
    EXPECT_GE(arrival_at(all, 23, 20), 0.0_rt) << "the cell before the line burns";
    EXPECT_EQ(beyond, 0) << "no cell on or beyond the line burns";
}

/**
 * The same fire in the same graded fuel, lit at the start of the run and lit
 * six hours into it, must burn the same cells at the same times after its
 * ignition. Every cell accumulated its own R dt from the start of the run, so
 * a cell slower than a direct source fell behind it by (R_S - R) times the
 * run time before the source burned, and after six hours the direct sources
 * no longer reached the slower fuel: the flank there fell back to the
 * quadrant paths. A cell with no burned cell within the source stencil has
 * no clock; it takes the largest clock of the burned cells in its stencil
 * when the fire comes that near.
 *
 * The third run adds one cell at five times the largest rate in a corner the fire
 * never comes near. It must change nothing: the first form of the fix gave
 * the far cells a common clock that advanced at the largest rate on the
 * grid, so a fast cell anywhere put every cell entering the stencil ahead
 * of its sources.
 */
TEST(FarsiteShape, TheRunTimeBeforeIgnitionDoesNotChangeTheFire)
{
    const int n = 40;
    const Real h = 30.0_rt, dt = 10.0_rt;
    int cells[3] = {0, 0, 0};
    MultiFab keep[3];
    for (int run : {0, 1, 2}) {
        const int late = (run == 1) ? 1 : 0;
        const bool fast_corner = (run == 2);
        Box domain(IntVect(0, 0, 0), IntVect(n, n, 0));
        BoxArray ba(domain);
        ba.maxSize(IntVect(14, 14, 1));
        DistributionMapping dm(ba);
        Geometry geom(domain, RealBox(0.0, 0.0, 0.0, (n + 1) * h, (n + 1) * h, 1.0), CoordSys::cartesian, {false, false, false});
        MultiFab phi(ba, dm, 1, 1), work(ba, dm, 2, 0), disp(ba, dm, 4, 0), at(ba, dm, 1, 0);
        MultiFab vel(ba, dm, 2, 0), ros(ba, dm, 1, 0);
        phi.setVal(1.0_rt); work.setVal(0.0_rt); disp.setVal(0.0_rt); disp.setVal(-1.0_rt, 3, 1); at.setVal(-1.0_rt);
        vel.setVal(3.0_rt, 0, 1); vel.setVal(0.0_rt, 1, 1);
        for (MFIter mfi(ros); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            auto r = ros.array(mfi);
            for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
                // a rate that doubles over 20 cells across the wind
                const Real f = amrex::min(amrex::max((j - 10) / 20.0_rt, 0.0_rt), 1.0_rt);
                for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) { r(i, j, 0) = 0.15_rt * (1.0_rt + f); }
            }
            if (fast_corner && bx.contains(IntVect(0, 0, 0))) { r(0, 0, 0) = 1.5_rt; }   // 0.5 h / 1.5 = 10 s: the fire substep stays the step
        }
        FarsiteParams fp;
        int s = 0;
        const int n_wait = late ? 2160 : 0;
        for (; s < n_wait; ++s) { advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, dt, s * dt, fp); }
        const Real t_ign = s * dt;
        for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
            if (mfi.validbox().contains(IntVect(8, 20, 0))) { phi.array(mfi)(8, 20, 0) = -1.0_rt; at.array(mfi)(8, 20, 0) = t_ign; }
        }
        for (int m = 0; m < 250; ++m, ++s) { advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, dt, s * dt, fp); }
        BoxArray one(domain);
        keep[run].define(one, DistributionMapping(one), 1, 0);
        keep[run].ParallelCopy(at, 0, 0, 1);
        for (MFIter mfi(keep[run]); mfi.isValid(); ++mfi) {
            auto a = keep[run].array(mfi);
            for (int j = 0; j <= n; ++j) { for (int i = 0; i <= n; ++i) {
                if (a(i, j, 0) >= 0.0_rt) { ++cells[run]; a(i, j, 0) -= t_ign; }
            } }
        }
    }
    EXPECT_GT(cells[0], 150) << "the fire spreads";
    EXPECT_EQ(cells[1], cells[0]) << "the same cells burn when the fire is lit six hours into the run";
    EXPECT_EQ(cells[2], cells[0]) << "and when one cell far from the fire has five times the rate";
    for (int run : {1, 2}) {
        Real worst = 0.0_rt;
        for (MFIter mfi(keep[0]); mfi.isValid(); ++mfi) {
            auto a = keep[0].const_array(mfi);
            auto b = keep[run].const_array(mfi);
            for (int j = 0; j <= n; ++j) { for (int i = 0; i <= n; ++i) {
                if (a(i, j, 0) >= 0.0_rt && b(i, j, 0) >= 0.0_rt) { worst = amrex::max(worst, std::abs(a(i, j, 0) - b(i, j, 0))); }
            } }
        }
        // in single precision the late run's times, near 24000 s, resolve to about 0.002 s a step
        const Real tol_clock = (sizeof(Real) == 8) ? 0.01_rt : 0.5_rt;
        EXPECT_LT(worst, tol_clock) << "run " << run << ": at the same times after the ignition";
    }
}

// A three-cell strip of fast fuel (1 m/s) crosses slow fuel (0.2 m/s), with no wind.
// The fire is lit in the slow fuel 7.5 cells from the strip. Whatever path the fire
// takes to a slow cell, it crosses slow fuel over at least the distance from the
// ignition to the strip plus the distance from the strip to the cell, unless it goes
// straight through the slow fuel; and it cannot run along the strip faster than the
// fast rate. No cell may burn more than one cell of slow travel before that
// bound. With the far-cell clock of 2026-12 (a cell that enters the neighbourhood of
// the fire starts from the largest clock of the burned cells there) the slow cells
// beside the strip burned at the strip's rate.
TEST(FarsiteShape, SlowFuelBesideAFastStripBurnsAtItsOwnRate)
{
    const int n = 60;
    const Real h = 30.0_rt, dt = 10.0_rt;
    const Real r_slow = 0.2_rt, r_fast = 1.0_rt;
    const int j_lo = 30, j_hi = 32, i_ign = 10, j_ign = 22;
    Box domain(IntVect(0, 0, 0), IntVect(n, n, 0));
    BoxArray ba(domain);
    ba.maxSize(IntVect(21, 21, 1));
    DistributionMapping dm(ba);
    Geometry geom(domain, RealBox(0.0, 0.0, 0.0, (n + 1) * h, (n + 1) * h, 1.0), CoordSys::cartesian, {false, false, false});
    MultiFab phi(ba, dm, 1, 1), work(ba, dm, 2, 0), disp(ba, dm, 4, 0), at(ba, dm, 1, 0);
    MultiFab vel(ba, dm, 2, 0), ros(ba, dm, 1, 0);
    phi.setVal(1.0_rt); work.setVal(0.0_rt); disp.setVal(0.0_rt); disp.setVal(-1.0_rt, 3, 1); at.setVal(-1.0_rt);
    vel.setVal(0.0_rt);
    for (MFIter mfi(ros); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        auto r = ros.array(mfi);
        for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) { for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
            r(i, j, 0) = (j >= j_lo && j <= j_hi) ? r_fast : r_slow;
        } }
        if (bx.contains(IntVect(i_ign, j_ign, 0))) { phi.array(mfi)(i_ign, j_ign, 0) = -1.0_rt; at.array(mfi)(i_ign, j_ign, 0) = 0.0_rt; }
    }
    FarsiteParams fp;
    for (int s = 0; s < 200; ++s) { advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, dt, s * dt, fp); }
    const Real a_ign = (j_lo - j_ign) - 0.5_rt;   // cells of slow fuel from the ignition to the strip
    int burned_slow = 0, early = 0, strip_burned = 0;
    Real worst = 0.0_rt;
    for (MFIter mfi(at); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        auto a = at.const_array(mfi);
        for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) { for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
            if (a(i, j, 0) < 0.0_rt) { continue; }
            if (j >= j_lo && j <= j_hi) { ++strip_burned; continue; }
            ++burned_slow;
            const Real d = (j < j_lo) ? (j_lo - j) - 0.5_rt : (j - j_hi) - 0.5_rt;
            const Real direct = std::sqrt(Real((i - i_ign) * (i - i_ign) + (j - j_ign) * (j - j_ign))) * h / r_slow;
            // the fastest path by the strip leaves and enters it obliquely (Snell): the
            // along-strip distance at the fast rate plus the slow crossing at the
            // critical angle; it is never below the two simple bounds
            const Real snell = std::abs(i - i_ign) * h / r_fast
                             + (a_ign + d) * h * std::sqrt(1.0_rt / (r_slow * r_slow) - 1.0_rt / (r_fast * r_fast));
            const Real by_strip = amrex::max(snell, amrex::max((a_ign + d) * h / r_slow, std::abs(i - i_ign) * h / r_fast));
            // a cell on the far side cannot be reached straight through the slow fuel
            const Real bound = (j > j_hi) ? by_strip : amrex::min(direct, by_strip);
            const Real lead = bound - a(i, j, 0);
            worst = amrex::max(worst, lead);
            if (lead > h / r_slow) { ++early; }
        } }
    }
    EXPECT_GT(strip_burned, 60) << "the fire reaches the strip and runs along it";
    EXPECT_GT(burned_slow, 300) << "and burns the slow fuel on both sides";
    EXPECT_EQ(early, 0) << "slow cells that burned more than one cell of slow travel (150 s) before the bound; the largest lead is " << worst << " s";
}

// Two fires in uniform fuel with no wind, the second lit 1500 s after the first and
// 24 cells from it, far outside the first fire's neighbourhood. Every cell burns at
// the earlier of the two exact arrival times, distance over rate from each ignition,
// also where the two fronts meet and the cells take sources from both fires. (The
// clock the second ignition starts from does not show here: with it left at zero, or
// 3000 m too large, the times stay within the tolerance, since a source's distance
// is bounded by its own integral since it burned.)
TEST(FarsiteShape, ASecondFireLitFarFromTheFirstMeetsItOnTime)
{
    const int n = 60;
    const Real h = 30.0_rt, dt = 10.0_rt, rate = 0.3_rt;
    const int ia = 18, ib = 42, jc = 30, n_wait = 150;
    Box domain(IntVect(0, 0, 0), IntVect(n, n, 0));
    BoxArray ba(domain);
    ba.maxSize(IntVect(21, 21, 1));
    DistributionMapping dm(ba);
    Geometry geom(domain, RealBox(0.0, 0.0, 0.0, (n + 1) * h, (n + 1) * h, 1.0), CoordSys::cartesian, {false, false, false});
    MultiFab phi(ba, dm, 1, 1), work(ba, dm, 2, 0), disp(ba, dm, 4, 0), at(ba, dm, 1, 0);
    MultiFab vel(ba, dm, 2, 0), ros(ba, dm, 1, 0);
    phi.setVal(1.0_rt); work.setVal(0.0_rt); disp.setVal(0.0_rt); disp.setVal(-1.0_rt, 3, 1); at.setVal(-1.0_rt);
    vel.setVal(0.0_rt); ros.setVal(rate);
    FarsiteParams fp;
    int s = 0;
    for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(IntVect(ia, jc, 0))) { phi.array(mfi)(ia, jc, 0) = -1.0_rt; at.array(mfi)(ia, jc, 0) = 0.0_rt; }
    }
    for (; s < n_wait; ++s) { advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, dt, s * dt, fp); }
    const Real t_b = s * dt;
    int burned_b_site = 0;
    for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(IntVect(ib, jc, 0))) {
            if (at.const_array(mfi)(ib, jc, 0) >= 0.0_rt) { ++burned_b_site; }
            phi.array(mfi)(ib, jc, 0) = -1.0_rt; at.array(mfi)(ib, jc, 0) = t_b;
        }
    }
    ASSERT_EQ(burned_b_site, 0) << "the first fire has not reached the second ignition";
    for (int m = 0; m < 150; ++m, ++s) { advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, dt, s * dt, fp); }
    const Real t_end = s * dt;
    int burned = 0, from_b = 0, missing = 0;
    Real worst_early = 0.0_rt, worst_late = 0.0_rt;
    for (MFIter mfi(at); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        auto a = at.const_array(mfi);
        for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) { for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
            const Real ta = std::sqrt(Real((i - ia) * (i - ia) + (j - jc) * (j - jc))) * h / rate;
            const Real tb = t_b + std::sqrt(Real((i - ib) * (i - ib) + (j - jc) * (j - jc))) * h / rate;
            const Real exact = amrex::min(ta, tb);
            if (a(i, j, 0) < 0.0_rt) { if (exact < t_end - 1.5_rt * h / rate) { ++missing; } continue; }
            ++burned;
            if (tb < ta) { ++from_b; }
            worst_early = amrex::max(worst_early, exact - a(i, j, 0));
            worst_late  = amrex::max(worst_late,  a(i, j, 0) - exact);
        } }
    }
    EXPECT_GT(burned, 1500) << "both fires spread";
    EXPECT_GT(from_b, 300) << "and the second reaches its own cells first";
    EXPECT_EQ(missing, 0) << "no cell is left unburned more than 1.5 cells behind the exact front";
    EXPECT_LT(worst_early, 0.75_rt * h / rate) << "no cell burns more than 0.75 cell (75 s) early";
    EXPECT_LT(worst_late,  0.75_rt * h / rate) << "nor late";
}

// A fire grid on a refined level may cover part of the domain. The ghost cells of
// its boxes that lie inside the domain and outside the region get no exchange and
// no domain-face fill, so the update must not read what the allocator left there.
// Until 2026-12 the copy the update reads its neighbours from left them unset: with
// newly allocated memory filled with a positive number they read as burned cells,
// and the edge of the region lit at the first step.
TEST(FarsiteShape, GhostCellsOutsideAPartialRegionAreUnburned)
{
    const int n = 60;
    const Real h = 30.0_rt, dt = 10.0_rt;
    int cells[2] = {0, 0};
    int edge_cells[2] = {0, 0};
    MultiFab keep[2];
    const Box domain(IntVect(0, 0, 0), IntVect(n, n, 0));
    const Box region(IntVect(15, 15, 0), IntVect(44, 44, 0));
    const bool do_initval_was = FArrayBox::get_do_initval();
    const Real initval_was = FArrayBox::get_initval();
    const bool init_snan_was = amrex::InitSNaN();
    for (int run : {0, 1}) {
        // run 1: every newly allocated value is 5, which reads as a cell burned at 5 s.
        // A signalling-NaN fill (the test builds' default) takes precedence over the
        // value and hides the defect (NaN >= 0 is false), so it is off for this run.
        FArrayBox::set_do_initval(run == 1);
        if (run == 1) { FArrayBox::set_initval(5.0_rt); amrex::SetInitSNaN(false); }
        BoxArray ba(region);
        ba.maxSize(IntVect(15, 15, 1));
        DistributionMapping dm(ba);
        Geometry geom(domain, RealBox(0.0, 0.0, 0.0, (n + 1) * h, (n + 1) * h, 1.0), CoordSys::cartesian, {false, false, false});
        MultiFab phi(ba, dm, 1, 1), work(ba, dm, 2, 0), disp(ba, dm, 4, 0), at(ba, dm, 1, 0);
        MultiFab vel(ba, dm, 2, 0), ros(ba, dm, 1, 0);
        phi.setVal(1.0_rt); work.setVal(0.0_rt); disp.setVal(0.0_rt); disp.setVal(-1.0_rt, 3, 1); at.setVal(-1.0_rt);
        vel.setVal(3.0_rt, 0, 1); vel.setVal(0.0_rt, 1, 1); ros.setVal(0.15_rt);
        for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
            if (mfi.validbox().contains(IntVect(30, 30, 0))) { phi.array(mfi)(30, 30, 0) = -1.0_rt; at.array(mfi)(30, 30, 0) = 0.0_rt; }
        }
        FarsiteParams fp;
        for (int s = 0; s < 150; ++s) { advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, dt, s * dt, fp); }
        BoxArray one(region);
        keep[run].define(one, DistributionMapping(one), 1, 0);
        keep[run].ParallelCopy(at, 0, 0, 1);
        for (MFIter mfi(keep[run]); mfi.isValid(); ++mfi) {
            auto a = keep[run].const_array(mfi);
            for (int j = region.smallEnd(1); j <= region.bigEnd(1); ++j) { for (int i = region.smallEnd(0); i <= region.bigEnd(0); ++i) {
                if (a(i, j, 0) >= 0.0_rt) {
                    ++cells[run];
                    if (i == region.smallEnd(0) || i == region.bigEnd(0) || j == region.smallEnd(1) || j == region.bigEnd(1)) { ++edge_cells[run]; }
                }
            } }
        }
    }
    FArrayBox::set_do_initval(do_initval_was);
    FArrayBox::set_initval(initval_was);
    amrex::SetInitSNaN(init_snan_was);
    EXPECT_GT(cells[0], 20) << "the fire spreads";
    EXPECT_EQ(edge_cells[0], 0) << "and has not reached the edge of the region in 1500 s";
    EXPECT_EQ(edge_cells[1], 0) << "no cell at the edge of the region is lit from a ghost cell";
    EXPECT_EQ(cells[1], cells[0]) << "the same cells burn whatever the allocator leaves in new memory";
    Real worst = 0.0_rt;
    for (MFIter mfi(keep[0]); mfi.isValid(); ++mfi) {
        auto a = keep[0].const_array(mfi);
        auto b = keep[1].const_array(mfi);
        for (int j = region.smallEnd(1); j <= region.bigEnd(1); ++j) { for (int i = region.smallEnd(0); i <= region.bigEnd(0); ++i) {
            if (a(i, j, 0) >= 0.0_rt && b(i, j, 0) >= 0.0_rt) { worst = amrex::max(worst, std::abs(a(i, j, 0) - b(i, j, 0))); }
        } }
    }
    EXPECT_EQ(worst, 0.0_rt) << "at the same times";
}

/**
 * A fire line drawn obliquely to the grid: its cells touch at corners only.
 * The quadrant paths do not cross it (each needs a burned face neighbour),
 * but a direct source one diagonal cell away has no cell between it and the
 * target, so until December 2026 the ellipse burned every cell beyond such a
 * line. A diagonal hop is now closed when neither of the two cells that share
 * a face with both of its ends is open. Lines of slope 1 and 1/2, as a mask
 * and as zero-rate cells, calm and with wind; the rectangle for comparison.
 */
TEST(FarsiteShape, ADiagonalLineBlocksTheDirectSources)
{
    const int n = 40;
    const Real R = 0.1_rt;
    for (int shape : {farsite_shape::ellipse, farsite_shape::rectangle}) {
    for (int half : {0, 1}) {          // the line i + j = 44, or j = 34 - i / 2
    for (int as_mask : {0, 1}) {
    for (Real U : {0.0_rt, 2.0_rt}) {
        Box domain(IntVect(0, 0, 0), IntVect(n, n, 0));
        BoxArray ba(domain);
        ba.maxSize(IntVect(14, 14, 1));
        DistributionMapping dm(ba);
        Geometry geom(domain, RealBox(0.0, 0.0, 0.0, 410.0, 410.0, 1.0), CoordSys::cartesian, {false, false, false});
        MultiFab phi(ba, dm, 1, 1), work(ba, dm, 2, 0), disp(ba, dm, 4, 0), at(ba, dm, 1, 0), msk(ba, dm, 1, 0);
        MultiFab vel(ba, dm, 2, 0), ros(ba, dm, 1, 0);
        phi.setVal(1.0_rt); work.setVal(0.0_rt); disp.setVal(0.0_rt); disp.setVal(-1.0_rt, 3, 1); at.setVal(-1.0_rt); msk.setVal(0.0_rt);
        vel.setVal(U); ros.setVal(R);
        auto on_line  = [half] (int i, int j) { return half ? (j == 34 - i / 2) : (i + j == 44); };
        auto is_beyond = [half] (int i, int j) { return half ? (j > 34 - i / 2) : (i + j > 44); };
        for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            auto p = phi.array(mfi); auto a = at.array(mfi); auto m = msk.array(mfi); auto r = ros.array(mfi);
            for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
                for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                    if (i == 15 && j == 15) { p(i, j, 0) = -1.0_rt; a(i, j, 0) = 0.0_rt; }
                    if (on_line(i, j)) { if (as_mask) { m(i, j, 0) = 1.0_rt; } else { r(i, j, 0) = 0.0_rt; } }
                }
            }
        }
        FarsiteParams fp;
        fp.shape = shape;
        for (int s = 0; s < 400; ++s) { advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, 10.0_rt, s * 10.0_rt, fp, nullptr, &msk); }
        BoxArray one(domain);
        MultiFab all(one, DistributionMapping(one), 1, 0);
        all.ParallelCopy(at, 0, 0, 1);
        int beyond = 0, before = 0, line = 0;
        for (MFIter mfi(all); mfi.isValid(); ++mfi) {
            auto a = all.const_array(mfi);
            for (int j = 0; j <= n; ++j) { for (int i = 0; i <= n; ++i) {
                if (a(i, j, 0) < 0.0_rt) { continue; }
                if (on_line(i, j)) { ++line; } else if (is_beyond(i, j)) { ++beyond; } else { ++before; }
            } }
        }
        const std::string what = "shape " + std::to_string(shape) + ", line " + std::to_string(half)
                               + ", mask " + std::to_string(as_mask) + ", wind " + std::to_string(U);
        EXPECT_GT(before, 40) << what << ": the fire spreads on the near side";
        EXPECT_EQ(line, 0) << what << ": no cell of the line burns";
        EXPECT_EQ(beyond, 0) << what << ": no cell beyond the line burns";
    } } } }
}

/**
 * A cell with no rate of its own is never a direct Huygens target, even when
 * its distance clock ran ahead of its sources' (it sat in faster fuel before
 * its rate fell to 0). The direct sources checked the cells between source
 * and target but not the target, so once a diagonal source's own clock
 * covered the gauge the target took an arrival at the step's start through
 * the 1e-30 rate floor (Copilot's review of hgopalan/ERF#501). Here the cell
 * at (24, 20) has rate 0 and a clock far ahead, and its four face neighbours
 * are non-burnable, so only the direct sources from its diagonal neighbours
 * can reach it.
 */
TEST(FarsiteShape, AZeroRateCellIsNeverADirectTarget)
{
    const Real U = 1.5_rt, R = 0.1_rt;
    Box domain(IntVect(0, 0, 0), IntVect(40, 40, 0));
    BoxArray ba(domain);
    ba.maxSize(IntVect(14, 14, 1));
    DistributionMapping dm(ba);
    Geometry geom(domain, RealBox(0.0, 0.0, 0.0, 410.0, 410.0, 1.0), CoordSys::cartesian, {false, false, false});
    MultiFab phi(ba, dm, 1, 1), work(ba, dm, 2, 0), disp(ba, dm, 4, 0), at(ba, dm, 1, 0), msk(ba, dm, 1, 0);
    MultiFab vel(ba, dm, 2, 0), ros(ba, dm, 1, 0);
    phi.setVal(1.0_rt); work.setVal(0.0_rt); disp.setVal(0.0_rt); disp.setVal(-1.0_rt, 3, 1); at.setVal(-1.0_rt); msk.setVal(0.0_rt);
    vel.setVal(U, 0, 1); vel.setVal(0.0_rt, 1, 1); ros.setVal(R);
    const IntVect target(24, 20, 0);
    for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(IntVect(20, 20, 0))) { phi.array(mfi)(20, 20, 0) = -1.0_rt; at.array(mfi)(20, 20, 0) = 0.0_rt; }
        const Box& bx = mfi.validbox();
        if (bx.contains(target)) {
            ros.array(mfi)(target) = 0.0_rt;          // no rate of its own
            disp.array(mfi)(target, 2) = 1.0e6_rt;    // a clock far ahead of any source
        }
        for (const IntVect& f : {IntVect(23, 20, 0), IntVect(25, 20, 0), IntVect(24, 19, 0), IntVect(24, 21, 0)}) {
            if (bx.contains(f)) { msk.array(mfi)(f) = 1.0_rt; }
        }
    }
    FarsiteParams fp;
    for (int n = 0; n < 120; ++n) { advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, 10.0_rt, n * 10.0_rt, fp, nullptr, &msk); }
    BoxArray one(domain);
    MultiFab all(one, DistributionMapping(one), 1, 0);
    all.ParallelCopy(at, 0, 0, 1);
    ASSERT_GE(arrival_at(all, 23, 21), 0.0_rt) << "a diagonal neighbour of the target burns";
    ASSERT_GE(arrival_at(all, 25, 21), 0.0_rt) << "the fire passes the target on both sides";
    EXPECT_LT(arrival_at(all, 24, 20), 0.0_rt) << "the zero-rate cell never burns";
}

/**
 * A lull: the rate drops from 0.1 to 0.03 m/s at 600 s, uniformly. The direct
 * sources credit the clock integral, so a cell the lull catches arrives at
 * 600 s + (gauge - 60 m) / 0.03: cell (6, 2) from the source at 1488.8 s.
 * A credit from the current rate over the time since the source burned
 * (the form until 2026-10) dated it 1814 s, 325 s late.
 */
TEST(FarsiteShape, ALullIsIntegratedOverThePath)
{
    const Real U = 1.5_rt, R1 = 0.1_rt, R2 = 0.03_rt, h = 10.0_rt, t_lull = 600.0_rt;
    Box domain(IntVect(0, 0, 0), IntVect(20, 20, 0));
    BoxArray ba(domain);
    DistributionMapping dm(ba);
    Geometry geom(domain, RealBox(0.0, 0.0, 0.0, 210.0, 210.0, 1.0), CoordSys::cartesian, {false, false, false});
    MultiFab phi(ba, dm, 1, 1), work(ba, dm, 2, 0), disp(ba, dm, 4, 0), at(ba, dm, 1, 0);
    MultiFab vel(ba, dm, 2, 0), ros(ba, dm, 1, 0);
    phi.setVal(1.0_rt); work.setVal(0.0_rt); disp.setVal(0.0_rt); disp.setVal(-1.0_rt, 3, 1); at.setVal(-1.0_rt);
    vel.setVal(U, 0, 1); vel.setVal(0.0_rt, 1, 1); ros.setVal(R1);
    for (MFIter mfi(phi); mfi.isValid(); ++mfi) { phi.array(mfi)(10, 10, 0) = -1.0_rt; at.array(mfi)(10, 10, 0) = 0.0_rt; }
    FarsiteParams fp;
    for (int n = 0; n < 200; ++n) {
        if (n * 10.0_rt >= t_lull) { ros.setVal(R2); }
        advance_fire_subcycle(phi, work, disp, at, vel, ros, geom, 10.0_rt, n * 10.0_rt, fp);
    }
    const double LB = anderson_lb(U);
    const SpreadEllipse e = spread_ellipse_from_lw(1.0_rt, Real(LB));
    farsite_front::Shape s;
    s.wx = 1.0_rt; s.wy = 0.0_rt; s.a = e.a; s.b = e.b; s.c = e.c; s.sx = 0.0_rt; s.sy = 0.0_rt;
    s.isotropic = false; s.ellipse = true;
    const Real need = farsite_front::gauge(6 * h, 2 * h, s);
    ASSERT_GT(need, R1 * t_lull) << "the lull must catch the cell for the test to mean anything";
    const Real T_exact = t_lull + (need - R1 * t_lull) / R2;
    EXPECT_NEAR(arrival_at(at, 16, 12), T_exact, 1.0e-6 * T_exact) << "the clock integral dates the cell";
    EXPECT_LT(arrival_at(at, 16, 12), 1700.0) << "a current-rate credit dated it 1814 s";
}

TEST(FarsiteShape, AVanishingWindIsTheDisc)
{
    FarsiteParams fp;
    const MultiFab calm = point_source(0.0_rt, fp, 40);
    // Alexander's HB - 1 grows as sqrt(LB - 1), so the ellipse's rates differ
    // from the disc's by about sqrt(U): 5e-5 at 1e-9 m/s (6e-4 at 1e-7)
    const MultiFab tiny = point_source(1.0e-9_rt, fp, 40);
    Real max_diff = 0.0_rt;
    int n_burned = 0, n_differ = 0;
    for (MFIter mfi(calm); mfi.isValid(); ++mfi) {
        auto a = calm.const_array(mfi);
        auto b = tiny.const_array(mfi);
        const Box& bx = mfi.validbox();
        for (int j = bx.smallEnd()[1]; j <= bx.bigEnd()[1]; ++j)
            for (int i = bx.smallEnd()[0]; i <= bx.bigEnd()[0]; ++i) {
                const bool ba = a(i, j, 0) >= 0.0_rt, bb = b(i, j, 0) >= 0.0_rt;
                if (ba) { ++n_burned; }
                if (ba != bb) { ++n_differ; continue; }   // a cell burning at the final instant may flip
                if (ba) { max_diff = amrex::max(max_diff, std::abs(a(i, j, 0) - b(i, j, 0))); }
            }
    }
    EXPECT_GT(n_burned, 30);
    EXPECT_LE(n_differ, 3);
    EXPECT_LT(max_diff, 0.05) << "ellipse: a 1e-9 m/s wind leaves the arrival times (about 100-400 s) unchanged";
    EXPECT_NEAR(arrival_at(calm, 9, 10), 100.0, 100.0 * tol_t) << "the disc's back cell at h / R";

    fp.shape = farsite_shape::rectangle;
    const MultiFab rect = point_source(1.0e-9_rt, fp, 60);
    EXPECT_NEAR(arrival_at(rect, 9, 10), 500.0, 0.5)
        << "rectangle: the back cell jumps from h / R to 5 h / R";
}
