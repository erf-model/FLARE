#include <gtest/gtest.h>

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "ERF_FlameContact.H"
#include "ERF_StructureIgnition.H"

using namespace erf_flame_contact;
using amrex::Real;

/**
 * @file ERF_GTestFlameContact.cpp
 * @brief The flame of a burning structure: its length and tilt against values
 *        computed apart from the code, the cells it covers, and its heat flux
 *        on a grid of several boxes.
 */

namespace {

constexpr double RTOL = (sizeof(Real) == 8) ? 1e-7 : 1e-4;

/// The cells of a footprint i0..i1 x j0..j1
void block (int i0, int i1, int j0, int j1, std::vector<int>& fi, std::vector<int>& fj)
{
    fi.clear(); fj.clear();
    for (int j = j0; j <= j1; ++j) { for (int i = i0; i <= i1; ++i) { fi.push_back(i); fj.push_back(j); } }
}

/// 200 x 200 m of 5 m cells
amrex::Geometry grid ()
{
    const amrex::Box dom(amrex::IntVect(0), amrex::IntVect(39, 39, 0));
    const amrex::RealBox rb({0.0, 0.0, 0.0}, {200.0, 200.0, 5.0});
    return amrex::Geometry(dom, rb, 0, {0, 0, 0});
}

/// The value of a MultiFab in one cell, on every rank
double at (const amrex::MultiFab& q, int i, int j, int comp = 0)
{
    const amrex::Box b(amrex::IntVect(i, j, 0), amrex::IntVect(i, j, 0));
    Real x = std::numeric_limits<Real>::lowest();
    for (amrex::MFIter mfi(q); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(b)) { x = q[mfi].max<amrex::RunOn::Device>(b, comp); }
    }
    amrex::ParallelDescriptor::ReduceRealMax(x);
    return static_cast<double>(x);
}

/// Share of cell (i, j) under the first flame
double share (const FlameContact& fc, int i, int j)
{
    if (fc.flames().empty()) { return 0.0; }
    return static_cast<double>(coverage(fc.flames()[0], fc.cell_x().data(), fc.cell_y().data(),
                                        (Real(i) + Real(0.5)) * Real(5.0), (Real(j) + Real(0.5)) * Real(5.0), 5.0, 5.0));
}

/// Area the flame covers outside the footprint [m2]
double area (const FlameContact& fc, const std::vector<int>& fi, const std::vector<int>& fj)
{
    double a = 0.0;
    for (int j = 0; j < 40; ++j) {
        for (int i = 0; i < 40; ++i) {
            bool in = false;
            for (std::size_t c = 0; c < fi.size(); ++c) { in = in || (fi[c] == i && fj[c] == j); }
            if (!in) { a += share(fc, i, j) * 25.0; }
        }
    }
    return a;
}

} // namespace

TEST(FlameContact, LengthAndTilt)
{
    // 250 kW/m2 on a 20 m square house in a 10 m/s wind, 15 MJ/kg
    const Real m = mass_flux(2.5e5, 1.5e7);
    EXPECT_NEAR(m, 1.0 / 60.0, RTOL);
    EXPECT_NEAR(flame_length(m, 20.0), 12.360421116, RTOL * 20.0);
    EXPECT_NEAR(sin_tilt(10.0, m, 20.0), 0.927536456, RTOL);
    // no release, no flame; upright at and below u* = 1
    EXPECT_EQ(flame_length(0.0, 20.0), Real(0.0));
    EXPECT_EQ(sin_tilt(10.0, 0.0, 20.0), Real(0.0));
    const Real u1 = std::cbrt(m * grav * Real(20.0) / rho_air);
    EXPECT_EQ(sin_tilt(Real(0.999) * u1, m, 20.0), Real(0.0));
    EXPECT_GT(sin_tilt(Real(1.01) * u1, m, 20.0), Real(0.0));
    EXPECT_LT(sin_tilt(Real(1.01) * u1, m, 20.0), Real(0.11));
}

TEST(FlameContact, TiltAgainstShedFlames)
{
    // A plausibility check, not a validation. Hedayati et al. (2026),
    // doi:10.1007/s10694-025-01854-3, sheds of 7.3 x 3.6 m: the mean flame lay 18.2 degrees
    // above the ground in 12.2 m/s (test 13), measured from the centre of the shed, where the
    // rule gives the axis of the flame; the release was not reported and is swept here.
    const Real D = std::sqrt(Real(7.3 * 3.6));
    for (double q : {1.5e5, 2.5e5, 5.0e5}) {
        const double tilt = std::asin(static_cast<double>(sin_tilt(12.2, mass_flux(q, 1.5e7), D))) * 57.29577951;
        EXPECT_NEAR(tilt, 90.0 - 18.2, 5.0) << "release " << q;
    }
}

TEST(FlameContact, CoverageAlongAnAxis)
{
    // Footprint x = 50-70, y = 90-110 m, wind along +x: the flame covers x = 70 to 70 + reach
    std::vector<int> fi, fj;
    block(10, 13, 18, 21, fi, fj);
    FlameContact fc(1.5e7, 5.0e4);
    fc.add_flame(1, 2.5e5, 10.0, 0.0, fi, fj, grid());
    ASSERT_EQ(fc.flames().size(), 1u);
    const double reach = 11.464741202;   // two whole cells and a part of the third
    EXPECT_NEAR(fc.flames()[0].reach, reach, RTOL * 20.0);
    EXPECT_NEAR(share(fc, 14, 18), 1.0, 10 * RTOL);
    EXPECT_NEAR(share(fc, 15, 21), 1.0, 10 * RTOL);
    EXPECT_NEAR(share(fc, 16, 19), (reach - 10.0) / 5.0, 10 * RTOL);
    EXPECT_EQ(share(fc, 17, 19), 0.0);    // past the tip
    EXPECT_EQ(share(fc, 14, 17), 0.0);    // beside it
    EXPECT_EQ(share(fc, 9, 19), 0.0);     // upwind
    EXPECT_NEAR(area(fc, fi, fj), 20.0 * reach, 1e2 * RTOL * 400.0);
}

TEST(FlameContact, CoversTheSweptFootprint)
{
    // A convex footprint swept over the reach covers its width across the wind times the reach,
    // whatever the wind direction; a box drawn around it covers up to three times as much.
    const auto g = grid();
    const double pi = 3.14159265358979;
    struct Case { int i0, i1, j0, j1; double deg; };
    for (const Case& c : {Case{18, 21, 18, 21, 45.0}, Case{18, 21, 18, 21, 200.0},
                          Case{12, 23, 18, 19, 20.0}, Case{12, 23, 18, 19, 45.0}, Case{18, 19, 10, 21, 110.0}}) {
        std::vector<int> fi, fj;
        block(c.i0, c.i1, c.j0, c.j1, fi, fj);
        const double lx = (c.i1 - c.i0 + 1) * 5.0, ly = (c.j1 - c.j0 + 1) * 5.0;
        const double ca = std::cos(c.deg * pi / 180.0), sa = std::sin(c.deg * pi / 180.0);
        FlameContact fc(1.5e7, 5.0e4);
        fc.add_flame(1, 2.5e5, static_cast<Real>(10.0 * ca), static_cast<Real>(10.0 * sa), fi, fj, g);
        ASSERT_EQ(fc.flames().size(), 1u);
        const double reach = static_cast<double>(fc.flames()[0].reach);
        const double exact = (lx * std::abs(sa) + ly * std::abs(ca)) * reach;
        EXPECT_NEAR(area(fc, fi, fj) / exact, 1.0, 0.05) << lx << " x " << ly << " m, wind to " << c.deg << " degrees";
    }
    // an L: the lanes of its short arm start at that arm's own edge
    std::vector<int> fi, fj, gi, gj;
    block(18, 21, 18, 19, fi, fj);
    block(18, 19, 20, 21, gi, gj);
    fi.insert(fi.end(), gi.begin(), gi.end());
    fj.insert(fj.end(), gj.begin(), gj.end());
    FlameContact fc(1.5e7, 5.0e4);
    fc.add_flame(1, 2.5e5, 10.0, 0.0, fi, fj, g);
    const double reach = static_cast<double>(fc.flames()[0].reach);
    EXPECT_NEAR(area(fc, fi, fj), 20.0 * reach, 1e2 * RTOL * 400.0);
    EXPECT_EQ(share(fc, 23, 20), 0.0);    // x = 115-120: in the lane of the long arm only
    EXPECT_GT(share(fc, 23, 19), 0.9);
}

TEST(FlameContact, ContinuousInTheWind)
{
    // From no flame through the onset of the tilt to 30 m/s, along an axis and at 50 degrees:
    // the covered area follows the reach, with no step at the onset or from cell to cell
    std::vector<int> fi, fj;
    block(18, 21, 18, 21, fi, fj);
    const auto g = grid();
    for (double c : {1.0, 0.64278760968653933}) {
        const double s = std::sqrt(1.0 - c * c);
        const double width = 20.0 * (c + s);
        double last = 0.0, last_reach = 0.0, largest = 0.0;
        for (int k = 0; k <= 800; ++k) {
            // steps that are fine at the onset (1.4 m/s), where the reach grows as a square root
            const double u = (k < 400) ? 1.39 + k * 1.0e-4 : 1.43 + (k - 400) * 0.0715;
            FlameContact fc(1.5e7, 5.0e4);
            fc.add_flame(1, 2.5e5, static_cast<Real>(u * c), static_cast<Real>(u * s), fi, fj, g);
            const double a = area(fc, fi, fj);
            const double r = fc.flames().empty() ? 0.0 : static_cast<double>(fc.flames()[0].reach);
            largest = std::max(largest, std::abs(a - last) - 1.5 * width * std::abs(r - last_reach));
            last = a;
            last_reach = r;
        }
        EXPECT_LT(largest, 0.1) << "wind direction cosine " << c;
        EXPECT_GT(last, 200.0);
    }
}

TEST(FlameContact, NoWindNoFlame)
{
    std::vector<int> fi, fj;
    block(10, 13, 18, 21, fi, fj);
    FlameContact fc(1.5e7, 5.0e4);
    fc.add_flame(1, 2.5e5, 0.0, 0.0, fi, fj, grid());
    fc.add_flame(1, 0.0, 10.0, 0.0, fi, fj, grid());
    fc.add_flame(1, 2.5e5, 0.5, 0.0, fi, fj, grid());
    EXPECT_TRUE(fc.flames().empty());
}

TEST(FlameContact, FluxOnAGridOfBoxes)
{
    // House 1 at x = 50-70 burns, house 2 at x = 80-100 m stands 10 m downwind; boxes of 8 cells
    const auto g = grid();
    amrex::BoxArray ba(g.Domain());
    ba.maxSize(amrex::IntVect(8, 8, 1));
    const amrex::DistributionMapping dm(ba);
    amrex::MultiFab id(ba, dm, 1, 0), wind(ba, dm, 2, 0), q(ba, dm, 1, 0);
    const amrex::Box h1(amrex::IntVect(10, 18, 0), amrex::IntVect(13, 21, 0));
    const amrex::Box h2(amrex::IntVect(16, 18, 0), amrex::IntVect(19, 21, 0));
    id.setVal(0.0);
    id.setVal(1.0, h1, 0, 1, 0);
    id.setVal(2.0, h2, 0, 1, 0);
    std::vector<int> fi, fj, gi, gj;
    block(10, 13, 18, 21, fi, fj);
    block(16, 19, 18, 21, gi, gj);

    // Nearly still air inside the houses, as where they are resolved in the flow, 10 m/s over the
    // open ground but 4 m/s in one column of it: the wind of house 1 is the mean over the open
    // cells 6-17 x 14-25, of which there are 144 - 16 - 8, 12 of them slow
    wind.setVal(10.0, 0, 1, 0);
    wind.setVal(0.0, 1, 1, 0);
    wind.setVal(4.0, amrex::Box(amrex::IntVect(7, 0, 0), amrex::IntVect(7, 39, 0)), 0, 1, 0);
    wind.setVal(0.1, h1, 0, 1, 0);
    wind.setVal(0.1, h2, 0, 1, 0);
    std::vector<Real> u, v;
    FlameContact::surrounding_wind(wind, id, {0.0, 2.5e5, 0.0}, {{}, fi, gi}, {{}, fj, gj}, g.Domain(), 4, u, v);
    ASSERT_EQ(u.size(), 3u);
    EXPECT_NEAR(u[1], (10.0 * 108.0 + 4.0 * 12.0) / 120.0, 10 * RTOL);
    EXPECT_EQ(u[2], Real(0.0));   // not burning
    EXPECT_EQ(v[1], Real(0.0));
    // a structure with no open ground around it takes what is there
    id.setVal(3.0);
    FlameContact::surrounding_wind(wind, id, {0.0, 2.5e5}, {{}, fi}, {{}, fj}, g.Domain(), 0, u, v);
    EXPECT_NEAR(u[1], 0.1, RTOL);
    id.setVal(0.0);
    id.setVal(1.0, h1, 0, 1, 0);
    id.setVal(2.0, h2, 0, 1, 0);

    FlameContact fc(1.5e7, 5.0e4);
    fc.add_flame(1, 2.5e5, 10.0, 0.0, fi, fj, g);
    // a weak flux everywhere, a stronger one than the flame's in one cell
    q.setVal(1.0e3);
    q.setVal(9.0e4, amrex::Box(amrex::IntVect(14, 19, 0), amrex::IntVect(14, 19, 0)), 0, 1, 0);
    fc.lay_flux(q, id, g);
    const double part = (11.464741202 - 10.0) / 5.0;
    EXPECT_NEAR(at(q, 14, 20), 5.0e4, 10 * RTOL * 5.0e4);          // the gap, inside the flame: not added
    EXPECT_NEAR(at(q, 14, 19), 9.0e4, 10 * RTOL * 9.0e4);          // the larger flux stays
    EXPECT_NEAR(at(q, 15, 18), 5.0e4, 10 * RTOL * 5.0e4);
    EXPECT_NEAR(at(q, 16, 20), part * 5.0e4 + (1.0 - part) * 1.0e3, 1e2 * RTOL * 5.0e4);  // the wall of house 2
    EXPECT_NEAR(at(q, 17, 20), 1.0e3, RTOL * 1.0e3);               // past the tip
    EXPECT_NEAR(at(q, 12, 20), 1.0e3, RTOL * 1.0e3);               // the burning house itself
    EXPECT_NEAR(at(q, 14, 17), 1.0e3, RTOL * 1.0e3);               // beside the flame
    EXPECT_NEAR(at(q, 9, 20), 1.0e3, RTOL * 1.0e3);                // upwind
}

TEST(FlameContact, IgnitesAHouseInAClearedYard)
{
    // Nothing burnable around the house, so its wall band is empty: the heat load on its
    // footprint ignites it with flame_contact, and nothing does without
    FireGrid fg;
    fg.geom = grid();
    fg.ba = amrex::BoxArray(fg.geom.Domain());
    fg.ba.maxSize(amrex::IntVect(8, 8, 1));
    fg.dm = amrex::DistributionMapping(fg.ba);
    amrex::MultiFab id(fg.ba, fg.dm, 1, 1), bare(fg.ba, fg.dm, 1, 0), load(fg.ba, fg.dm, 1, 0), zero(fg.ba, fg.dm, 1, 0);
    const amrex::Box h1(amrex::IntVect(10, 18, 0), amrex::IntVect(13, 21, 0));
    id.setVal(0.0);
    id.setVal(1.0, h1, 0, 1, 0);
    id.FillBoundary(fg.geom.periodicity());
    bare.setVal(1.0);
    zero.setVal(0.0);
    load.setVal(0.0);
    load.setVal(7.0e6, amrex::Box(amrex::IntVect(13, 19, 0), amrex::IntVect(13, 19, 0)), 0, 1, 0);
    for (bool flame : {false, true}) {
        FireParams::StructureParams::IgnitionParams p;
        p.enable = true;
        p.flame_contact = flame;
        StructureIgnition ign(fg, p, 1, 1, false);
        ign.build_footprints(id);
        ign.update_state(1.0, 1.0, id, bare, load, zero, zero);
        EXPECT_EQ(ign.state_of(1), flame ? erf_structure_ignition::Burning : erf_structure_ignition::Unignited);
    }
}
