#include <gtest/gtest.h>

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include "ERF_Reinitialize.H"
#include "ERF_LevelSetAdvection.H"
#include "ERF_FireIgnition.H"
#include "ERF_VegetationIgnition.H"

using amrex::Real;

/**
 * @file ERF_GTestVegetationIgnition.cpp
 * @brief Vegetation ignited by the heat of burning structures: the load a flux
 *        adds against measured ignition times, and the rule on a grid.
 */

namespace gtest_vegetation_ignition {

/// 8 x 8 cells of 5 m in four boxes, grass everywhere, nothing burning
struct Field {
    amrex::Geometry geom;
    amrex::BoxArray ba;
    amrex::DistributionMapping dm;
    amrex::MultiFab flux, bare, fuel, phi, at;
    Field ()
        : geom(amrex::Box(amrex::IntVect(0), amrex::IntVect(7, 7, 0)),
               amrex::RealBox({0.0, 0.0, 0.0}, {40.0, 40.0, 5.0}), 0, {0, 0, 0}),
          ba(amrex::BoxArray(geom.Domain()).maxSize(amrex::IntVect(4, 4, 1))), dm(ba),
          flux(ba, dm, 1, 0), bare(ba, dm, 1, 0), fuel(ba, dm, 1, 0), phi(ba, dm, 1, 1), at(ba, dm, 1, 0)
    {
        flux.setVal(Real(20000.0)); bare.setVal(0.0); fuel.setVal(Real(0.2)); phi.setVal(Real(30.0)); at.setVal(-1.0);
    }
    amrex::Box cell (int i, int j) const { return amrex::Box(amrex::IntVect(i, j, 0), amrex::IntVect(i, j, 0)); }
};

/// Steps of 1 s until something ignites, and how many cells do
int steps_to_ignition (Field& f, VegetationIgnition& veg, Real m, amrex::Long& n, int most = 200)
{
    for (int s = 1; s <= most; ++s) {
        n = veg.advance(f.flux, f.bare, &f.fuel, nullptr, m, Real(s), Real(1.0), f.geom, false, f.phi, f.at);
        if (n > 0) { return s; }
    }
    return -1;
}

/// Cells with phi < 0
amrex::Long burning_cells (const amrex::MultiFab& phi)
{
    amrex::MultiFab b(phi.boxArray(), phi.DistributionMap(), 1, 0);
    for (amrex::MFIter mfi(b); mfi.isValid(); ++mfi) {
        auto const& o = b.array(mfi);
        auto const& p = phi.const_array(mfi);
        amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) {
            o(i, j, k) = (p(i, j, k) < Real(0.0)) ? Real(1.0) : Real(0.0);
        });
    }
    return static_cast<amrex::Long>(b.sum(0) + Real(0.5));
}

} // namespace gtest_vegetation_ignition

using namespace gtest_vegetation_ignition;
using namespace fire_levelset;

TEST(VegetationIgnition, MeasuredTimesOfPineNeedles)
{
    // Mindykowski et al. (2011), bed MP1, read off Figure 3b: about 70 s at 20 kW/m2 and 26 s at 30 kW/m2
    const auto t = [] (double q) {
        return 4.4e5 / static_cast<double>(erf_vegetation_ignition::load_increment(Real(q), Real(1.35e4), Real(0.0), Real(1.0)));
    };
    EXPECT_NEAR(t(2.0e4), 70.0, 4.0);
    EXPECT_NEAR(t(3.0e4), 26.0, 2.0);
    EXPECT_EQ(erf_vegetation_ignition::load_increment(Real(1.3e4), Real(1.35e4), Real(0.0), Real(1.0)), Real(0.0));
    // Rothermel (1972): 250 + 1116 M BTU/lb, 1.357 times the dry value at 8 %
    EXPECT_NEAR(static_cast<double>(erf_vegetation_ignition::moisture_ratio(Real(0.08))), 1.35712, 1.0e-5);
}

TEST(VegetationIgnition, IgnitesWhenTheLoadIsReached)
{
    // 10 kW/m2 above the minimum and 105 kJ/m2: the 11th second, dry; 1.4464 times that at 10 % moisture
    for (bool wet : {false, true}) {
        Field f;
        VegetationIgnition veg(f.ba, f.dm, Real(1.0e4), Real(1.05e5));
        amrex::Long n = 0;
        EXPECT_EQ(steps_to_ignition(f, veg, wet ? Real(0.1) : Real(0.0), n), wet ? 16 : 11);
        EXPECT_EQ(n, 64);
        EXPECT_EQ(f.phi.max(0), Real(-2.5));                       // half a cell inside the front
        EXPECT_EQ(f.at.min(0), wet ? Real(16.0) : Real(11.0));     // the end of the step
    }
}

TEST(VegetationIgnition, OnlyFreshFuelIgnites)
{
    Field f;
    f.bare.setVal(Real(1.0), f.cell(1, 1), 0, 1, 0);
    f.fuel.setVal(Real(0.0), f.cell(2, 2), 0, 1, 0);
    f.at.setVal(Real(3.0), f.cell(3, 3), 0, 1, 0);
    f.phi.setVal(Real(-7.0), f.cell(5, 5), 0, 1, 0);
    f.flux.setVal(Real(9.9e3), f.cell(6, 6), 0, 1, 0);    // below the minimum for ever
    VegetationIgnition veg(f.ba, f.dm, Real(1.0e4), Real(1.05e5));
    amrex::Long n = 0;
    EXPECT_EQ(steps_to_ignition(f, veg, Real(0.0), n), 11);
    EXPECT_EQ(n, 59);
    EXPECT_EQ(f.phi.min(0), Real(-7.0));
    EXPECT_EQ(steps_to_ignition(f, veg, Real(0.0), n), -1);         // once each
    EXPECT_EQ(f.at.max(0), Real(11.0));
}

TEST(VegetationIgnition, NormalizedFrontAndMoistureField)
{
    Field f;
    f.phi.setVal(1.0);
    amrex::MultiFab mc(f.ba, f.dm, 5, 0);
    mc.setVal(Real(0.9));                     // the other classes must not be read
    mc.setVal(Real(0.1), 0, 1, 0);
    VegetationIgnition veg(f.ba, f.dm, Real(1.0e4), Real(1.05e5));
    amrex::Long n = 0;
    int s = 0;
    while (n == 0 && s < 100) {
        ++s;
        n = veg.advance(f.flux, f.bare, nullptr, &mc, Real(0.0), Real(s), Real(1.0), f.geom, true, f.phi, f.at);
    }
    EXPECT_EQ(s, 16);
    EXPECT_EQ(f.phi.max(0), Real(-1.0));
}

TEST(VegetationIgnition, ACellLitFarAheadOfTheFrontSpreads)
{
    // One cell of 5 m, the front 500 m away: the distance around the new fire must hold it against the
    // artificial viscosity. 20 substeps at CFL 0.4 move a front 8 cells, a disc of about 210 cells.
    const amrex::Box domain(amrex::IntVect(0), amrex::IntVect(63, 63, 0));
    const amrex::Geometry geom(domain, amrex::RealBox({0.0, 0.0, 0.0}, {320.0, 320.0, 5.0}), 0, {0, 0, 0});
    const amrex::BoxArray ba(amrex::BoxArray(domain).maxSize(amrex::IntVect(32, 32, 1)));
    const amrex::DistributionMapping dm(ba);
    amrex::MultiFab flux(ba, dm, 1, 0), bare(ba, dm, 1, 0), phi(ba, dm, 1, 3), at(ba, dm, 1, 0);
    flux.setVal(0.0); bare.setVal(0.0); phi.setVal(Real(500.0)); at.setVal(-1.0);
    // beside the corner of four boxes
    flux.setVal(Real(20000.0), amrex::Box(amrex::IntVect(32, 32, 0), amrex::IntVect(32, 32, 0)), 0, 1, 0);
    VegetationIgnition veg(ba, dm, Real(1.0e4), Real(1.0e4));
    EXPECT_EQ(veg.advance(flux, bare, nullptr, nullptr, Real(0.0), Real(1.0), Real(1.0), geom, false, phi, at), 1);
    EXPECT_EQ(burning_cells(phi), 1);
    EXPECT_EQ(phi.min(0), Real(-2.5));
    fire_fill_boundary(phi, geom);
    amrex::MultiFab vel(ba, dm, 2, 0), ros(ba, dm, 1, 0);
    vel.setVal(0.0); ros.setVal(Real(0.1));
    LevelSetGradient scheme;
    scheme.scheme = LEVELSET_GRAD_WENO5Z_FRONT;
    scheme.band           = Real(20.0);
    scheme.eps_visc_front = Real(0.1);    // the production values
    scheme.visc_d0        = Real(10.0);
    scheme.visc_d1        = Real(20.0);
    for (int s = 0; s < 20; ++s) {
        advect_levelset_weno5z_rk3(phi, vel, ros, geom, Real(20.0), Real(0.4), nullptr, nullptr, false, scheme);
        fire_fill_boundary(phi, geom);
    }
    const amrex::Long n = burning_cells(phi);
    EXPECT_GT(n, 150);
    EXPECT_LT(n, 260);
}
