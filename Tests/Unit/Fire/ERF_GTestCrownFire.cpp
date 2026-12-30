#include <gtest/gtest.h>
#include <cmath>
#include <AMReX_REAL.H>
#include <AMReX_Box.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_MultiFab.H>

#include "ERF_CrownFire.H"
#include "ERF_FireDiagnostics.H"

/**
 * @file ERF_GTestCrownFire.cpp
 * @brief The crown fire formulas against numbers computed from the papers'
 *        equations, not from the code:
 *        - Cruz, Alexander and Wakimoto (2005): R = 11.02 U10^0.9 CBD^0.19
 *          exp(-0.17 EFFM) m/min, with EFFM the fine dead (1-h) moisture. At
 *          30 km/h, 0.2 kg/m3 and 8 % this is 44.478 m/min; with the 10-h
 *          moisture of 10 % the code read until December 2026 it is 31.66.
 *        - Van Wagner (1977): no crowning below the critical intensity, so
 *          under use_passive_blend a surface fire below it keeps the surface
 *          rate (the earlier form gave 63 % of the way to the crown rate at
 *          half the critical intensity).
 *        - Byram (1959): the fireline intensity of a crowned cell is the heat
 *          of the surface fuel and of the canopy the front consumes,
 *          h w0 R + h_c w_c R_crown; the canopy term was left out.
 */

using namespace amrex;

// Named, not anonymous: on Windows CUDA takes a device lambda only in a function with external linkage
namespace gtest_crown_fire {

constexpr double REL = (sizeof(Real) == 8) ? 1.0e-12 : 1.0e-5;

void CanopyTermOnAField ()
{
    // 8 x 1 cells: 0-1 unburned, 2 burned not crowned, 3 crowned with a full
    // canopy, 4 crowned with half of it, 5 crowned with the canopy burned out
    // (0.5 % left), 6 crowned with no crown rate, 7 crowned with a full canopy
    // and no surface intensity left (surface fuel burned out). The canopy
    // term takes the crown rate Rc, not the rate R of the surface term.
    Box domain(IntVect(0, 0, 0), IntVect(7, 0, 0));
    BoxArray ba(domain);
    ba.maxSize(IntVect(4, 1, 1));
    DistributionMapping dm(ba);
    MultiFab I(ba, dm, 1, 0), L(ba, dm, 1, 0), phi(ba, dm, 1, 0), ros(ba, dm, 1, 0), act(ba, dm, 1, 0), load(ba, dm, 1, 0);
    const Real h_s = 18608.0_rt, w_s = 0.5_rt, R = 0.3_rt, Rc = 0.7_rt;
    const Real h_c = 18608.0_rt, w_c = 2.0_rt;
    for (MFIter mfi(I); mfi.isValid(); ++mfi) {
        auto Ia = I.array(mfi);
        auto La = L.array(mfi);
        auto pa = phi.array(mfi);
        auto ra = ros.array(mfi);
        auto aa = act.array(mfi);
        auto la = load.array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            pa(i, j, k) = (i < 2) ? 1.0_rt : -1.0_rt;
            ra(i, j, k) = (i == 6) ? 0.0_rt : Rc;
            aa(i, j, k) = (i >= 3) ? 1.0_rt : 0.0_rt;
            la(i, j, k) = (i == 4) ? 0.5_rt * w_c : ((i == 5) ? 0.005_rt * w_c : w_c);
            // the surface intensity and flame length fill_fire_diagnostics leaves
            const Real I_s = (i < 2 || i == 6 || i == 7) ? 0.0_rt : h_s * w_s * R;
            Ia(i, j, k) = I_s;
            La(i, j, k) = compute_flame_length_m(I_s);
        });
    }
    add_crown_fireline_intensity(I, L, phi, ros, act, load, w_c, h_c);

    const double I_surf = h_s * w_s * R, I_can = h_c * w_c * Rc;
    const double expect[8] = {0.0, 0.0, I_surf, I_surf + I_can, I_surf + I_can, I_surf, 0.0, I_can};
    for (MFIter mfi(I); mfi.isValid(); ++mfi) {
        auto Ia = I.const_array(mfi);
        auto La = L.const_array(mfi);
        const Box& bx = mfi.validbox();
        for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
            EXPECT_NEAR(Ia(i, 0, 0), expect[i], REL * (I_surf + I_can)) << "intensity, cell " << i;
            const double L_ref = (expect[i] > 0.0) ? 0.0775 * std::pow(expect[i], 0.46) : 0.0;
            EXPECT_NEAR(La(i, 0, 0), L_ref, 1.0e3 * REL * 20.0) << "flame length, cell " << i;
        }
    }
}

} // namespace gtest_crown_fire

TEST(CrownFire, CruzRateAtThePaperEquation)
{
    // 11.02 * 30^0.9 * 0.2^0.19 * exp(-0.17 * 8) = 44.478069 m/min
    const Real R = cruz_crown_ros(30.0_rt / 3.6_rt, 0.2_rt, 0.08_rt) * 60.0_rt;
    EXPECT_NEAR(R, 44.478069, (sizeof(Real) == 8) ? 1.0e-5 : 1.0e-3);
    // one percent of fine dead moisture lowers the rate by exp(-0.17)
    const Real R9 = cruz_crown_ros(30.0_rt / 3.6_rt, 0.2_rt, 0.09_rt) * 60.0_rt;
    EXPECT_NEAR(R9 / R, std::exp(-0.17), 1.0e3 * gtest_crown_fire::REL);
    // the 10-h moisture of 10 % gives 31.66 m/min, 0.71 of the rate
    const Real R10 = cruz_crown_ros(30.0_rt / 3.6_rt, 0.2_rt, 0.10_rt) * 60.0_rt;
    EXPECT_NEAR(R10 / R, 0.711770, 1.0e-5);
    EXPECT_EQ(cruz_crown_ros(0.0_rt, 0.2_rt, 0.08_rt), 0.0_rt) << "no wind, no crown spread";
}

TEST(CrownFire, CriticalIntensityCarriesTheThreeHalvesPower)
{
    // Van Wagner (1977): I_0 = (0.010 CBH (460 + 25.9 FMC))^1.5 kW/m, FMC in
    // percent. CBH 5 m, 100 %: (0.05 x 3050)^1.5 = 152.5^1.5 = 1883.236;
    // CBH 0.5 m: 15.25^1.5 = 59.553; CBH 5 m, 150 %: (0.05 x 4345)^1.5 = 3202.2
    EXPECT_NEAR(van_wagner_critical_intensity(5.0_rt, 1.0_rt), 1883.236, 1.0e-2);
    EXPECT_NEAR(van_wagner_critical_intensity(0.5_rt, 1.0_rt), 59.553, 1.0e-3);
    EXPECT_NEAR(van_wagner_critical_intensity(5.0_rt, 1.5_rt), std::pow(217.25, 1.5), 1.0e-2);
}

TEST(CrownFire, TheOtherTwoRatesAtTheirStatedForms)
{
    // rothermel1991: 3.34 times the surface rate
    EXPECT_NEAR(compute_rothermel_1991_crown_ros(0.25_rt), 0.835, 1.0e-6);
    EXPECT_EQ(compute_rothermel_1991_crown_ros(0.0_rt), 0.0_rt);
    // van_wagner_proxy: (3 / CBD) f / 60 m/s, f = 1 - (FMC - 100)/200 in [0.3, 1].
    // CBD 0.2, 100 %: 15 m/min = 0.25 m/s; 150 %: f = 0.75, 0.1875 m/s;
    // 300 %: f held at 0.3, 0.075 m/s; 50 %: f held at 1, 0.25 m/s; CBD 0.05: 1 m/s
    EXPECT_NEAR(compute_van_wagner_proxy_ros(0.2_rt, 1.0_rt), 0.25, 1.0e-6);
    EXPECT_NEAR(compute_van_wagner_proxy_ros(0.2_rt, 1.5_rt), 0.1875, 1.0e-6);
    EXPECT_NEAR(compute_van_wagner_proxy_ros(0.2_rt, 3.0_rt), 0.075, 1.0e-6);
    EXPECT_NEAR(compute_van_wagner_proxy_ros(0.2_rt, 0.5_rt), 0.25, 1.0e-6);
    EXPECT_NEAR(compute_van_wagner_proxy_ros(0.05_rt, 1.0_rt), 1.0, 1.0e-5);
}

TEST(CrownFire, BelowTheCriticalIntensityTheRateIsTheSurfaceRate)
{
    const Real Rs = 0.2_rt, Rc = 1.0_rt, I0 = 1883.0_rt;
    for (Real frac : {1.0e-6_rt, 0.1_rt, 0.5_rt, 0.999_rt}) {
        EXPECT_EQ(compute_van_wagner_passive_blend(Rs, Rc, frac * I0, I0), Rs) << "I_B / I_0 = " << frac;
    }
    EXPECT_EQ(compute_van_wagner_passive_blend(Rs, Rc, I0, I0), Rc) << "at the criterion";
    EXPECT_EQ(compute_van_wagner_passive_blend(Rs, Rc, 5.0_rt * I0, I0), Rc) << "above the criterion";
    EXPECT_EQ(compute_van_wagner_passive_blend(Rs, 0.5_rt * Rs, 5.0_rt * I0, I0), Rs)
        << "a crown rate below the surface rate does not slow the fire";
    EXPECT_EQ(compute_van_wagner_passive_blend(Rs, Rc, 100.0_rt, 0.0_rt), Rs) << "no canopy (I_0 = 0)";
    EXPECT_EQ(compute_van_wagner_passive_blend(Rs, Rc, 0.0_rt, I0), Rs) << "no fire";
}

TEST(CrownFire, CanopyTermOfTheFirelineIntensity)
{
    // 8000 BTU/lb = 18608 kJ/kg; CBD 0.2 kg/m3 over 10 m = 2 kg/m2; R = 0.5 m/s:
    // 18608 * 2 * 0.5 = 18608 kW/m
    const Real h = 8000.0_rt * 2.326_rt, w = 0.2_rt * 10.0_rt, R = 0.5_rt;
    const double tol = 1.0e3 * gtest_crown_fire::REL * 18608.0;
    EXPECT_NEAR(compute_crown_fireline_intensity_kW_per_m(-1.0_rt, R, 1.0_rt, w, w, h), 18608.0, tol);
    EXPECT_NEAR(compute_crown_fireline_intensity_kW_per_m(-1.0_rt, R, 1.0_rt, w, 0.5_rt * w, h), 18608.0, tol)
        << "half consumed: still the load the front consumes";
    EXPECT_EQ(compute_crown_fireline_intensity_kW_per_m(-1.0_rt, R, 1.0_rt, w, 0.005_rt * w, h), 0.0_rt) << "canopy burned out";
    EXPECT_EQ(compute_crown_fireline_intensity_kW_per_m(-1.0_rt, R, 0.0_rt, w, w, h), 0.0_rt) << "not crowned";
    EXPECT_EQ(compute_crown_fireline_intensity_kW_per_m( 1.0_rt, R, 1.0_rt, w, w, h), 0.0_rt) << "unburned";
    EXPECT_EQ(compute_crown_fireline_intensity_kW_per_m(-1.0_rt, 0.0_rt, 1.0_rt, w, w, h), 0.0_rt) << "no crown rate";
    EXPECT_EQ(compute_crown_fireline_intensity_kW_per_m(-1.0_rt, R, 1.0_rt, 0.0_rt, 0.0_rt, h), 0.0_rt) << "no canopy";
}

TEST(CrownFire, CanopyTermOnAField)
{
    gtest_crown_fire::CanopyTermOnAField();
}
