// Unit tests of the conductors' temperature under a fire (ERF_LineThermal.H).
//
// The pinned values come from Tests/test_files/Conductors_FireHeating/check_fire_heating.py, which writes
// the IEEE 738-2023 terms out independently of the C++ (Python, no shared code).
//
// TheIEEE738TermsMatchTheIndependentCalculation: the air's film properties, the wind angle factor, forced
//     convection (the larger of eqs 9 and 10), natural convection and radiation at D = 28.1 mm,
//     V = 0.61 m/s across, T = 100 C, T_a = 40 C, to 1e-12.
// TheTermsMatchIEEE7382023sSampleCalculations: the Drake conductor of IEEE Std 738-2023 4.6.1 to 4.6.3: the air's
//     properties, natural and forced convection, radiation, solar heating, R(100 C), the 1025 A rating, 97.5 C at
//     1000 A, and the first two 10 s steps after a step to 1200 A, to the standard's printed digits.
// HotAirHeatsTheConductor: with the air hotter than the conductor the convection is negative (heat flows in).
// TheSteadyAndImplicitTemperaturesMatchTheIndependentCalculation: the steady temperature with 1000 A, with
//     the sun and with a fire, and backward-Euler steps of 0.5 s and 10 s, to 1e-9 K; with no heat source the
//     steady temperature is the air's.
// APointSourceUnderALongConductorGivesTheLineIntegral: summed over the nodes of a straight conductor at height H
//     over one source, the irradiance times the node spacing tends to chi Q / (4 pi) 2a / (H sqrt(a^2 + H^2)).
// AConductorAlongTheRayReceivesNothing: sin psi = 0; the cutoff leaves far sources out; the floor on R^2 holds.
// TheSpanHelpersAreTrapezoidAndCentralDifferences.
// FireSourcesAreTheBurningCellsInOneOrder: gather_fire_sources keeps the cells with q'' > 0 as Q = q'' dA at their
//     centres, within the reach of the nodes' box, sorted by y then x.
// AHeatReleaseThatIsNotFiniteIsRefused: a NaN or an infinite q'' in one cell stops the run, naming the cell.
// APeriodicSourceIsSeenAcrossTheSeam: the nearest image in a periodic direction, for the distance and the cutoff.
// TheConductorRadiatesToItsSurroundingsNotToThePlume: heat_gain and a step with plume air at 500 C and surroundings
//     at 26.7 C against the independent calculation (radiating to the plume would add 873 W/m).
// EveryKeyIsRangeChecked: each out-of-range value is refused, naming its key.
// TheSpansLengthFollowsItsMeanTemperatureAndSurvivesARestart: on the stub, a span heated by a source under its
//     middle gets L = L_ref (1 + alpha_T (Tbar - T_ref)) set in MoorDyn; the checkpoint restores the temperatures
//     to the bit and sets the length again; a fire without radiative_fraction is refused.
// ARestartKeepsTheReferenceTemperature: the checkpoint's reference is kept; another value in the inputs is refused, the
//     same one and none are not. A checkpoint that a full disk does not take stops the run.
// TheWindsAngleToTheSpanAndTheReferenceTemperatureAreUsed: a wind along and across the span gives the steady
//     temperatures of phi = 0 and 90 degrees; with reference_temperature the span starts at L (1 + alpha_T (Tbar - T_ref));
//     a line named thermal is refused.
// TheSurroundingsFollowTheAirByAtMostTheRate: follow_ambient moves T_s toward the air by rate dt, takes the air's value
//     to the bit once within reach, and keeps T_s with a rate of 0.
// TheSurroundingsFollowADayThatWarms: air that warms from 10 to 40 C at 4 K/h: the surroundings are the air's at every
//     step and the rating at the end is that of a run started at 40 C (independent: 1064.60 A; 1103.71 A with a rate of
//     0, which keeps 10 C); a restart half way continues to the bit; air 20 K colder within one step brings the
//     surroundings down by 5 K/h x 15 min (independent rating for T_a 20, T_s 38.75); a restart then keeps them
//     18.75 K above the air and continues to the bit.
// AStepInPlumeAirLeavesTheSurroundingsNearTheAmbientAir: after a first step in 30 C air, 10 min in 500 C air convect with
//     500 C and radiate to 30 + 5/6 C; the surroundings are back at 30 C 10 min after the plume; with a rate of 0 a
//     step in 500 C air radiates to 30 C.
// TheRatingMatchesTheIndependentCalculation: steady_rating against check_fire_heating.py's terms (IEEE 738-2023 4.6.1's 1025 A,
//     wind across, along and at 30 degrees, sun and elevation, a fire, plume air with cooler surroundings), 0 where the
//     weather alone heats the conductor past the limit, and no use of the line's own current.
// TheRatingAsTheLinesCurrentGivesTheLimitBack: steady_temperature with the rating as the current returns T_max.
// ASpanTakesItsWorstNodesRatingAndTheLogHoldsIt: a two-span line in a wind that differs by node: each span's rating is its
//     lowest node's, with that node's number over the line; a fire moves it; the log's rows agree; after 6 h in air 30 K
//     warmer the surroundings are the air's (independent rating for T_a 60, T_s 60).
// OnlyTheLinesWithALimitAreRated: of two lines the one without a limit has no rows, the other its own limit's.
// TheSunFollowsTheDateAtEveryNode: with the clear sky's SolarSource for 21 June 2026 at 40 N, an east-west and a north-south
//     span in the morning sun: each node's flux is IEEE 738's for the sun's altitude (578 W/m^2 at 14.8 deg) times the sine
//     of its angle to its axis at the end of the step (about sin 23.44 deg of it on the east-west span's level middle,
//     nearly all of it on the north-south span), the
//     temperatures and the ratings are those of the balance with that flux, and both logs carry it in a last column;
//     at night the flux is 0 and the conductor is as without a sun; a restart continues to the bit; a restart with the
//     constant model or with another start of the run is refused by conductors.thermal.solar_model or start_datetime,
//     a checkpoint from before the solar record is taken, and a restored model gives no rating before it has stepped.
// AFirstStepInPlumeAirIsNamed: first_step_air_note() is empty for air within 20 K and names the hottest node and both
//     temperatures beyond it, by its id where ids are given; the conductor model prints it as a warning on such a first step, and not on a uniform one.

#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>

#include <ERF_StructureModel.H>

#include "ERF_ConductorInputs.H"
#include "ERF_ConductorLine.H"
#include "ERF_GTestFullDisk.H"
#include "ERF_GTestTempDir.H"
#include "ERF_GTestThrowOnAbort.H"
#include "ERF_LineThermal.H"

using namespace erf_conductors;

// Named, not anonymous: on Windows CUDA takes a device lambda only in a function with external linkage
namespace gtest_line_thermal {

constexpr double pi = 3.14159265358979323846;
constexpr double D = 0.0281;

LineThermalProps drake ()
{
    LineThermalProps p;
    p.diameter = D; p.absorptivity = 0.5; p.emissivity = 0.5; p.heat_capacity = 1310.0; p.thermal_expansion = 1.93e-5;
    p.current = 1000.0; p.resistance = {{7.283e-5, 8.688e-5}}; p.resistance_temperatures = {{25.0, 75.0}};
    return p;
}

// three burning cells, (12, 3) and (2, 3) at 1e5 W/m^2 and (5, 14) at 2e5 W/m^2, and one negative value (not
// burning). A free function: nvcc does not take a device lambda inside a test body (a private member function).
void fill_three_burning_cells (amrex::MultiFab& q)
{
    q.setVal(0.0);
    for (amrex::MFIter mfi(q); mfi.isValid(); ++mfi) {
        auto a = q.array(mfi);
        amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            if ((i == 12 && j == 3) || (i == 2 && j == 3)) { a(i, j, k) = 1.0e5; }
            if (i == 5 && j == 14) { a(i, j, k) = 2.0e5; }
            if (i == 7 && j == 7) { a(i, j, k) = -1.0; }
        });
    }
}

const std::filesystem::path& scratch ()
{
    struct Root {
        std::filesystem::path p;
        ~Root () { std::error_code ec; std::filesystem::remove_all(p, ec); }
    };
    static const Root root{[] {
        const std::filesystem::path p = erf_gtest_temp_path("erf_gtest_linethermal");
        std::filesystem::create_directories(p);
        return p;
    }()};
    return root.p;
}

} // namespace gtest_line_thermal
using namespace gtest_line_thermal;

TEST(LineThermal, TheIEEE738TermsMatchTheIndependentCalculation)
{
    const AirFilm a = ieee738_air(70.0, 0.0);
    EXPECT_NEAR(a.mu, 2.042759261819309e-05, 1e-12 * 2.0e-5);
    EXPECT_NEAR(a.rho, 1.0287214575543002, 1e-12);
    EXPECT_NEAR(a.k, 0.0294523057, 1e-14);
    EXPECT_NEAR(ieee738_air(70.0, 1000.0).rho, 0.9124663855517542, 1e-12);
    EXPECT_NEAR(ieee738_wind_angle_factor(0.0), 0.388, 1e-12);
    EXPECT_NEAR(ieee738_wind_angle_factor(0.25 * pi), 0.8548932188134524, 1e-12);
    EXPECT_NEAR(ieee738_wind_angle_factor(0.5 * pi), 1.0, 1e-12);
    // forced: eq 9 (82.02 W/m) beats eq 10 (76.97 W/m) at Re = 863; natural 42.37 W/m
    EXPECT_NEAR(ieee738_forced_convection(D, 0.61, 0.5 * pi, 100.0, 40.0, 0.0), 82.02372268417102, 1e-10);
    EXPECT_NEAR(ieee738_natural_convection(D, 100.0, 40.0, 0.0), 42.370660576264946, 1e-10);
    EXPECT_NEAR(ieee738_convection(D, 0.61, 0.5 * pi, 100.0, 40.0, 0.0), 82.02372268417102, 1e-10);
    EXPECT_NEAR(ieee738_radiation(D, 0.5, 100.0, 40.0), 24.406167258312006, 1e-10);
    EXPECT_EQ(ieee738_convection(D, 0.61, 0.5 * pi, 40.0, 40.0, 0.0), 0.0);
}

TEST(LineThermal, TheTermsMatchIEEE7382023sSampleCalculations)
{
    // IEEE Std 738-2023, 4.6.1 to 4.6.3: a 795 kcmil 26/7 Drake ACSR conductor (D = 28.14 mm, R = 7.283e-5 and
    // 8.688e-5 ohm/m at 25 and 75 C, emissivity and absorptivity 0.8) at 100 C, in air at 40 C at sea level with a
    // wind of 0.61 m/s across it and the sun's flux on it of 1027 W/m^2 x sin 76.2 deg. The standard prints its
    // values to the digits below and rounds its intermediate values (density 1.029, Reynolds number 865), so its
    // forced convection is 0.02 to 0.03 W/m above the unrounded one; the tolerances are one unit of its last printed
    // digit, or 0.05 W/m for the forced convection.
    const double Dd = 0.02814;
    const AirFilm a = ieee738_air(70.0, 0.0);
    EXPECT_NEAR(a.rho, 1.029, 5e-4);
    EXPECT_NEAR(a.mu, 2.043e-5, 5e-9);
    EXPECT_NEAR(a.k, 0.02945, 5e-6);
    EXPECT_NEAR(ieee738_natural_convection(Dd, 100.0, 40.0, 0.0), 42.42, 0.01);                // 4.6.1.3, q_cn
    EXPECT_NEAR(ieee738_forced_convection(Dd, 0.61, 0.5 * pi, 100.0, 40.0, 0.0), 82.10, 0.05); // q_c1 (q_c2 77.06)
    EXPECT_NEAR(ieee738_convection(Dd, 0.61, 0.5 * pi, 100.0, 40.0, 0.0), 82.10, 0.05);       // q_c = max
    EXPECT_NEAR(ieee738_radiation(Dd, 0.8, 100.0, 40.0), 39.11, 0.01);                        // 4.6.1.4, q_r
    LineThermalProps p;
    p.diameter = Dd; p.absorptivity = 0.8; p.emissivity = 0.8; p.heat_capacity = 1310.0;      // 4.6.3: 1310 J/(m C)
    p.resistance = {{7.283e-5, 8.688e-5}}; p.resistance_temperatures = {{25.0, 75.0}};
    EXPECT_NEAR(p.resistance_at(100.0), 9.391e-5, 1e-8);                                      // 4.6.1.6 (9.3905e-5)
    ThermalSettings st;
    st.solar_flux = 1027.0 * std::sin(76.2 * pi / 180.0);
    const double qs = p.absorptivity * Dd * st.solar_flux;
    EXPECT_NEAR(qs, 22.45, 0.01);                                                             // 4.6.1.5, q_s
    // 4.6.1.7: the steady-state rating at 100 C, 1025 A
    const double q_loss = ieee738_convection(Dd, 0.61, 0.5 * pi, 100.0, 40.0, 0.0) + ieee738_radiation(Dd, 0.8, 100.0, 40.0);
    EXPECT_NEAR(std::sqrt((q_loss - qs) / p.resistance_at(100.0)), 1025.0, 0.5);
    // 4.6.2: 1000 A gives 97.5 C
    p.current = 1000.0;
    EXPECT_NEAR(steady_temperature(p, st, 40.0, 0.61, 0.5 * pi, 0.0), 97.5, 0.05);
    // 4.6.3: a step from 1025 A to 1200 A heats the conductor by 0.28 C in the first 10 s and 0.27 C in the next
    // (the standard's explicit steps; backward Euler differs by under 0.005 C a step here)
    p.current = 1200.0;
    const double T1 = implicit_step(p, st, 100.0, 10.0, 40.0, 40.0, 0.61, 0.5 * pi, 0.0);
    EXPECT_NEAR(T1 - 100.0, 0.28, 0.01);
    EXPECT_NEAR(implicit_step(p, st, T1, 10.0, 40.0, 40.0, 0.61, 0.5 * pi, 0.0) - T1, 0.27, 0.01);
}

TEST(LineThermal, HotAirHeatsTheConductor)
{
    EXPECT_NEAR(ieee738_convection(D, 2.0, pi / 3.0, 30.0, 200.0, 0.0), -398.6396136296722, 1e-9);
    EXPECT_LT(ieee738_natural_convection(D, 30.0, 200.0, 0.0), 0.0);
    EXPECT_LT(ieee738_radiation(D, 0.5, 30.0, 200.0), 0.0);
}

TEST(LineThermal, TheSteadyAndImplicitTemperaturesMatchTheIndependentCalculation)
{
    LineThermalProps p = drake();
    ThermalSettings s;
    EXPECT_NEAR(steady_temperature(p, s, 40.0, 0.61, 0.5 * pi, 0.0), 92.10441064276685, 1e-9);
    EXPECT_NEAR(steady_temperature(p, s, 40.0, 0.61, 0.5 * pi, 2.0e4), 236.69028687941528, 1e-9);
    EXPECT_NEAR(implicit_step(p, s, 60.0, 0.5, 40.0, 40.0, 0.61, 0.5 * pi, 2.0e4), 60.12570335109734, 1e-9);
    EXPECT_NEAR(implicit_step(p, s, 60.0, 10.0, 40.0, 40.0, 0.61, 0.5 * pi, 2.0e4), 62.48773151328221, 1e-9);
    ThermalSettings sun;
    sun.solar_flux = 1000.0;
    EXPECT_NEAR(steady_temperature(p, sun, 40.0, 0.61, 0.5 * pi, 0.0), 100.95064979068778, 1e-9);
    // nothing heats it: it stays at the air's temperature
    p.current = 0.0;
    EXPECT_NEAR(steady_temperature(p, s, 25.0, 0.0, 0.5 * pi, 0.0), 25.0, 1e-9);
    // a long step tends to the steady state: m c_p (T - T_old) / dt = 0.023 W/m short of it at dt = 1e7 s
    // (0.0096 K below), 2.3e-5 W/m at 1e10 s
    p = drake();
    EXPECT_NEAR(implicit_step(p, s, 60.0, 1.0e10, 40.0, 40.0, 0.61, 0.5 * pi, 2.0e4), 236.69028687941528, 1e-4);
}

TEST(LineThermal, APointSourceUnderALongConductorGivesTheLineIntegral)
{
    const double H = 15.0, a = 150.0, Q = 1.0e6, chi = 0.3;
    const int n = 3001;
    std::vector<double> x(3 * n), t(3 * n, 0.0);
    for (int m = 0; m < n; ++m) {
        x[3*m] = -a + 2.0 * a * m / (n - 1); x[3*m+1] = 0.0; x[3*m+2] = H;
        t[3*m] = 1.0;
    }
    const std::vector<FireSource> src{FireSource{0.0, 0.0, 0.0, Q}};
    const std::vector<double> E = fire_irradiance(x, t, src, chi, 0.0, 0.0);
    const double h = 2.0 * a / (n - 1);
    std::vector<double> Eh(E.size());
    for (std::size_t m = 0; m < E.size(); ++m) { Eh[m] = E[m]; }
    const double integral = span_mean(Eh) * 2.0 * a;
    const double exact = chi * Q / (4.0 * pi) * 2.0 * a / (H * std::sqrt(a * a + H * H));
    EXPECT_NEAR(integral, exact, 1e-5 * exact) << "node spacing " << h << " m";
    // directly above the source: chi Q / (4 pi H^2)
    EXPECT_NEAR(E[(n - 1) / 2], chi * Q / (4.0 * pi * H * H), 1e-12 * E[(n - 1) / 2]);
}

TEST(LineThermal, AConductorAlongTheRayReceivesNothing)
{
    // the conductor's axis points at the source: it intercepts nothing
    const std::vector<double> x{0.0, 0.0, 10.0}, up{0.0, 0.0, 1.0}, across{1.0, 0.0, 0.0};
    const std::vector<FireSource> src{FireSource{0.0, 0.0, 0.0, 1.0e6}};
    EXPECT_NEAR(fire_irradiance(x, up, src, 0.3, 0.0, 0.0)[0], 0.0, 1e-12);
    const double E = fire_irradiance(x, across, src, 0.3, 0.0, 0.0)[0];
    EXPECT_NEAR(E, 0.3e6 / (4.0 * pi * 100.0), 1e-9);
    // a cutoff below the distance leaves it out, above keeps it
    EXPECT_EQ(fire_irradiance(x, across, src, 0.3, 9.9, 0.0)[0], 0.0);
    EXPECT_EQ(fire_irradiance(x, across, src, 0.3, 10.1, 0.0)[0], E);
    // the floor on R^2
    EXPECT_NEAR(fire_irradiance(x, across, src, 0.3, 0.0, 400.0)[0], 0.3e6 / (4.0 * pi * 400.0), 1e-9);
}

TEST(LineThermal, TheSpanHelpersAreTrapezoidAndCentralDifferences)
{
    EXPECT_DOUBLE_EQ(span_mean({1.0, 2.0, 3.0, 10.0}), (0.5 + 2.0 + 3.0 + 5.0) / 3.0);
    const std::vector<double> x{0.0, 0.0, 0.0, 3.0, 4.0, 0.0, 6.0, 8.0, 0.0};
    const std::vector<double> t = span_tangents(x);
    for (int m = 0; m < 3; ++m) {
        EXPECT_NEAR(t[3*m], 0.6, 1e-15); EXPECT_NEAR(t[3*m+1], 0.8, 1e-15); EXPECT_EQ(t[3*m+2], 0.0);
    }
}

TEST(LineThermal, FireSourcesAreTheBurningCellsInOneOrder)
{
    const amrex::Box dom(amrex::IntVect(0, 0, 0), amrex::IntVect(15, 15, 0));
    const amrex::RealBox rb({1000.0, -500.0, 0.0}, {1160.0, -180.0, 10.0});   // cells of 10 by 20 m
    const amrex::Geometry geom(dom, rb, 0, {0, 0, 0});
    amrex::BoxArray ba(dom);
    ba.maxSize(4);
    const amrex::DistributionMapping dm(ba);
    amrex::MultiFab q(ba, dm, 1, 0);
    fill_three_burning_cells(q);
    const StructureFire fire{geom, 0, 0.0, &q, nullptr, [] () { return amrex::Real(-1.0); }};
    const auto all = gather_fire_sources(fire, {{1000.0, -500.0, 0.0}}, {{1001.0, -499.0, 1.0}}, -1.0);
    ASSERT_EQ(all.size(), 3u);
    EXPECT_EQ(all[0].x, 1025.0); EXPECT_EQ(all[0].y, -430.0); EXPECT_EQ(all[0].Q, 2.0e7);
    EXPECT_EQ(all[1].x, 1125.0); EXPECT_EQ(all[1].y, -430.0); EXPECT_EQ(all[1].Q, 2.0e7);
    EXPECT_EQ(all[2].x, 1055.0); EXPECT_EQ(all[2].y, -210.0); EXPECT_EQ(all[2].Q, 4.0e7);
    // within 70 m of a node box at (1000..1010, -500..-490): only (1025, -430)
    const auto near = gather_fire_sources(fire, {{1000.0, -500.0, 0.0}}, {{1010.0, -490.0, 0.0}}, 70.0);
    ASSERT_EQ(near.size(), 1u);
    EXPECT_EQ(near[0].x, 1025.0);
    // periodic in x: the reach does not cut in x, so (1125, -430) comes back too
    const auto wrapped = gather_fire_sources(fire, {{1000.0, -500.0, 0.0}}, {{1010.0, -490.0, 0.0}}, 70.0, {{160.0, 0.0}});
    ASSERT_EQ(wrapped.size(), 2u);
    EXPECT_EQ(wrapped[1].x, 1125.0);
}

TEST(LineThermal, AHeatReleaseThatIsNotFiniteIsRefused)
{
    const amrex::Box dom(amrex::IntVect(0, 0, 0), amrex::IntVect(15, 15, 0));
    const amrex::RealBox rb({0.0, 0.0, 0.0}, {160.0, 160.0, 10.0});
    const amrex::Geometry geom(dom, rb, 0, {0, 0, 0});
    const amrex::BoxArray ba(dom);
    const amrex::DistributionMapping dm(ba);
    amrex::MultiFab q(ba, dm, 1, 0);
    const StructureFire fire{geom, 0, 0.0, &q, nullptr, [] () { return amrex::Real(-1.0); }};
    const amrex::Box cell(amrex::IntVect(9, 4, 0), amrex::IntVect(9, 4, 0));
    for (const amrex::Real bad : {std::numeric_limits<amrex::Real>::quiet_NaN(), std::numeric_limits<amrex::Real>::infinity()}) {
        q.setVal(0.0);
        q.setVal(bad, cell, 0, 1);
        const std::string msg = erf_gtest::abort_message([&] { gather_fire_sources(fire, {{0.0, 0.0, 0.0}}, {{1.0, 1.0, 1.0}}, -1.0); });
        EXPECT_NE(msg.find("heat release is not finite in fire cell (9, 4)"), std::string::npos) << msg;
    }
}

TEST(LineThermal, APeriodicSourceIsSeenAcrossTheSeam)
{
    // a node at x = 995 m and a source at x = 5 m of a 1000 m periodic domain are 10 m apart
    const std::vector<double> x{995.0, 0.0, 0.0}, across{0.0, 1.0, 0.0};
    const std::vector<FireSource> src{FireSource{5.0, 0.0, 0.0, 1.0e6}};
    EXPECT_NEAR(fire_irradiance(x, across, src, 0.3, 0.0, 0.0, {{1000.0, 0.0}})[0], 0.3e6 / (4.0 * pi * 100.0), 1e-9);
    EXPECT_NEAR(fire_irradiance(x, across, src, 0.3, 0.0, 0.0)[0], 0.3e6 / (4.0 * pi * 990.0 * 990.0), 1e-12);
    // the cutoff applies to the nearest image
    EXPECT_GT(fire_irradiance(x, across, src, 0.3, 20.0, 0.0, {{1000.0, 0.0}})[0], 0.0);
}

TEST(LineThermal, TheConductorRadiatesToItsSurroundingsNotToThePlume)
{
    // a conductor at 100 C in plume air at 500 C: radiating to the plume would add 873 W/m
    const LineThermalProps p = drake();
    const ThermalSettings s;
    EXPECT_NEAR(heat_gain(p, s, 100.0, 500.0, 500.0, 2.0, 0.5 * pi, 0.0), 1946.7676676931278, 1e-9);
    EXPECT_NEAR(heat_gain(p, s, 100.0, 500.0, 26.7, 2.0, 0.5 * pi, 0.0), 1074.0204485781014, 1e-9);
    EXPECT_NEAR(implicit_step(p, s, 60.0, 1.0, 500.0, 26.7, 2.0, 0.5 * pi, 0.0), 60.89869479016551, 1e-9);
}

TEST(LineThermal, EveryKeyIsRangeChecked)
{
    const ThermalSettings ok;
    EXPECT_EQ(LineThermal::check(ok, "S1", drake()), "");
    auto with = [] (auto f) { ThermalSettings s; f(s); return LineThermal::check(s, "S1", drake()); };
    auto prop = [] (auto f) { LineThermalProps p = drake(); f(p); return LineThermal::check(ThermalSettings{}, "S1", p); };
    EXPECT_NE(with([] (ThermalSettings& s) { s.radiative_fraction_given = true; s.radiative_fraction = 0.0; }).find("radiative_fraction"), std::string::npos);
    EXPECT_NE(with([] (ThermalSettings& s) { s.radiative_fraction_given = true; s.radiative_fraction = 1.5; }).find("radiative_fraction"), std::string::npos);
    EXPECT_NE(with([] (ThermalSettings& s) { s.source_height = -1.0; }).find("source_height"), std::string::npos);
    EXPECT_NE(with([] (ThermalSettings& s) { s.cutoff_radius = -1.0; }).find("cutoff_radius"), std::string::npos);
    EXPECT_NE(with([] (ThermalSettings& s) { s.elevation = 1.0e4; }).find("elevation"), std::string::npos);
    EXPECT_NE(with([] (ThermalSettings& s) { s.solar_flux = -1.0; }).find("solar_flux"), std::string::npos);
    for (const double bad : {-0.1, 3600.5, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
        EXPECT_NE(with([bad] (ThermalSettings& s) { s.surroundings_rate = bad; }).find("conductors.thermal.surroundings_rate"), std::string::npos) << bad;
    }
    EXPECT_EQ(with([] (ThermalSettings& s) { s.surroundings_rate = 0.0; }), "");
    EXPECT_EQ(with([] (ThermalSettings& s) { s.surroundings_rate = 3600.0; }), "");
    EXPECT_EQ(ThermalSettings{}.surroundings_rate, 5.0);
    EXPECT_NE(prop([] (LineThermalProps& p) { p.absorptivity = 1.1; }).find("conductors.S1.absorptivity"), std::string::npos);
    EXPECT_NE(prop([] (LineThermalProps& p) { p.emissivity = -0.1; }).find("conductors.S1.emissivity"), std::string::npos);
    EXPECT_NE(prop([] (LineThermalProps& p) { p.heat_capacity = 0.0; }).find("conductors.S1.heat_capacity"), std::string::npos);
    EXPECT_NE(prop([] (LineThermalProps& p) { p.thermal_expansion = 1.0e-3; }).find("conductors.S1.thermal_expansion"), std::string::npos);
    EXPECT_NE(prop([] (LineThermalProps& p) { p.current = -1.0; }).find("conductors.S1.current"), std::string::npos);
    EXPECT_NE(prop([] (LineThermalProps& p) { p.resistance = {{0.0, 1.0e-4}}; }).find("conductors.S1.resistance"), std::string::npos);
    EXPECT_NE(prop([] (LineThermalProps& p) { p.resistance_temperatures = {{75.0, 25.0}}; }).find("resistance_temperatures"), std::string::npos);
    // resistance_temperatures is checked with no current too
    EXPECT_NE(prop([] (LineThermalProps& p) { p.current = 0.0; p.resistance_temperatures = {{75.0, 25.0}}; }).find("resistance_temperatures"), std::string::npos);
    // a resistance line that turns negative inside the solver's range
    EXPECT_NE(prop([] (LineThermalProps& p) { p.resistance = {{1.0e-5, 9.0e-5}}; }).find("must stay positive"), std::string::npos);
    EXPECT_NE(with([] (ThermalSettings& s) { s.reference_temperature_given = true; s.reference_temperature = 400.0; }).find("reference_temperature"), std::string::npos);
    // no current: the resistance is not needed
    EXPECT_EQ(prop([] (LineThermalProps& p) { p.current = 0.0; p.resistance = {{0.0, 0.0}}; }), "");
    // the ratings' limit, and the resistance they need without a current
    for (const double bad : {-1.0, 300.5, std::numeric_limits<double>::quiet_NaN()}) {
        EXPECT_NE(prop([bad] (LineThermalProps& p) { p.max_operating_temperature_given = true; p.max_operating_temperature = bad; })
                      .find("conductors.S1.max_operating_temperature"), std::string::npos) << bad;
    }
    EXPECT_NE(prop([] (LineThermalProps& p) { p.max_operating_temperature_given = true; p.max_operating_temperature = 100.0;
                                              p.current = 0.0; p.resistance = {{0.0, 0.0}}; }).find("conductors.S1.resistance"), std::string::npos);
    EXPECT_EQ(prop([] (LineThermalProps& p) { p.max_operating_temperature_given = true; p.max_operating_temperature = 100.0; p.current = 0.0; }), "");
    EXPECT_NE(prop([] (LineThermalProps& p) { p.heat_capacity = std::numeric_limits<double>::quiet_NaN(); }).find("heat_capacity"), std::string::npos);
}

TEST(LineThermal, TheSpansLengthFollowsItsMeanTemperatureAndSurvivesARestart)
{
    ConductorInputs in;
    in.air_density = 1.2;
    in.diagnostics_dir = (scratch() / "span").string();
    std::filesystem::create_directories(in.diagnostics_dir);
    LineInputs s;
    s.name = "S1";
    s.end_a = {{100.0, 500.0, 30.0}};
    s.end_b = {{400.0, 500.0, 30.0}};
    s.lengths = {301.5}; s.diameter = D; s.mass_per_length = 1.628; s.axial_stiffness = 3.0e7;
    s.output_root = in.diagnostics_dir + "/S1";
    std::vector<std::unique_ptr<ConductorLine>> lines;
    lines.push_back(std::make_unique<ConductorLine>(s, in, 9.81, in.diagnostics_dir + "/S1.moordyn.txt"));
    const unsigned nn = lines[0]->num_nodes();
    const std::vector<std::vector<amrex::Real>> wind{std::vector<amrex::Real>(3 * lines[0]->num_kinematics_points(), 0.0)};
    const std::vector<std::vector<double>> air{std::vector<double>(nn, 30.0)};
    // a source of 1 GW under the middle: about 5 K there over the four steps, a tenth of that on the span's mean
    const std::vector<FireSource> fire{FireSource{250.0, 500.0, 2.0, 1.0e9}};

    ThermalSettings ts;
    {
        LineThermal no_fraction(ts, {"S1"}, {drake()}, in.diagnostics_dir);
        auto lines_copy = std::move(lines);
        const std::string msg = erf_gtest::abort_message([&] { no_fraction.advance(0.0, 1.0, lines_copy, wind, air, fire, 0.0, {{0.0, 0.0}}, true); });
        EXPECT_NE(msg.find("radiative_fraction is needed"), std::string::npos) << msg;
        lines = std::move(lines_copy);
    }
    ts.radiative_fraction = 0.3;
    ts.radiative_fraction_given = true;
    LineThermal th(ts, {"S1"}, {drake()}, in.diagnostics_dir);
    const double L0 = lines[0]->span_unstretched_length(0);
    for (int n = 0; n < 4; ++n) { th.advance(n * 1.0, 1.0, lines, wind, air, fire, 0.0, {{0.0, 0.0}}, true); }
    EXPECT_EQ(th.span_reference_length(0, 0), L0);
    EXPECT_NEAR(th.span_reference_temperature(0, 0), steady_temperature(drake(), ts, 30.0, 0.0, 0.5 * pi, 0.0), 1e-9);
    const double Tbar = th.span_temperature(0, 0);
    EXPECT_GT(Tbar, th.span_reference_temperature(0, 0) + 0.1) << "the fire heats the span";
    EXPECT_GT(th.temperature(0, nn / 2), th.temperature(0, 1)) << "the middle, over the source, is hottest";
    EXPECT_DOUBLE_EQ(lines[0]->span_unstretched_length(0), L0 * (1.0 + 1.93e-5 * (Tbar - th.span_reference_temperature(0, 0))));

    // the checkpoint: the temperatures to the bit, and the length set again
    const std::string chk = (scratch() / "chk").string();
    std::filesystem::create_directories(chk);
    th.write_checkpoint(chk);
    lines[0]->set_span_unstretched_length(0, L0);
    LineThermal back(ts, {"S1"}, {drake()}, in.diagnostics_dir);
    back.restore(chk, lines);
    ASSERT_TRUE(back.started());
    for (unsigned m = 0; m < nn; ++m) {
        EXPECT_EQ(back.temperature(0, m), th.temperature(0, m)) << "node " << m;
        EXPECT_EQ(back.surroundings_temperature(0, m), 30.0) << "node " << m;
    }
    EXPECT_EQ(back.span_temperature(0, 0), Tbar);
    EXPECT_EQ(lines[0]->span_unstretched_length(0), L0 * (1.0 + 1.93e-5 * (Tbar - th.span_reference_temperature(0, 0))));
    // a checkpoint of other lines is refused
    LineThermal other(ts, {"S2"}, {drake()}, in.diagnostics_dir);
    EXPECT_NE(erf_gtest::abort_message([&] { other.restore(chk, lines); }).find("does not match line S2"), std::string::npos);
}

TEST(LineThermal, ARestartKeepsTheReferenceTemperature)
{
    ConductorInputs in;
    in.air_density = 1.2;
    in.diagnostics_dir = (scratch() / "reference").string();
    std::filesystem::create_directories(in.diagnostics_dir);
    LineInputs s;
    s.name = "R1";
    s.end_a = {{100.0, 500.0, 30.0}};
    s.end_b = {{400.0, 500.0, 30.0}};
    s.lengths = {301.5}; s.diameter = D; s.mass_per_length = 1.628; s.axial_stiffness = 3.0e7;
    s.output_root = in.diagnostics_dir + "/R1";
    std::vector<std::unique_ptr<ConductorLine>> lines;
    lines.push_back(std::make_unique<ConductorLine>(s, in, 9.81, in.diagnostics_dir + "/R1.moordyn.txt"));
    const std::vector<std::vector<amrex::Real>> calm{std::vector<amrex::Real>(3 * lines[0]->num_kinematics_points(), 0.0)};
    const std::vector<std::vector<double>> air{std::vector<double>(lines[0]->num_nodes(), 30.0)};
    ThermalSettings ts;
    ts.reference_temperature = 15.1;
    ts.reference_temperature_given = true;
    LineThermal th(ts, {"R1"}, {drake()}, in.diagnostics_dir);
    th.advance(0.0, 1.0, lines, calm, air, {}, 0.0, {{0.0, 0.0}}, false);
    EXPECT_DOUBLE_EQ(th.span_thermal_strain(0, 0), 1.93e-5 * (th.span_temperature(0, 0) - 15.1));
    const double L = lines[0]->span_unstretched_length(0);
    const std::string chk = (scratch() / "chk_reference").string();
    std::filesystem::create_directories(chk);
    th.write_checkpoint(chk);
    for (const bool given : {true, false}) {
        ThermalSettings same = ts;
        same.reference_temperature_given = given;
        LineThermal back(same, {"R1"}, {drake()}, in.diagnostics_dir);
        EXPECT_EQ(erf_gtest::abort_message([&] { back.restore(chk, lines); }), "") << given;
        EXPECT_EQ(back.span_reference_temperature(0, 0), 15.1);
        EXPECT_EQ(lines[0]->span_unstretched_length(0), L);
    }
    ts.reference_temperature = 60.0;
    LineThermal other(ts, {"R1"}, {drake()}, in.diagnostics_dir);
    const std::string msg = erf_gtest::abort_message([&] { other.restore(chk, lines); });
    EXPECT_NE(msg.find("conductors.thermal.reference_temperature = 60 C"), std::string::npos) << msg;
    EXPECT_NE(msg.find("holds 15.1 C for span 1 of line R1"), std::string::npos) << msg;
#ifdef ERF_GTEST_HAS_FULL_DISK
    std::string full;
    {
        const erf_gtest::FullDisk disk;
        ASSERT_TRUE(disk.on());
        full = erf_gtest::abort_message([&] { th.write_checkpoint(chk); });
    }
    EXPECT_NE(full.find("cannot write the conductor checkpoint"), std::string::npos) << full;
#endif
}

TEST(LineThermal, TheWindsAngleToTheSpanAndTheReferenceTemperatureAreUsed)
{
    ConductorInputs in;
    in.air_density = 1.2;
    in.diagnostics_dir = (scratch() / "wind").string();
    std::filesystem::create_directories(in.diagnostics_dir);
    LineInputs s;
    s.name = "W1";
    s.end_a = {{100.0, 500.0, 30.0}};
    s.end_b = {{400.0, 500.0, 30.0}};
    s.lengths = {301.5}; s.diameter = D; s.mass_per_length = 1.628; s.axial_stiffness = 3.0e7;
    s.output_root = in.diagnostics_dir + "/W1";
    std::vector<std::unique_ptr<ConductorLine>> lines;
    lines.push_back(std::make_unique<ConductorLine>(s, in, 9.81, in.diagnostics_dir + "/W1.moordyn.txt"));
    const unsigned nn = lines[0]->num_nodes(), nk = lines[0]->num_kinematics_points();
    const std::vector<std::vector<double>> air{std::vector<double>(nn, 30.0)};
    // the span runs along x: a 3 m/s wind along x is at 0 to its middle, along y at 90 degrees
    // (pins from check_fire_heating.py: 83.63022336977076 C along, 51.69250070242272 C across)
    const double along = 83.63022336977076, across = 51.69250070242272;
    for (int d = 0; d < 2; ++d) {
        std::vector<std::vector<amrex::Real>> wind{std::vector<amrex::Real>(3 * nk, 0.0)};
        for (unsigned m = 0; m < nk; ++m) { wind[0][3*m+d] = 3.0; }
        ThermalSettings ts;
        LineThermal th(ts, {"W1"}, {drake()}, in.diagnostics_dir);
        th.advance(0.0, 1.0e-6, lines, wind, air, {}, 0.0, {{0.0, 0.0}}, false);
        const double want = (d == 0) ? along : across;
        // a step of 1e-6 s from the steady state stays there. 1e-5 K: with MoorDyn-C (not the stub) the initial
        // shape is not exactly symmetric, so the middle node's axis is off the wind by about 1e-5 rad, which moves
        // K_angle near 0 and the temperature by 3e-6 K; along and across differ by 32 K
        EXPECT_NEAR(th.temperature(0, nn / 2), want, 1e-5) << (d == 0 ? "along" : "across");
    }
    // reference_temperature: the input length belongs to 20 C, so the span starts lengthened by its steady
    // temperature's excess over it
    ThermalSettings ts;
    ts.reference_temperature = 20.0;
    ts.reference_temperature_given = true;
    LineThermal th(ts, {"W1"}, {drake()}, in.diagnostics_dir);
    const double L0 = lines[0]->span_unstretched_length(0);
    std::vector<std::vector<amrex::Real>> calm{std::vector<amrex::Real>(3 * nk, 0.0)};
    th.advance(0.0, 1.0, lines, calm, air, {}, 0.0, {{0.0, 0.0}}, false);
    EXPECT_EQ(th.span_reference_temperature(0, 0), 20.0);
    EXPECT_DOUBLE_EQ(lines[0]->span_unstretched_length(0), L0 * (1.0 + 1.93e-5 * (th.span_temperature(0, 0) - 20.0)));
    EXPECT_GT(lines[0]->span_unstretched_length(0), L0 + 0.1) << "about 90 K above 20 C: 0.5 m longer";
    // a line named thermal is refused
    EXPECT_NE(erf_gtest::abort_message([&] { LineThermal bad(ts, {"thermal"}, {drake()}, in.diagnostics_dir); }).find("named 'thermal'"),
              std::string::npos);
}

TEST(LineThermal, TheSurroundingsFollowTheAirByAtMostTheRate)
{
    // T_s, T_a, rate [K/h], dt [s]: 5 K/h over an hour reaches 5 K, over 12 min 1 K
    EXPECT_DOUBLE_EQ(follow_ambient(10.0, 40.0, 5.0, 3600.0), 15.0);
    EXPECT_DOUBLE_EQ(follow_ambient(40.0, 10.0, 5.0, 3600.0), 35.0);
    EXPECT_DOUBLE_EQ(follow_ambient(10.0, 40.0, 5.0, 720.0), 11.0);
    EXPECT_DOUBLE_EQ(follow_ambient(10.0, 500.0, 3600.0, 1.0), 11.0);
    // air within reach is taken as it is, to the bit
    EXPECT_EQ(follow_ambient(10.0, 12.3, 5.0, 3600.0), 12.3);
    EXPECT_EQ(follow_ambient(10.0, 15.0, 5.0, 3600.0), 15.0);
    EXPECT_EQ(follow_ambient(10.0, 7.7, 5.0, 3600.0), 7.7);
    EXPECT_EQ(follow_ambient(10.0, 10.0, 5.0, 3600.0), 10.0);
    // a rate of 0 keeps the surroundings
    EXPECT_EQ(follow_ambient(10.0, 40.0, 0.0, 3600.0), 10.0);
    EXPECT_EQ(follow_ambient(10.0, -40.0, 0.0, 1.0e9), 10.0);
}

TEST(LineThermal, TheSurroundingsFollowADayThatWarms)
{
    ConductorInputs in;
    in.air_density = 1.2;
    in.diagnostics_dir = (scratch() / "day").string();
    std::filesystem::create_directories(in.diagnostics_dir);
    LineInputs s;
    s.name = "D1";
    s.end_a = {{100.0, 500.0, 30.0}};
    s.end_b = {{400.0, 500.0, 30.0}};
    s.lengths = {301.5}; s.diameter = D; s.mass_per_length = 1.628; s.axial_stiffness = 3.0e7;
    s.output_root = in.diagnostics_dir + "/D1";
    std::vector<std::unique_ptr<ConductorLine>> lines;
    lines.push_back(std::make_unique<ConductorLine>(s, in, 9.81, in.diagnostics_dir + "/D1.moordyn.txt"));
    const unsigned nn = lines[0]->num_nodes(), nk = lines[0]->num_kinematics_points();
    // 0.61 m/s across the span (V: the value the model sees, which a single-precision Real rounds)
    std::vector<std::vector<amrex::Real>> wind{std::vector<amrex::Real>(3 * nk, 0.0)};
    for (unsigned m = 0; m < nk; ++m) { wind[0][3*m+1] = amrex::Real(0.61); }
    const double V = static_cast<double>(amrex::Real(0.61));
    const double tol = (sizeof(amrex::Real) == 8) ? 1e-6 : 1e-3;
    LineThermalProps p = drake();
    p.max_operating_temperature = 100.0;
    p.max_operating_temperature_given = true;
    const ThermalSettings follow;                    // 5 K/h
    ThermalSettings keep;
    keep.surroundings_rate = 0.0;
    LineThermal th(follow, {"D1"}, {p}, in.diagnostics_dir), th0(keep, {"D1"}, {p}, in.diagnostics_dir);
    auto air = [nn] (double T) { return std::vector<std::vector<double>>{std::vector<double>(nn, T)}; };
    // the air warms from 10 to 40 C by 1 K every 15 min (4 K/h): the surroundings are the air's at every step
    const double dt = 900.0;
    const std::string chk = (scratch() / "day_chk").string();
    std::filesystem::create_directories(chk);
    std::unique_ptr<LineThermal> back;
    for (int n = 0; n <= 30; ++n) {
        const double Ta = 10.0 + n;
        th.advance(n * dt, dt, lines, wind, air(Ta), {}, 0.0, {{0.0, 0.0}}, false);
        th0.advance(n * dt, dt, lines, wind, air(Ta), {}, 0.0, {{0.0, 0.0}}, false);
        if (back) { back->advance(n * dt, dt, lines, wind, air(Ta), {}, 0.0, {{0.0, 0.0}}, false); }
        for (unsigned m = 0; m < nn; ++m) {
            ASSERT_EQ(th.surroundings_temperature(0, m), Ta) << "step " << n << ", node " << m;
            ASSERT_EQ(th0.surroundings_temperature(0, m), 10.0) << "step " << n << ", node " << m;
        }
        // a restart half way carries the surroundings on
        if (n == 12) {
            th.write_checkpoint(chk);
            back = std::make_unique<LineThermal>(follow, std::vector<std::string>{"D1"}, std::vector<LineThermalProps>{p}, in.diagnostics_dir);
            back->restore(chk, lines);
            ASSERT_TRUE(back->started());
        }
    }
    // the rating at 40 C is that of a run started at 40 C (independent: T_max 100, T_a 40, T_s 40, 0.61 m/s across);
    // with the first step's surroundings (T_s 10) it is 39 A higher
    EXPECT_NEAR(th.span_rating(0, 0, false, lines).current, 1064.6024174553754, tol);
    EXPECT_NEAR(th0.span_rating(0, 0, false, lines).current, 1103.7059125541296, tol);
    LineThermal at40(follow, {"D1"}, {p}, in.diagnostics_dir);
    at40.advance(0.0, dt, lines, wind, air(40.0), {}, 0.0, {{0.0, 0.0}}, false);
    EXPECT_EQ(th.span_rating(0, 0, false, lines).current, at40.span_rating(0, 0, false, lines).current);
    for (unsigned m = 0; m < nn; ++m) {
        EXPECT_EQ(back->surroundings_temperature(0, m), th.surroundings_temperature(0, m)) << m;
        EXPECT_EQ(back->temperature(0, m), th.temperature(0, m)) << m;
    }
    // a front: 20 K colder within one step. The surroundings come down by 5 K/h x 15 min and the rating is that of
    // T_a 20, T_s 38.75
    const double T_before = th.temperature(0, nn / 2);
    th.advance(31 * dt, dt, lines, wind, air(20.0), {}, 0.0, {{0.0, 0.0}}, false);
    back->advance(31 * dt, dt, lines, wind, air(20.0), {}, 0.0, {{0.0, 0.0}}, false);
    for (unsigned m = 0; m < nn; ++m) {
        EXPECT_DOUBLE_EQ(th.surroundings_temperature(0, m), 38.75) << m;
        EXPECT_EQ(back->surroundings_temperature(0, m), th.surroundings_temperature(0, m)) << m;
        EXPECT_EQ(back->temperature(0, m), th.temperature(0, m)) << m;
    }
    EXPECT_NEAR(th.span_rating(0, 0, false, lines).current, 1195.6277743705239, tol);
    EXPECT_NEAR(th.temperature(0, nn / 2), implicit_step(p, follow, T_before, dt, 20.0, 38.75, V, 0.5 * pi, 0.0), 1e-9);
    // a restart now, with the surroundings 18.75 K above the air: they are restored, not taken from the air again
    const std::string chk2 = (scratch() / "day_chk2").string();
    std::filesystem::create_directories(chk2);
    th.write_checkpoint(chk2);
    LineThermal late(follow, {"D1"}, {p}, in.diagnostics_dir);
    late.restore(chk2, lines);
    EXPECT_EQ(late.surroundings_temperature(0, nn / 2), 38.75);
    th.advance(32 * dt, dt, lines, wind, air(20.0), {}, 0.0, {{0.0, 0.0}}, false);
    late.advance(32 * dt, dt, lines, wind, air(20.0), {}, 0.0, {{0.0, 0.0}}, false);
    for (unsigned m = 0; m < nn; ++m) {
        EXPECT_DOUBLE_EQ(th.surroundings_temperature(0, m), 37.5) << m;
        EXPECT_EQ(late.surroundings_temperature(0, m), th.surroundings_temperature(0, m)) << m;
        EXPECT_EQ(late.temperature(0, m), th.temperature(0, m)) << m;
    }
}

TEST(LineThermal, AStepInPlumeAirLeavesTheSurroundingsNearTheAmbientAir)
{
    ConductorInputs in;
    in.air_density = 1.2;
    in.diagnostics_dir = (scratch() / "plume").string();
    std::filesystem::create_directories(in.diagnostics_dir);
    LineInputs s;
    s.name = "P1";
    s.end_a = {{100.0, 500.0, 30.0}};
    s.end_b = {{400.0, 500.0, 30.0}};
    s.lengths = {301.5}; s.diameter = D; s.mass_per_length = 1.628; s.axial_stiffness = 3.0e7;
    s.output_root = in.diagnostics_dir + "/P1";
    std::vector<std::unique_ptr<ConductorLine>> lines;
    lines.push_back(std::make_unique<ConductorLine>(s, in, 9.81, in.diagnostics_dir + "/P1.moordyn.txt"));
    const unsigned nn = lines[0]->num_nodes(), nk = lines[0]->num_kinematics_points();
    const std::vector<std::vector<amrex::Real>> calm{std::vector<amrex::Real>(3 * nk, 0.0)};
    const ThermalSettings ts;                        // 5 K/h
    ThermalSettings keep;
    keep.surroundings_rate = 0.0;
    LineThermal th(ts, {"P1"}, {drake()}, in.diagnostics_dir), th0(keep, {"P1"}, {drake()}, in.diagnostics_dir);
    th.advance(0.0, 1.0, lines, calm, {std::vector<double>(nn, 30.0)}, {}, 0.0, {{0.0, 0.0}}, false);
    th0.advance(0.0, 1.0, lines, calm, {std::vector<double>(nn, 30.0)}, {}, 0.0, {{0.0, 0.0}}, false);
    const double T1 = th.temperature(0, nn / 2);
    EXPECT_EQ(th0.temperature(0, nn / 2), T1);
    // the plume arrives and stays 10 min: the air at the node is 500 C, the surroundings move by 5 K/h x 10 min
    th.advance(1.0, 600.0, lines, calm, {std::vector<double>(nn, 500.0)}, {}, 0.0, {{0.0, 0.0}}, false);
    const double Ts = 30.0 + 5.0 / 6.0;
    EXPECT_DOUBLE_EQ(th.surroundings_temperature(0, nn / 2), Ts);
    EXPECT_NEAR(th.temperature(0, nn / 2), implicit_step(drake(), ts, T1, 600.0, 500.0, Ts, 0.0, 0.5 * pi, 0.0), 1e-9);
    EXPECT_GT(std::abs(th.temperature(0, nn / 2) - implicit_step(drake(), ts, T1, 600.0, 500.0, 500.0, 0.0, 0.5 * pi, 0.0)), 0.1)
        << "radiating to the plume air would differ";
    // the plume leaves: the surroundings return to the air's 30 C within the next 10 min
    th.advance(601.0, 600.0, lines, calm, {std::vector<double>(nn, 30.0)}, {}, 0.0, {{0.0, 0.0}}, false);
    EXPECT_EQ(th.surroundings_temperature(0, nn / 2), 30.0);
    // surroundings_rate = 0: the surroundings stay at the first step's 30 C
    th0.advance(1.0, 1.0, lines, calm, {std::vector<double>(nn, 500.0)}, {}, 0.0, {{0.0, 0.0}}, false);
    EXPECT_EQ(th0.surroundings_temperature(0, nn / 2), 30.0);
    EXPECT_NEAR(th0.temperature(0, nn / 2), implicit_step(drake(), keep, T1, 1.0, 500.0, 30.0, 0.0, 0.5 * pi, 0.0), 1e-12);
    EXPECT_GT(std::abs(th0.temperature(0, nn / 2) - implicit_step(drake(), keep, T1, 1.0, 500.0, 500.0, 0.0, 0.5 * pi, 0.0)), 0.1)
        << "radiating to the plume air would differ";
}

TEST(LineThermal, AFirstStepInPlumeAirIsNamed)
{
    // the note: nothing for air within 20 K, the hottest node and both temperatures beyond it
    const std::vector<std::string> names{"A", "B"};
    EXPECT_EQ(first_step_air_note({{30.0, 31.0}, {29.0}}, names, "node"), "");
    EXPECT_EQ(first_step_air_note({{30.0, 50.0}, {40.0}}, names, "node"), "") << "20 K is within the spread";
    EXPECT_EQ(first_step_air_note({}, {}, "node"), "");
    const std::string note = first_step_air_note({{30.0, 31.0}, {29.0, 500.0, 60.0}}, names, "member");
    EXPECT_NE(note.find("the first step's air is 500 C at member 1 of B and 29 C at the coldest member"), std::string::npos) << note;
    EXPECT_NE(note.find("conductors.thermal.surroundings_rate"), std::string::npos) << note;
    EXPECT_NE(first_step_air_note({{30.0, 50.5}}, {"A"}, "node").find("50.5 C at node 1 of A"), std::string::npos);
    EXPECT_NE(note.find("before the fire reaches the lines"), std::string::npos) << note;
    // with the entries' ids the sentence names the id, as the logs do, and the towers' advice names the towers
    const std::string by_id = first_step_air_note({{30.0, 31.0}, {29.0, 500.0, 60.0}}, names, "member", {{7, 8}, {11, 12, 13}}, "towers");
    EXPECT_NE(by_id.find("500 C at member 12 of B and"), std::string::npos) << by_id;
    EXPECT_NE(by_id.find("before the fire reaches the towers"), std::string::npos) << by_id;
    // ids that do not cover the entry leave its index
    EXPECT_NE(first_step_air_note({{30.0, 31.0}, {29.0, 500.0}}, names, "member", {{7, 8}}).find("member 1 of B"), std::string::npos);

    // the conductor model prints it on a first step with a node in a plume, and not otherwise
    ConductorInputs in;
    in.air_density = 1.2;
    in.diagnostics_dir = (scratch() / "plume_start").string();
    std::filesystem::create_directories(in.diagnostics_dir);
    LineInputs s;
    s.name = "P1";
    s.end_a = {{100.0, 500.0, 30.0}};
    s.end_b = {{400.0, 500.0, 30.0}};
    s.lengths = {301.5}; s.diameter = D; s.mass_per_length = 1.628; s.axial_stiffness = 3.0e7;
    s.output_root = in.diagnostics_dir + "/P1";
    std::vector<std::unique_ptr<ConductorLine>> lines;
    lines.push_back(std::make_unique<ConductorLine>(s, in, 9.81, in.diagnostics_dir + "/P1.moordyn.txt"));
    const unsigned nn = lines[0]->num_nodes(), nk = lines[0]->num_kinematics_points();
    const std::vector<std::vector<amrex::Real>> calm{std::vector<amrex::Real>(3 * nk, 0.0)};
    auto first_step = [&] (const std::vector<double>& air) {
        LineThermal th(ThermalSettings{}, {"P1"}, {drake()}, in.diagnostics_dir);
        testing::internal::CaptureStdout();
        th.advance(0.0, 1.0, lines, calm, {air}, {}, 0.0, {{0.0, 0.0}}, false);
        // the surroundings do start in the plume: the note says what the model does
        EXPECT_EQ(th.surroundings_temperature(0, 2), air[2]);
        return testing::internal::GetCapturedStdout();
    };
    std::vector<double> air(nn, 30.0);
    EXPECT_EQ(first_step(air).find("WARNING"), std::string::npos);
    air[2] = 500.0;
    const std::string out = first_step(air);
    if (amrex::ParallelDescriptor::IOProcessor()) {
        EXPECT_NE(out.find("conductors: WARNING: the first step's air is 500 C at node 2 of P1 and 30 C at the coldest node"), std::string::npos) << out;
    }
}

TEST(LineThermal, TheRatingMatchesTheIndependentCalculation)
{
    const LineThermalProps p = drake();
    const ThermalSettings s;
    const double h = 0.5 * pi;
    // IEEE Std 738-2023 4.6.1.7: 1025 A for the Drake conductor at 100 C
    LineThermalProps q = p;
    q.diameter = 0.02814; q.absorptivity = 0.8; q.emissivity = 0.8;
    ThermalSettings st;
    st.solar_flux = 1027.0 * std::sin(76.2 * pi / 180.0);
    EXPECT_NEAR(steady_rating(q, st, 100.0, 40.0, 40.0, 0.61, h, 0.0), 1025.4007247230238, 1e-8);
    // T_max, T_a, T_s, V, phi, E_fire
    EXPECT_NEAR(steady_rating(p, s, 100.0, 40.0, 40.0, 0.61, h, 0.0), 1064.6024174553754, 1e-8);
    EXPECT_NEAR(steady_rating(p, s, 100.0, 30.0, 30.0, 2.0, pi / 6.0, 0.0), 1320.980654597831, 1e-8);
    EXPECT_NEAR(steady_rating(p, s, 100.0, 30.0, 30.0, 3.0, 0.0, 0.0), 1121.8497216933495, 1e-8);
    EXPECT_NEAR(steady_rating(p, s, 100.0, 30.0, 30.0, 3.0, h, 0.0), 1668.717902810869, 1e-8);
    EXPECT_NEAR(steady_rating(p, s, 75.0, 30.0, 30.0, 3.0, h, 0.0), 1387.3109588402335, 1e-8);
    EXPECT_NEAR(steady_rating(p, s, 100.0, 40.0, 40.0, 0.61, h, 2.0e3), 913.3124958400549, 1e-8);
    EXPECT_NEAR(steady_rating(p, s, 100.0, 60.0, 30.0, 3.0, h, 0.0), 1305.6492209485032, 1e-8);
    ThermalSettings sun;
    sun.solar_flux = 1000.0;
    sun.elevation = 1500.0;
    EXPECT_NEAR(steady_rating(p, sun, 75.0, 25.0, 25.0, 1.5, h, 0.0), 1087.4612616927316, 1e-8);
    // the fire, or air hotter than the limit, heats the conductor past it with no current: 0, not a NaN
    EXPECT_EQ(steady_rating(p, s, 100.0, 40.0, 40.0, 0.61, h, 2.0e4), 0.0);
    EXPECT_EQ(steady_rating(p, s, 100.0, 150.0, 30.0, 3.0, h, 0.0), 0.0);
    // the current the line carries is not part of its rating
    LineThermalProps none = p;
    none.current = 0.0;
    EXPECT_EQ(steady_rating(none, s, 100.0, 40.0, 40.0, 0.61, h, 0.0), steady_rating(p, s, 100.0, 40.0, 40.0, 0.61, h, 0.0));
}

TEST(LineThermal, TheRatingAsTheLinesCurrentGivesTheLimitBack)
{
    LineThermalProps p = drake();
    ThermalSettings s;
    s.solar_flux = 800.0;
    int n = 0;
    for (const double Tm : {50.0, 75.0, 100.0, 250.0}) {
        for (const double Ta : {-30.0, 10.0, 40.0}) {
            for (const double V : {0.0, 0.3, 2.0, 20.0}) {
                for (const double phi : {0.0, 0.7, 0.5 * pi}) {
                    for (const double E : {0.0, 500.0}) {
                        p.current = 0.0;
                        p.current = steady_rating(p, s, Tm, Ta, Ta, V, phi, E);
                        if (!(p.current > 0.0)) { continue; }
                        ++n;
                        EXPECT_NEAR(steady_temperature(p, s, Ta, V, phi, E), Tm, 1e-8) << Tm << " " << Ta << " " << V << " " << phi << " " << E;
                    }
                }
            }
        }
    }
    EXPECT_GT(n, 250) << "of 288 cases";
}

TEST(LineThermal, ASpanTakesItsWorstNodesRatingAndTheLogHoldsIt)
{
    ConductorInputs in;
    in.air_density = 1.2;
    in.diagnostics_dir = (scratch() / "rating").string();
    std::filesystem::create_directories(in.diagnostics_dir);
    LineInputs s;
    s.name = "R1";
    s.end_a = {{100.0, 500.0, 30.0}};
    s.end_b = {{700.0, 500.0, 30.0}};
    s.towers = {{{400.0, 500.0, 30.0}}};
    s.lengths = {301.5, 301.5}; s.diameter = D; s.mass_per_length = 1.628; s.axial_stiffness = 3.0e7;
    s.output_root = in.diagnostics_dir + "/R1";
    std::vector<std::unique_ptr<ConductorLine>> lines;
    lines.push_back(std::make_unique<ConductorLine>(s, in, 9.81, in.diagnostics_dir + "/R1.moordyn.txt"));
    const unsigned nn = lines[0]->num_nodes(), nk = lines[0]->num_kinematics_points();
    ASSERT_EQ(lines[0]->num_spans(), 2);
    const unsigned b = lines[0]->span_first_node(1), nb = lines[0]->span_num_nodes(1);
    // 6 m/s across the line but 1 m/s at the second span's third node and 3 m/s at the first span's second node
    const unsigned worst0 = lines[0]->span_first_node(0) + 1, worst1 = b + 2;
    std::vector<std::vector<amrex::Real>> wind{std::vector<amrex::Real>(3 * nk, 0.0)};
    for (unsigned m = 0; m < nk; ++m) { wind[0][3*m+1] = 6.0; }
    wind[0][3*worst0+1] = 3.0;
    wind[0][3*worst1+1] = 1.0;
    const std::vector<std::vector<double>> air{std::vector<double>(nn, 30.0)};
    LineThermalProps p = drake();
    LineThermal off(ThermalSettings{}, {"R1"}, {p}, in.diagnostics_dir);
    EXPECT_FALSE(off.rates());
    p.max_operating_temperature = 100.0;
    p.max_operating_temperature_given = true;
    ThermalSettings ts;
    ts.radiative_fraction = 0.3;
    ts.radiative_fraction_given = true;
    LineThermal th(ts, {"R1"}, {p}, in.diagnostics_dir);
    ASSERT_TRUE(th.rates());
    th.advance(0.0, 1.0, lines, wind, air, {}, 0.0, {{0.0, 0.0}}, true);
    // the pins across the wind, 3 m/s and 1 m/s (above); 1e-3 A: the sagging axis stays at 90 degrees to a wind along y
    const SpanRating r0 = th.span_rating(0, 0, true, lines), r1 = th.span_rating(0, 1, true, lines);
    EXPECT_EQ(r0.node, worst0);
    EXPECT_NEAR(r0.current, 1668.717902810869, 1e-3);
    EXPECT_EQ(r1.node, worst1);
    EXPECT_NEAR(r1.current, 1266.0339884326959, 1e-3);
    // a fire under the second span's last quarter: its rating falls and moves there, the one without it stays
    const unsigned under = b + (3 * nb) / 4;
    const std::vector<amrex::Real> pos = lines[0]->node_positions();
    const std::vector<FireSource> fire{FireSource{static_cast<double>(pos[3*under]), 500.0, 2.0, 3.0e8}};
    th.advance(1.0, 1.0, lines, wind, air, fire, 0.0, {{0.0, 0.0}}, true);
    const SpanRating f1 = th.span_rating(0, 1, true, lines), n1 = th.span_rating(0, 1, false, lines);
    EXPECT_EQ(f1.node, under);
    EXPECT_LT(f1.current, 0.9 * n1.current);
    EXPECT_EQ(n1.node, worst1);
    EXPECT_NEAR(n1.current, r1.current, 1e-3);
    // the log: a header and a row per span and step; the last row is the second span's with the fire
    std::ifstream log(th.rating_log_file());
    std::vector<std::string> rows;
    for (std::string l; std::getline(log, l);) { rows.push_back(l); }
    ASSERT_EQ(rows.size(), 5u);
    EXPECT_EQ(rows[0].rfind("# time line span T_max_C rating_A node", 0), 0u);
    std::istringstream last(rows[4]);
    std::string t, name;
    int span = -1;
    double Tm = 0, I = 0, Ta = 0, V = 0, ang = 0, E = 0, I0 = 0;
    unsigned at = 0, at0 = 0;
    ASSERT_TRUE(last >> t >> name >> span >> Tm >> I >> at >> Ta >> V >> ang >> E >> I0 >> at0) << rows[4];
    EXPECT_EQ(name, "R1"); EXPECT_EQ(span, 1); EXPECT_EQ(Tm, 100.0); EXPECT_EQ(at, f1.node); EXPECT_EQ(at0, n1.node);
    EXPECT_NEAR(I, f1.current, 1e-5); EXPECT_NEAR(I0, n1.current, 1e-5);
    EXPECT_NEAR(Ta, 30.0, 1e-8); EXPECT_NEAR(V, 6.0, 1e-8); EXPECT_NEAR(ang, 90.0, 1e-3); EXPECT_GT(E, 1.0e3);
    // warmer air at 60 C for 6 h: the surroundings have followed it at 5 K/h (pin: T_a 60, T_s 60, 3 m/s across)
    th.advance(2.0, 21600.0, lines, wind, {std::vector<double>(nn, 60.0)}, {}, 0.0, {{0.0, 0.0}}, false);
    EXPECT_EQ(th.surroundings_temperature(0, worst0), 60.0);
    const SpanRating w0 = th.span_rating(0, 0, true, lines);
    EXPECT_EQ(w0.node, worst0);
    EXPECT_NEAR(w0.current, 1265.5908938559314, 1e-3);
}

TEST(LineThermal, OnlyTheLinesWithALimitAreRated)
{
    // two lines, the first without a limit: only the second has rows, with its own limit
    ConductorInputs in;
    in.air_density = 1.2;
    in.diagnostics_dir = (scratch() / "mixed").string();
    std::filesystem::create_directories(in.diagnostics_dir);
    std::vector<std::unique_ptr<ConductorLine>> lines;
    std::vector<std::vector<amrex::Real>> wind;
    std::vector<std::vector<double>> air;
    for (const std::string name : {"U1", "R2"}) {
        LineInputs s;
        s.name = name;
        s.end_a = {{100.0, 500.0, 30.0}};
        s.end_b = {{400.0, 500.0, 30.0}};
        s.lengths = {301.5}; s.diameter = D; s.mass_per_length = 1.628; s.axial_stiffness = 3.0e7;
        s.output_root = in.diagnostics_dir + "/" + name;
        lines.push_back(std::make_unique<ConductorLine>(s, in, 9.81, in.diagnostics_dir + "/" + name + ".moordyn.txt"));
        wind.emplace_back(3 * lines.back()->num_kinematics_points(), 0.0);
        for (std::size_t m = 1; m < wind.back().size(); m += 3) { wind.back()[m] = 3.0; }
        air.emplace_back(lines.back()->num_nodes(), 30.0);
    }
    LineThermalProps rated = drake();
    rated.max_operating_temperature = 75.0;
    rated.max_operating_temperature_given = true;
    LineThermal th(ThermalSettings{}, {"U1", "R2"}, {drake(), rated}, in.diagnostics_dir);
    EXPECT_TRUE(th.rates());
    th.advance(0.0, 1.0, lines, wind, air, {}, 0.0, {{0.0, 0.0}}, true);
    std::ifstream log(th.rating_log_file());
    std::vector<std::string> rows;
    for (std::string l; std::getline(log, l);) { rows.push_back(l); }
    ASSERT_EQ(rows.size(), 2u) << "the header and the rated line's one span";
    std::istringstream row(rows[1]);
    std::string t, name;
    int span = -1;
    double Tm = 0, I = 0;
    ASSERT_TRUE(row >> t >> name >> span >> Tm >> I) << rows[1];
    EXPECT_EQ(name, "R2"); EXPECT_EQ(Tm, 75.0);
    EXPECT_NEAR(I, 1387.3109588402335, 1e-3);
}

TEST(LineThermal, TheSunFollowsTheDateAtEveryNode)
{
    ConductorInputs in;
    in.air_density = 1.2;
    in.diagnostics_dir = (scratch() / "sun").string();
    std::filesystem::create_directories(in.diagnostics_dir);
    // EW runs east-west and NS north-south; both sag, so their axes are level only at mid-span
    std::vector<std::unique_ptr<ConductorLine>> lines;
    std::vector<std::vector<amrex::Real>> wind;
    std::vector<std::vector<double>> air;
    for (const std::string name : {"EW", "NS"}) {
        LineInputs s;
        s.name = name;
        s.end_a = {{100.0, 500.0, 30.0}};
        s.end_b = (name == "EW") ? std::array<double,3>{{400.0, 500.0, 30.0}} : std::array<double,3>{{100.0, 800.0, 30.0}};
        s.lengths = {301.5}; s.diameter = D; s.mass_per_length = 1.628; s.axial_stiffness = 3.0e7;
        s.output_root = in.diagnostics_dir + "/" + name;
        lines.push_back(std::make_unique<ConductorLine>(s, in, 9.81, in.diagnostics_dir + "/" + name + ".moordyn.txt"));
        wind.emplace_back(3 * lines.back()->num_kinematics_points(), 0.0);
        // 2 m/s across each span: from the south over EW, from the west over NS
        for (std::size_t m = (name == "EW") ? 1 : 0; m < wind.back().size(); m += 3) { wind.back()[m] = 2.0; }
        air.emplace_back(lines.back()->num_nodes(), 25.0);
    }
    LineThermalProps p = drake();
    p.max_operating_temperature = 100.0;
    p.max_operating_temperature_given = true;
    // solar_flux is not used by the clear sky
    ThermalSettings ts;
    // 12:00 UTC on 21 June 2026 is 1782043200 s; the run starts 10 min before 06:00 UTC at 40 N on the Greenwich meridian
    const double june_noon = 1782043200.0, dt = 600.0, start = june_noon - 21600.0 - dt;
    const SolarSource source(start, 40.0, 0.0, SolarAtmosphere::Clear, 0.0);
    LineThermal th(ts, {"EW", "NS"}, {p, p}, in.diagnostics_dir, source);
    th.advance(0.0, dt, lines, wind, air, {}, 0.0, {{0.0, 0.0}}, true);

    // the flux of every node from its own axis and the sun at the end of the step, 06:00 UTC
    const SunDirection sun = sun_direction(june_noon - 21600.0, 40.0, 0.0);
    const double solstice = 23.44 * pi / 180.0;
    // IEEE Std 738-2012 eq 18 for a clear atmosphere at the sun's altitude of 14.8 degrees
    const double beam = ieee738_solar_flux(std::asin(sun.cos_zenith()) * 180.0 / pi, SolarAtmosphere::Clear);
    EXPECT_NEAR(beam, 578.0, 2.0);
    for (std::size_t i = 0; i < 2; ++i) {
        const unsigned ns = lines[i]->span_num_nodes(0);
        const std::vector<amrex::Real> pos = lines[i]->node_positions();
        const std::vector<double> x(pos.begin(), pos.begin() + 3 * static_cast<std::ptrdiff_t>(ns));
        const std::vector<double> t = span_tangents(x);
        for (unsigned m = 0; m < ns; ++m) {
            const double Es = sun_across_axis(beam, sun, {{t[3*m], t[3*m+1], t[3*m+2]}});
            ASSERT_DOUBLE_EQ(th.node_solar_flux(i, m), Es) << "line " << i << ", node " << m;
            // a fresh start: the steady temperature in that sun, then a step from it
            const ThermalSettings sn = with_solar_flux(ts, Es);
            const double T0 = steady_temperature(p, sn, 25.0, 2.0, 0.5 * pi, 0.0);
            ASSERT_NEAR(th.temperature(i, m), implicit_step(p, sn, T0, dt, 25.0, 25.0, 2.0, 0.5 * pi, 0.0), 1e-9);
        }
        // the level middle of each span: sin(23.44 deg) of the beam east-west, sqrt(1 - (cos 40 sin 23.44)^2) north-south
        const double mid = th.node_solar_flux(i, ns / 2);
        if (i == 0) { EXPECT_NEAR(mid, beam * std::sin(solstice), 1.5); }
        else { EXPECT_NEAR(mid, beam * std::sqrt(1.0 - std::pow(std::cos(40.0 * pi / 180.0) * std::sin(solstice), 2)), 1.5); }
        // the rating is the balance's with the flux of the node that sets it
        const SpanRating r = th.span_rating(i, 0, true, lines);
        EXPECT_NEAR(r.current, steady_rating(p, with_solar_flux(ts, th.node_solar_flux(i, r.node)), 100.0, 25.0, 25.0, 2.0, 0.5 * pi, 0.0), 1e-9);
    }
    const unsigned half = lines[0]->span_num_nodes(0) / 2;
    EXPECT_GT(th.node_solar_flux(1, half), 2.0 * th.node_solar_flux(0, half)) << "the morning sun shines along the east-west span";
    EXPECT_LT(th.span_rating(1, 0, true, lines).current, th.span_rating(0, 0, true, lines).current - 3.0);

    // both logs end with the sun's flux
    for (const std::string& file : {th.log_file(), th.rating_log_file()}) {
        std::ifstream log(file);
        std::vector<std::vector<std::string>> rows;
        for (std::string l; std::getline(log, l);) {
            std::istringstream is(l);
            rows.emplace_back();
            for (std::string c; is >> c;) { rows.back().push_back(c); }
        }
        ASSERT_EQ(rows.size(), 3u) << file;
        EXPECT_EQ(rows[0].back(), "E_sun_W_m2") << file;
        ASSERT_EQ(rows[1].size() + 1, rows[0].size()) << file << ": a # and a name per column";
        // column 5 is the node the row is for: the hottest, or the one that sets the rating
        for (std::size_t i = 0; i < 2; ++i) {
            const auto node = static_cast<unsigned>(std::stoul(rows[i+1][5]));
            EXPECT_NEAR(std::stod(rows[i+1].back()), th.node_solar_flux(i, node), 1e-6) << file << ", line " << i;
        }
    }

    // a restart continues to the bit
    const std::string chk = in.diagnostics_dir + "/chk";
    std::filesystem::create_directories(chk);
    th.write_checkpoint(chk);
    LineThermal back(ts, {"EW", "NS"}, {p, p}, in.diagnostics_dir, source);
    back.restore(chk, lines);
    th.advance(dt, dt, lines, wind, air, {}, 0.0, {{0.0, 0.0}}, false);
    back.advance(dt, dt, lines, wind, air, {}, 0.0, {{0.0, 0.0}}, false);
    for (unsigned m = 0; m < lines[0]->span_num_nodes(0); ++m) {
        ASSERT_EQ(back.temperature(0, m), th.temperature(0, m));
        ASSERT_EQ(back.node_solar_flux(0, m), th.node_solar_flux(0, m));
    }
    EXPECT_EQ(back.span_rating(1, 0, true, lines).current, th.span_rating(1, 0, true, lines).current);

    // a restart keeps the solar model and the start of the run; a checkpoint from before the record is taken
    {
        LineThermal fixed(ts, {"EW", "NS"}, {p, p}, in.diagnostics_dir);
        std::string msg = erf_gtest::abort_message([&] { fixed.restore(chk, lines); });
        EXPECT_NE(msg.find("conductors.thermal.solar_model = constant, but the checkpoint '" + chk + "/thermal' was written with clear_sky"),
                  std::string::npos) << msg;
        LineThermal moved(ts, {"EW", "NS"}, {p, p}, in.diagnostics_dir, SolarSource(start + 3600.0, 40.0, 0.0, SolarAtmosphere::Clear, 0.0));
        msg = erf_gtest::abort_message([&] { moved.restore(chk, lines); });
        EXPECT_NE(msg.find("start_datetime = \"2026-06-21 06:50:00\", but the checkpoint"), std::string::npos) << msg;
        EXPECT_NE(msg.find("was written with \"2026-06-21 05:50:00\""), std::string::npos) << msg;
        // the checkpoint as it was written before the record: every line but the last
        std::string text;
        {
            std::ifstream f(chk + "/thermal");
            std::ostringstream all;
            all << f.rdbuf();
            text = all.str();
        }
        const std::size_t at = text.rfind("solar clear_sky");
        ASSERT_NE(at, std::string::npos);
        const std::string old = in.diagnostics_dir + "/chk_old";
        // one rank writes the file every rank then reads
        if (amrex::ParallelDescriptor::IOProcessor()) {
            std::filesystem::create_directories(old);
            std::ofstream f(old + "/thermal");
            f << text.substr(0, at);
        }
        amrex::ParallelDescriptor::Barrier();
        LineThermal from_old(ts, {"EW", "NS"}, {p, p}, in.diagnostics_dir, source), from_old_fixed(ts, {"EW", "NS"}, {p, p}, in.diagnostics_dir);
        EXPECT_EQ(erf_gtest::abort_message([&] { from_old.restore(old, lines); }), "");
        EXPECT_EQ(erf_gtest::abort_message([&] { from_old_fixed.restore(old, lines); }), "");
        // a restored model holds no air, wind or sun until it has stepped: no rating from zeros
        EXPECT_NE(erf_gtest::abort_message([&] { from_old.span_rating(0, 0, true, lines); }).find("before the first step"), std::string::npos);
    }

    // 18 h on it is midnight: no sun, and after a day-long step the conductor is as without one
    th.advance(64800.0 - 86400.0, 86400.0, lines, wind, air, {}, 0.0, {{0.0, 0.0}}, false);
    const unsigned mid = lines[0]->span_num_nodes(0) / 2;
    EXPECT_EQ(th.node_solar_flux(0, mid), 0.0);
    EXPECT_EQ(th.node_solar_flux(1, mid), 0.0);
    EXPECT_NEAR(th.temperature(0, mid), steady_temperature(p, ThermalSettings{}, 25.0, 2.0, 0.5 * pi, 0.0), 0.1);
    EXPECT_NEAR(th.span_rating(0, 0, true, lines).current, steady_rating(p, ThermalSettings{}, 100.0, 25.0, 25.0, 2.0, 0.5 * pi, 0.0), 1e-9);
}
