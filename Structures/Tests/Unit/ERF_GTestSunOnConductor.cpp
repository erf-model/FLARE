// Unit tests of the sun's direction and of its beam across a conductor (Structures/Common/ERF_SunOnConductor.H).
//
// TheSunIsWhereTheSphereGeometryPutsIt: sun_direction_at() for a given declination against closed forms: overhead at
//     noon on the equator at an equinox; due east and on the horizon six hours earlier, due west six hours later; at
//     40 N at the June solstice the noon sun stands 40 - 23.44 degrees south of the zenith; a longitude of 90 E has its
//     noon six hours before Greenwich's; the vector has unit length.
// TheCalendarGivesTheSeasons: sun_direction() from a UTC time: overhead at noon at 23.44 N on 21 June 2026 and at
//     23.44 S on 21 December 2026 (within 0.1 degree), within 0.6 degree of overhead on the equator on 20 March 2026,
//     and below the horizon at midnight at 40 N; a fraction of a second moves it continuously.
// TheBeamAcrossTheAxisIsItsSine: sun_across_axis() against IEEE Std 738's angle for a level conductor,
//     arccos(cos(Hc) cos(Zc - Zl)), for several altitudes and azimuths; a conductor along the beam receives nothing, one
//     across it the whole beam; an inclined axis; nothing from a sun on or below the horizon.
// TheDeclinationIsNearTheStandards: ERF's orbit against IEEE Std 738-2012 eq 16b on every day of 2026: within 0.1 deg in
//     June and 0.5 deg until the end of April, 1.26 deg apart in the middle of October.
// TheClearSkyFluxIsIEEE738s: ieee738_solar_flux() against IEEE Std 738-2012's Table H.4 for a clear and an industrial
//     atmosphere at its 14 altitudes (the standard's own fit lies within 6 W/m^2 of its table), its sample value of
//     1027 W/m^2 at 74.8 degrees, and 0 at and below the horizon; the elevation factor against Table H.5.
// TheStandardsSampleCalculationIsReproduced: IEEE Std 738-2012 4.6.1, 11:00 on 10 June at 30 N on an east-west line
//     at sea level: altitude 74.8 degrees, azimuth 114 degrees, 1027 W/m^2, incidence 76.1 degrees and 22.44 W/m on
//     the Drake conductor with absorptivity 0.8, from the date through SolarSource.
// TheConstantModelReturnsTheFluxItIsGiven: and the clear sky gives the standard's flux for the sun's altitude times the
//     sine to the axis, times the elevation factor, with the atmosphere it is given, and 0 at night.
// ARestartKeepsTheModelAndTheStart: restart_record() and check_restart(): the record of the same setting passes, as
//     does a checkpoint with no record (written before it existed); another model is refused by <prefix>solar_model,
//     another start by start_datetime with both dates, and a damaged record as malformed; a time that is not finite
//     is refused by sun_direction().
// TheSolarInputsAreReadAndChecked: solar_model = clear_sky needs start_datetime, erf.rad_cons_lat and
//     erf.rad_cons_lon, in range, an elevation in [-500, 4000] m, and refuses solar_flux, erf.rad_orbital_* and
//     erf.fixed_solar_zenith_angle; solar_atmosphere needs clear_sky; each missing or bad value
//     is refused by its name; a good set places the sun at start_datetime plus the model time.
// TheClearSkyIndexScalesTheFlux: solar_model = erf_radiation. The index is the shortwave down over the clear sky's flux
//     on a horizontal surface, 1 above that and with the sun down; a negative or non-finite shortwave is refused; the
//     flux on a conductor is the clear sky's times the index; the restart record names the model, and a checkpoint of
//     clear_sky is refused; the model needs erf.radiation_model = TwoStream or RRTMGP.
// TheIndexIsSampledFromErfsFluxes: clear_sky_indices() on a mesh of two boxes: the shortwave-down component is read
//     (the others hold other values), bilinear in the horizontal and linear in the height between cell centres; every
//     index is 1 without fluxes and with the clear-sky model.

#include <array>
#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <string>

#include <gtest/gtest.h>

#include <AMReX_MultiFab.H>
#include <AMReX_ParmParse.H>

#include <ERF_StructureModel.H>

#include "ERF_GTestThrowOnAbort.H"
#include "ERF_SunOnConductor.H"

using namespace erf_conductors;

namespace gtest_sun_on_conductor {

constexpr double pi = 3.14159265358979323846;
constexpr double deg = pi / 180.0;
constexpr double solstice = 23.44 * deg;   // the obliquity of the ecliptic
// 12:00 UTC on 21 June, 21 December and 20 March 2026 [s since 1970]
constexpr double june_noon = 1782043200.0, december_noon = 1797854400.0, march_noon = 1774008000.0;

double norm (const std::array<double,3>& v) { return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); }

/** Removes the keys the solar setting reads. */
void clear_inputs ()
{
    amrex::ParmParse().remove("start_datetime");
    amrex::ParmParse("erf").remove("rad_cons_lat");
    amrex::ParmParse("erf").remove("rad_cons_lon");
    amrex::ParmParse("sun_test").remove("solar_model");
    amrex::ParmParse("sun_test").remove("solar_atmosphere");
    amrex::ParmParse("sun_test").remove("solar_flux");
    amrex::ParmParse("erf").remove("radiation_model");
    amrex::ParmParse("erf.radiation").remove("sw_enabled");
}

/** Sets component comp of every cell of the layer k, ghost cells included, to value. */
void set_layer (amrex::MultiFab& mf, int k, int comp, amrex::Real value)
{
    amrex::Box layer = amrex::grow(mf.boxArray().minimalBox(), mf.nGrowVect());
    layer.setSmall(2, k);
    layer.setBig(2, k);
    mf.setVal(value, layer, comp, 1, mf.nGrowVect());
}

double altitude_deg (const SunDirection& s) { return std::asin(s.cos_zenith()) / deg; }

} // namespace gtest_sun_on_conductor
using namespace gtest_sun_on_conductor;

TEST(SunOnConductor, TheSunIsWhereTheSphereGeometryPutsIt)
{
    // day 80 of the year; the fraction is the UTC time of day
    SunDirection s = sun_direction_at(80.5, 0.0, 0.0, 0.0);
    EXPECT_NEAR(s.toward[0], 0.0, 1e-15); EXPECT_NEAR(s.toward[1], 0.0, 1e-15); EXPECT_NEAR(s.toward[2], 1.0, 1e-15);
    s = sun_direction_at(80.25, 0.0, 0.0, 0.0);
    EXPECT_NEAR(s.toward[0], 1.0, 1e-15) << "the morning sun is in the east";
    EXPECT_NEAR(s.toward[1], 0.0, 1e-15); EXPECT_NEAR(s.cos_zenith(), 0.0, 1e-15);
    s = sun_direction_at(80.75, 0.0, 0.0, 0.0);
    EXPECT_NEAR(s.toward[0], -1.0, 1e-15) << "the evening sun is in the west";
    EXPECT_NEAR(s.cos_zenith(), 0.0, 1e-15);
    // 40 N at the June solstice: at noon the sun is 16.56 degrees south of the zenith
    s = sun_direction_at(172.5, solstice, 40.0, 0.0);
    EXPECT_NEAR(s.toward[0], 0.0, 1e-15);
    EXPECT_NEAR(s.toward[1], -std::sin(16.56 * deg), 1e-12) << "south of the zenith";
    EXPECT_NEAR(s.cos_zenith(), std::cos(16.56 * deg), 1e-12);
    // 40 S on the same day: 63.44 degrees north of the zenith
    s = sun_direction_at(172.5, solstice, -40.0, 0.0);
    EXPECT_NEAR(s.toward[1], std::sin(63.44 * deg), 1e-12) << "north of the zenith";
    EXPECT_NEAR(s.cos_zenith(), std::cos(63.44 * deg), 1e-12);
    // 90 E has its noon at 06:00 UTC, 90 W at 18:00 UTC
    EXPECT_NEAR(sun_direction_at(80.25, 0.0, 0.0, 90.0).cos_zenith(), 1.0, 1e-15);
    EXPECT_NEAR(sun_direction_at(80.75, 0.0, 0.0, -90.0).cos_zenith(), 1.0, 1e-15);
    // midnight at 40 N in June: the sun is 26.56 degrees below the northern horizon
    s = sun_direction_at(172.0, solstice, 40.0, 0.0);
    EXPECT_NEAR(s.cos_zenith(), -std::sin(26.56 * deg), 1e-12);
    EXPECT_GT(s.toward[1], 0.0);
    for (const double day : {1.0, 33.3, 172.9, 300.61}) {
        for (const double lat : {-70.0, 0.0, 35.0, 90.0}) {
            EXPECT_NEAR(norm(sun_direction_at(day, 0.3, lat, 77.0).toward), 1.0, 1e-14);
        }
    }
}

TEST(SunOnConductor, TheCalendarGivesTheSeasons)
{
    // overhead within 0.1 degree: 1 - cos(0.1 deg) = 1.5e-6
    EXPECT_GT(sun_direction(june_noon, 23.44, 0.0).cos_zenith(), 1.0 - 1.6e-6);
    EXPECT_GT(sun_direction(december_noon, -23.44, 0.0).cos_zenith(), 1.0 - 1.6e-6);
    // the March equinox of 2026 falls on 20 March: the declination is within 0.6 degree of 0 at noon
    EXPECT_GT(sun_direction(march_noon, 0.0, 0.0).cos_zenith(), std::cos(0.6 * deg));
    // the year matters only in the third decimal of a degree, the day in the first
    EXPECT_LT(sun_direction(june_noon + 30.0 * 86400.0, 23.44, 0.0).cos_zenith(), std::cos(2.0 * deg));
    // midnight at 40 N in June, and noon six hours earlier at 90 E
    EXPECT_NEAR(sun_direction(june_noon - 43200.0, 40.0, 0.0).cos_zenith(), -std::sin(26.56 * deg), 2e-3);
    EXPECT_GT(sun_direction(june_noon - 21600.0, 23.44, 90.0).cos_zenith(), 1.0 - 1.6e-6);
    // the morning sun at 40 N: east, and north of east in June
    const SunDirection m = sun_direction(june_noon - 21600.0, 40.0, 0.0);
    EXPECT_NEAR(m.toward[0], std::cos(solstice), 2e-3);
    EXPECT_NEAR(m.toward[1], std::cos(40.0 * deg) * std::sin(solstice), 2e-3);
    EXPECT_NEAR(m.cos_zenith(), std::sin(40.0 * deg) * std::sin(solstice), 2e-3);
    // half a second later the sun has moved by half a second's turn (7.3e-5 rad a second), not by a whole one
    const double a = sun_direction(march_noon + 21600.0, 0.0, 0.0).cos_zenith();
    const double b = sun_direction(march_noon + 21600.5, 0.0, 0.0).cos_zenith();
    const double c = sun_direction(march_noon + 21601.0, 0.0, 0.0).cos_zenith();
    EXPECT_NEAR((a - b) / (a - c), 0.5, 1e-3);
}

TEST(SunOnConductor, TheDeclinationIsNearTheStandards)
{
    // IEEE Std 738-2012 eq 16b gives the declination by the day of the year; ERF's orbit gives the one used here. At
    // the noon of each day of 2026 the sun is overhead at the latitude of its declination. The two are within 0.1 deg in
    // June, 0.5 deg until the end of April, and 1.26 deg apart in the middle of October
    const double jan1_noon = june_noon - 171.0 * 86400.0;
    double worst = 0.0, spring = 0.0, june = 0.0;
    for (int N = 1; N <= 365; ++N) {
        const double standard = 23.46 * std::sin((284.0 + N) / 365.0 * 360.0 * deg);
        const SunDirection s = sun_direction(jan1_noon + (N - 1) * 86400.0, standard, 0.0);
        const double d = std::acos(std::min(1.0, s.cos_zenith())) / deg;
        worst = std::max(worst, d);
        if (N <= 120) { spring = std::max(spring, d); }
        if (N >= 152 && N <= 181) { june = std::max(june, d); }
    }
    EXPECT_NEAR(worst, 1.26, 0.02);
    EXPECT_LT(spring, 0.5) << spring;
    EXPECT_LT(june, 0.1) << june;
}

TEST(SunOnConductor, TheBeamAcrossTheAxisIsItsSine)
{
    // a level conductor at azimuth Zl (clockwise from north), the sun at altitude Hc and azimuth Zc
    for (const double Hc : {5.0, 30.0, 74.8, 90.0}) {
        for (const double Zc : {0.0, 114.0, 200.0, 315.0}) {
            for (const double Zl : {0.0, 45.0, 90.0}) {
                SunDirection s;
                s.toward = {{std::cos(Hc * deg) * std::sin(Zc * deg), std::cos(Hc * deg) * std::cos(Zc * deg), std::sin(Hc * deg)}};
                const std::array<double,3> axis{{std::sin(Zl * deg), std::cos(Zl * deg), 0.0}};
                const double theta = std::acos(std::cos(Hc * deg) * std::cos((Zc - Zl) * deg));
                EXPECT_NEAR(sun_across_axis(1000.0, s, axis), 1000.0 * std::sin(theta), 1e-10) << Hc << " " << Zc << " " << Zl;
                // the axis has no sense: the other way along it is the same conductor
                EXPECT_NEAR(sun_across_axis(1000.0, s, {{-axis[0], -axis[1], 0.0}}), 1000.0 * std::sin(theta), 1e-10);
            }
        }
    }
    SunDirection low;
    low.toward = {{std::cos(10.0 * deg), 0.0, std::sin(10.0 * deg)}};
    // along the beam, across it, and inclined 10 degrees the other way (20 degrees from the beam)
    // the square root of a rounding error, times 900
    EXPECT_NEAR(sun_across_axis(900.0, low, low.toward), 0.0, 1e-4);
    EXPECT_NEAR(sun_across_axis(900.0, low, {{0.0, 1.0, 0.0}}), 900.0, 1e-12);
    EXPECT_NEAR(sun_across_axis(900.0, low, {{std::cos(10.0 * deg), 0.0, -std::sin(10.0 * deg)}}), 900.0 * std::sin(20.0 * deg), 1e-10);
    // on the horizon and below it
    SunDirection set;
    set.toward = {{1.0, 0.0, 0.0}};
    EXPECT_EQ(sun_across_axis(900.0, set, {{0.0, 1.0, 0.0}}), 0.0);
    set.toward = {{std::cos(-5.0 * deg), 0.0, std::sin(-5.0 * deg)}};
    EXPECT_EQ(sun_across_axis(900.0, set, {{0.0, 1.0, 0.0}}), 0.0);
}

TEST(SunOnConductor, TheClearSkyFluxIsIEEE738s)
{
    // IEEE Std 738-2012 Table H.4: altitude [deg], clear and industrial [W/m^2], printed to three digits
    const double table[14][3] = {{5, 234, 136}, {10, 433, 240}, {15, 583, 328}, {20, 693, 422}, {25, 770, 502}, {30, 829, 571},
                                 {35, 877, 619}, {40, 913, 662}, {45, 941, 694}, {50, 969, 727}, {60, 1000, 771}, {70, 1020, 809},
                                 {80, 1030, 833}, {90, 1040, 849}};
    for (const auto& row : table) {
        EXPECT_NEAR(ieee738_solar_flux(row[0], SolarAtmosphere::Clear), row[1], 3.0) << "clear, " << row[0] << " deg";
        EXPECT_NEAR(ieee738_solar_flux(row[0], SolarAtmosphere::Industrial), row[2], 6.0) << "industrial, " << row[0] << " deg";
    }
    // the polynomials themselves, summed in exact fractions by a script
    EXPECT_NEAR(ieee738_solar_flux(7.5, SolarAtmosphere::Clear), 341.7199168832, 1e-9);
    EXPECT_NEAR(ieee738_solar_flux(7.5, SolarAtmosphere::Industrial), 185.2400492979, 1e-9);
    EXPECT_NEAR(ieee738_solar_flux(22, SolarAtmosphere::Clear), 725.5694116627, 1e-9);
    EXPECT_NEAR(ieee738_solar_flux(22, SolarAtmosphere::Industrial), 455.9781370621, 1e-9);
    EXPECT_NEAR(ieee738_solar_flux(48.5, SolarAtmosphere::Clear), 959.3827911424, 1e-9);
    EXPECT_NEAR(ieee738_solar_flux(48.5, SolarAtmosphere::Industrial), 716.8976233606, 1e-9);
    EXPECT_NEAR(ieee738_solar_flux(67, SolarAtmosphere::Clear), 1016.7857620508, 1e-9);
    EXPECT_NEAR(ieee738_solar_flux(67, SolarAtmosphere::Industrial), 797.6461438567, 1e-9);
    EXPECT_NEAR(ieee738_solar_flux(90, SolarAtmosphere::Clear), 1037.6333707200, 1e-9);
    EXPECT_NEAR(ieee738_solar_flux(90, SolarAtmosphere::Industrial), 848.8820360000, 1e-9);
    EXPECT_NEAR(ieee738_solar_elevation_factor(1500.0), 1.14727, 1e-12);
    EXPECT_NEAR(ieee738_solar_elevation_factor(-300.0), 0.9645628, 1e-12);
    // 4.6.1.4: 1027 W/m^2 at 74.8 degrees
    EXPECT_NEAR(ieee738_solar_flux(74.8, SolarAtmosphere::Clear), 1027.0, 0.5);
    // the horizon and below; the clear fit is negative below 0.7 degrees
    for (const SolarAtmosphere a : {SolarAtmosphere::Clear, SolarAtmosphere::Industrial}) {
        EXPECT_EQ(ieee738_solar_flux(0.0, a), 0.0);
        EXPECT_EQ(ieee738_solar_flux(-10.0, a), 0.0);
    }
    EXPECT_EQ(ieee738_solar_flux(0.5, SolarAtmosphere::Clear), 0.0);
    EXPECT_NEAR(ieee738_solar_flux(1.0, SolarAtmosphere::Clear), 19.68, 0.01);
    EXPECT_NEAR(ieee738_solar_flux(0.5, SolarAtmosphere::Industrial), 60.45, 0.01);
    // Table H.5: 1.00, 1.10, 1.19 and 1.28 at 0, 1000, 2000 and 4000 m
    EXPECT_EQ(ieee738_solar_elevation_factor(0.0), 1.0);
    EXPECT_NEAR(ieee738_solar_elevation_factor(1000.0), 1.10, 0.005);
    EXPECT_NEAR(ieee738_solar_elevation_factor(2000.0), 1.19, 0.005);
    EXPECT_NEAR(ieee738_solar_elevation_factor(4000.0), 1.28, 0.005);
}

TEST(SunOnConductor, TheStandardsSampleCalculationIsReproduced)
{
    // 11:00 UTC on 10 June 2026 on the Greenwich meridian is 11:00 mean solar time: 1 h before noon, 11 days before 21 June
    const double start = june_noon - 11.0 * 86400.0 - 3600.0;
    const SolarSource s(start, 30.0, 0.0, SolarAtmosphere::Clear, 0.0);
    const SunDirection sun = s.direction(0.0);
    EXPECT_NEAR(altitude_deg(sun), 74.8, 0.15);
    // the azimuth clockwise from north
    double azimuth = std::atan2(sun.toward[0], sun.toward[1]) / deg;
    if (azimuth < 0.0) { azimuth += 360.0; }
    EXPECT_NEAR(azimuth, 114.0, 1.0);
    EXPECT_NEAR(s.beam(sun), 1027.0, 1.0);
    // the line runs east to west
    const double Es = s.on_conductor(0.0, 0.0, {{1.0, 0.0, 0.0}});
    EXPECT_NEAR(std::asin(Es / s.beam(sun)) / deg, 76.1, 0.3);
    EXPECT_NEAR(0.8 * 0.02814 * Es, 22.44, 0.03);
}

TEST(SunOnConductor, TheConstantModelReturnsTheFluxItIsGiven)
{
    const SolarSource c;
    EXPECT_FALSE(c.follows_sun());
    EXPECT_EQ(c.on_conductor(812.5, 1.0e5, {{1.0, 0.0, 0.0}}), 812.5);
    EXPECT_EQ(c.on_conductor(812.5, SunDirection{}, {{0.0, 0.0, 1.0}}), 812.5);
    const SolarSource s(june_noon - 21600.0, 40.0, 0.0, SolarAtmosphere::Clear, 0.0);
    ASSERT_TRUE(s.follows_sun());
    // six hours of model time later it is noon: the sun is in the meridian, 73.44 degrees up, so an east-west conductor
    // is across the beam. The flux it is given is not used
    const double noon = ieee738_solar_flux(73.44, SolarAtmosphere::Clear);
    EXPECT_NEAR(s.on_conductor(812.5, 21600.0, {{1.0, 0.0, 0.0}}), noon, 0.1);
    EXPECT_NEAR(s.on_conductor(0.0, 21600.0, {{1.0, 0.0, 0.0}}), noon, 0.1);
    // at model time 0 the sun is in the east, 14.83 degrees up: little on an east-west conductor, nearly all on a north-south one
    const double morning = ieee738_solar_flux(std::asin(std::sin(40.0 * deg) * std::sin(solstice)) / deg, SolarAtmosphere::Clear);
    EXPECT_NEAR(morning, 578.1, 1.0);
    EXPECT_NEAR(s.on_conductor(0.0, 0.0, {{1.0, 0.0, 0.0}}), morning * std::sin(solstice), 1.5);
    EXPECT_NEAR(s.on_conductor(0.0, 0.0, {{0.0, 1.0, 0.0}}),
                morning * std::sqrt(1.0 - std::pow(std::cos(40.0 * deg) * std::sin(solstice), 2)), 3.0);
    // 18 hours on it is midnight
    EXPECT_EQ(s.on_conductor(0.0, 64800.0, {{0.0, 1.0, 0.0}}), 0.0);
    // at 2000 m the flux is 1.18528 times the sea level's; an industrial atmosphere gives its own fit
    const SolarSource high(june_noon - 21600.0, 40.0, 0.0, SolarAtmosphere::Clear, 2000.0);
    EXPECT_NEAR(high.on_conductor(0.0, 21600.0, {{1.0, 0.0, 0.0}}), 1.18528 * noon, 0.1);
    const SolarSource grey(june_noon - 21600.0, 40.0, 0.0, SolarAtmosphere::Industrial, 0.0);
    EXPECT_NEAR(grey.on_conductor(0.0, 21600.0, {{1.0, 0.0, 0.0}}), ieee738_solar_flux(73.44, SolarAtmosphere::Industrial), 0.1);
    EXPECT_LT(grey.on_conductor(0.0, 21600.0, {{1.0, 0.0, 0.0}}), 0.85 * noon);
}

TEST(SunOnConductor, ARestartKeepsTheModelAndTheStart)
{
    const SolarSource constant;
    const SolarSource june(june_noon, 40.0, 0.0, SolarAtmosphere::Clear, 0.0), later(june_noon + 3600.0, 40.0, 0.0, SolarAtmosphere::Clear, 0.0);
    EXPECT_EQ(constant.restart_record(), "solar constant");
    EXPECT_EQ(june.restart_record(), "solar clear_sky 1782043200");
    auto check = [] (const SolarSource& s, const std::string& record) {
        return erf_gtest::abort_message([&] { std::istringstream in(record); s.check_restart(in, "sun_test.", "chk/thermal"); });
    };
    EXPECT_EQ(check(constant, constant.restart_record()), "");
    EXPECT_EQ(check(june, june.restart_record() + "\n"), "");
    // a checkpoint written before the record existed
    EXPECT_EQ(check(constant, ""), "");
    EXPECT_EQ(check(june, " \n"), "");
    std::string msg = check(constant, june.restart_record());
    EXPECT_NE(msg.find("sun_test.solar_model = constant, but the checkpoint 'chk/thermal' was written with clear_sky"), std::string::npos) << msg;
    msg = check(june, constant.restart_record());
    EXPECT_NE(msg.find("sun_test.solar_model = clear_sky, but the checkpoint 'chk/thermal' was written with constant"), std::string::npos) << msg;
    msg = check(later, june.restart_record());
    EXPECT_NE(msg.find("start_datetime = \"2026-06-21 13:00:00\", but the checkpoint 'chk/thermal' was written with \"2026-06-21 12:00:00\""),
              std::string::npos) << msg;
    for (const char* bad : {"sun clear_sky 1", "solar clouds", "solar clear_sky", "solar clear_sky noon"}) {
        EXPECT_NE(check(june, bad).find("malformed checkpoint 'chk/thermal': its solar record"), std::string::npos) << bad;
    }
    EXPECT_NE(erf_gtest::abort_message([] { sun_direction(std::numeric_limits<double>::quiet_NaN(), 40.0, 0.0); })
              .find("the time is not finite"), std::string::npos);
    EXPECT_NE(erf_gtest::abort_message([] { sun_direction(1.0e300, 40.0, 0.0); }).find("beyond 1e15 s"), std::string::npos);
}

TEST(SunOnConductor, TheSolarInputsAreReadAndChecked)
{
    clear_inputs();
    auto read = [] { return SolarSource::read("sun_test.", 0.0); };
    auto message = [&] { return erf_gtest::abort_message([&] { read(); }); };
    // the default, and constant by name, read nothing else
    EXPECT_FALSE(read().follows_sun());
    amrex::ParmParse pt("sun_test");
    pt.add("solar_model", std::string("Constant"));
    pt.add("solar_flux", 900.0);
    EXPECT_FALSE(read().follows_sun());
    pt.add("solar_atmosphere", std::string("clear"));
    EXPECT_NE(message().find("sun_test.solar_atmosphere needs sun_test.solar_model = clear_sky"), std::string::npos) << message();
    pt.remove("solar_atmosphere");
    pt.remove("solar_model");
    pt.add("solar_model", std::string("clouds"));
    EXPECT_NE(message().find("sun_test.solar_model must be constant, clear_sky or erf_radiation, got 'clouds'"), std::string::npos);
    pt.remove("solar_model");
    pt.add("solar_model", std::string("clear_sky"));
    EXPECT_NE(message().find("sun_test.solar_flux cannot be set with sun_test.solar_model = clear_sky"), std::string::npos) << message();
    pt.remove("solar_flux");
    pt.add("solar_atmosphere", std::string("hazy"));
    EXPECT_NE(message().find("sun_test.solar_atmosphere must be clear or industrial, got 'hazy'"), std::string::npos) << message();
    pt.remove("solar_atmosphere");
    EXPECT_NE(message().find("start_datetime must be given"), std::string::npos) << message();
    EXPECT_NE(message().find("sun_test.solar_model = clear_sky"), std::string::npos) << message();
    amrex::ParmParse pg;
    pg.add("start_datetime", std::string("21 June 2026"));
    EXPECT_NE(message().find("start_datetime = \"21 June 2026\" is not of the form"), std::string::npos) << message();
    pg.remove("start_datetime");
    // a day the month does not have is refused, not moved on to 3 March
    pg.add("start_datetime", std::string("2026-02-31 06:00"));
    EXPECT_NE(message().find("start_datetime = \"2026-02-31 06:00:00\" is not a date of the calendar"), std::string::npos) << message();
    pg.remove("start_datetime");
    pg.add("start_datetime", std::string("2026-06-21 06:00"));
    EXPECT_NE(message().find("erf.rad_cons_lat must be given"), std::string::npos) << message();
    amrex::ParmParse pe("erf");
    pe.add("rad_cons_lat", 40.0);
    EXPECT_NE(message().find("erf.rad_cons_lon must be given"), std::string::npos) << message();
    pe.add("rad_cons_lon", 181.0);
    EXPECT_NE(message().find("erf.rad_cons_lon must be in [-180, 180]"), std::string::npos) << message();
    pe.remove("rad_cons_lon");
    pe.add("rad_cons_lon", 0.0);
    pe.remove("rad_cons_lat");
    pe.add("rad_cons_lat", -90.5);
    EXPECT_NE(message().find("erf.rad_cons_lat must be in [-90, 90]"), std::string::npos) << message();
    pe.remove("rad_cons_lat");
    pe.add("rad_cons_lat", 40.0);
    // ERF's overrides of the orbit and a fixed sun are not followed
    for (const char* key : {"rad_orbital_year", "rad_orbital_eccentricity", "rad_orbital_obliquity", "rad_orbital_mvelp",
                            "fixed_solar_zenith_angle"}) {
        pe.add(key, 1990);
        EXPECT_NE(message().find(std::string("erf.") + key + " is not followed by sun_test.solar_model = clear_sky"), std::string::npos)
            << message();
        pe.remove(key);
    }
    EXPECT_EQ(message(), "");
    const SolarSource s = read();
    ASSERT_TRUE(s.follows_sun());
    // 06:00 UTC plus 6 h of model time is the noon of 21 June
    const SunDirection got = s.direction(21600.0), want = sun_direction(june_noon, 40.0, 0.0);
    for (int c = 0; c < 3; ++c) { EXPECT_EQ(got.toward[static_cast<std::size_t>(c)], want.toward[static_cast<std::size_t>(c)]); }
    EXPECT_NE(s.describe().find("latitude 40"), std::string::npos) << s.describe();
    EXPECT_NE(s.describe().find("clear atmosphere"), std::string::npos) << s.describe();
    EXPECT_NE(s.describe().find("2026-06-21 06:00:00 UTC"), std::string::npos) << s.describe();
    // the atmosphere and the elevation are taken
    pt.add("solar_atmosphere", std::string("Industrial"));
    const SolarSource grey = SolarSource::read("sun_test.", 1000.0);
    EXPECT_NEAR(grey.beam(want), 1.10372 * ieee738_solar_flux(altitude_deg(want), SolarAtmosphere::Industrial), 1e-9);
    // eq 20 reaches from sea level to 4000 m
    EXPECT_NE(erf_gtest::abort_message([] { SolarSource::read("sun_test.", 4000.5); })
              .find("sun_test.elevation must be in [-500, 4000] m with sun_test.solar_model = clear_sky"), std::string::npos);
    EXPECT_NE(erf_gtest::abort_message([] { SolarSource::read("sun_test.", -501.0); }).find("sun_test.elevation must be in"), std::string::npos);
    EXPECT_EQ(erf_gtest::abort_message([] { SolarSource::read("sun_test.", 4000.0); }), "");
    pt.remove("solar_atmosphere");
    // with seconds
    pg.remove("start_datetime");
    pg.add("start_datetime", std::string("2026-06-21 11:59:30"));
    EXPECT_EQ(read().direction(30.0).cos_zenith(), want.cos_zenith());
    clear_inputs();
}

TEST(SunOnConductor, TheClearSkyIndexScalesTheFlux)
{
    // the noon of 21 June at 40 N: the sun 73.44 degrees up
    const SolarSource clear(june_noon, 40.0, 0.0, SolarAtmosphere::Clear, 1500.0);
    const SolarSource erf(june_noon, 40.0, 0.0, SolarAtmosphere::Clear, 1500.0, SolarModel::ErfRadiation);
    EXPECT_TRUE(erf.follows_sun());
    EXPECT_TRUE(erf.scaled_by_erf());
    EXPECT_FALSE(clear.scaled_by_erf());
    EXPECT_FALSE(SolarSource().scaled_by_erf());
    const SunDirection noon = erf.direction(0.0);
    const double horizontal = erf.beam(noon) * noon.cos_zenith();
    // IEEE 738's 1025.9 W/m^2 at 73.44 degrees, times 1.14727 at 1500 m, times sin(73.44 deg)
    EXPECT_NEAR(horizontal, 1025.9 * 1.14727 * std::sin(73.44 * deg), 1.0);
    EXPECT_NEAR(erf.clear_sky_index(0.5 * horizontal, noon), 0.5, 1e-14);
    EXPECT_NEAR(erf.clear_sky_index(400.0, noon), 400.0 / horizontal, 1e-14);
    EXPECT_EQ(erf.clear_sky_index(0.0, noon), 0.0);
    EXPECT_EQ(erf.clear_sky_index(horizontal, noon), 1.0);
    // ERF's sky can be clearer than the standard's: the index stops at 1
    EXPECT_EQ(erf.clear_sky_index(1.3 * horizontal, noon), 1.0);
    // the sun on the horizon and below it: no clear-sky flux to scale
    SunDirection set;
    set.toward = {{1.0, 0.0, 0.0}};
    EXPECT_EQ(erf.clear_sky_index(5.0, set), 1.0);
    set.toward = {{std::cos(-5.0 * deg), 0.0, std::sin(-5.0 * deg)}};
    EXPECT_EQ(erf.clear_sky_index(0.0, set), 1.0);
    for (const double bad : {-1.0e-3, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
        const std::string msg = erf_gtest::abort_message([&] { erf.clear_sky_index(bad, noon); });
        EXPECT_NE(msg.find("solar_model = erf_radiation: ERF's shortwave down at a conductor is"), std::string::npos) << bad << ": " << msg;
    }
    // the flux on a conductor is the clear sky's times the index; the constant model has no index
    const std::array<double,3> east{{1.0, 0.0, 0.0}};
    const double full = clear.on_conductor(0.0, noon, east);
    EXPECT_GT(full, 1100.0);
    EXPECT_EQ(erf.on_conductor(0.0, noon, east), full);
    EXPECT_EQ(erf.on_conductor(0.0, noon, east, 1.0), full);
    EXPECT_NEAR(erf.on_conductor(0.0, noon, east, 0.4), 0.4 * full, 1e-12);
    EXPECT_EQ(erf.on_conductor(0.0, noon, east, 0.0), 0.0);
    EXPECT_EQ(SolarSource().on_conductor(812.5, noon, east, 0.4), 812.5);
    EXPECT_NE(erf.describe().find("scaled at each node by ERF's shortwave down"), std::string::npos) << erf.describe();
    EXPECT_EQ(clear.describe().find("scaled"), std::string::npos) << clear.describe();

    // the checkpoint names the model: a clear-sky run does not continue as an erf_radiation run, nor the other way
    EXPECT_EQ(erf.restart_record(), "solar erf_radiation 1782043200");
    auto check = [] (const SolarSource& s, const std::string& record) {
        return erf_gtest::abort_message([&] { std::istringstream in(record); s.check_restart(in, "sun_test.", "chk/thermal"); });
    };
    EXPECT_EQ(check(erf, erf.restart_record()), "");
    std::string msg = check(erf, clear.restart_record());
    EXPECT_NE(msg.find("sun_test.solar_model = erf_radiation, but the checkpoint 'chk/thermal' was written with clear_sky"), std::string::npos) << msg;
    msg = check(clear, erf.restart_record());
    EXPECT_NE(msg.find("sun_test.solar_model = clear_sky, but the checkpoint 'chk/thermal' was written with erf_radiation"), std::string::npos) << msg;
    msg = check(SolarSource(june_noon + 3600.0, 40.0, 0.0, SolarAtmosphere::Clear, 0.0, SolarModel::ErfRadiation), erf.restart_record());
    EXPECT_NE(msg.find("which places the sun for sun_test.solar_model = erf_radiation"), std::string::npos) << msg;
    EXPECT_NE(check(erf, "solar erf_radiation").find("malformed checkpoint"), std::string::npos);

    // the inputs: all that clear_sky needs, and a radiation model that hands its fluxes over
    clear_inputs();
    amrex::ParmParse pt("sun_test"), pe("erf");
    pt.add("solar_model", std::string("ERF_Radiation"));
    amrex::ParmParse().add("start_datetime", std::string("2026-06-21 12:00"));
    pe.add("rad_cons_lat", 40.0);
    pe.add("rad_cons_lon", 0.0);
    auto message = [] { return erf_gtest::abort_message([] { SolarSource::read("sun_test.", 1500.0); }); };
    EXPECT_NE(message().find("erf.radiation_model must be TwoStream or RRTMGP, got 'none' (needed by sun_test.solar_model = erf_radiation)"),
              std::string::npos) << message();
    pe.add("radiation_model", std::string("Simple"));
    EXPECT_NE(message().find("erf.radiation_model must be TwoStream or RRTMGP, got 'simple'"), std::string::npos) << message();
    pe.remove("radiation_model");
    pt.add("solar_flux", 900.0);
    EXPECT_NE(message().find("sun_test.solar_flux cannot be set with sun_test.solar_model = erf_radiation"), std::string::npos) << message();
    pt.remove("solar_flux");
    pe.add("fixed_solar_zenith_angle", 0.5);
    EXPECT_NE(message().find("erf.fixed_solar_zenith_angle is not followed by sun_test.solar_model = erf_radiation"), std::string::npos) << message();
    pe.remove("fixed_solar_zenith_angle");
    // the two-stream model without its shortwave has no sun to hand over
    pe.add("radiation_model", std::string("TwoStream"));
    amrex::ParmParse("erf.radiation").add("sw_enabled", false);
    EXPECT_NE(message().find("erf.radiation.sw_enabled must be true (needed by sun_test.solar_model = erf_radiation)"), std::string::npos) << message();
    amrex::ParmParse("erf.radiation").remove("sw_enabled");
    amrex::ParmParse("erf.radiation").add("sw_enabled", true);
    EXPECT_EQ(message(), "");
    amrex::ParmParse("erf.radiation").remove("sw_enabled");
    pe.remove("radiation_model");
    for (const char* model : {"TwoStream", "rrtmgp"}) {
        pe.add("radiation_model", std::string(model));
        EXPECT_EQ(message(), "") << model;
        const SolarSource s = SolarSource::read("sun_test.", 1500.0);
        EXPECT_TRUE(s.scaled_by_erf()) << model;
        EXPECT_EQ(s.restart_record(), "solar erf_radiation 1782043200");
        pe.remove("radiation_model");
    }
    // clear_sky does not ask for a radiation model
    pt.remove("solar_model");
    pt.add("solar_model", std::string("clear_sky"));
    EXPECT_EQ(message(), "");
    clear_inputs();
}

TEST(SunOnConductor, TheIndexIsSampledFromErfsFluxes)
{
    // 8 x 8 x 8 cells of 100 x 100 x 25 m in two boxes; the fluxes as ERF holds them: four components, one ghost cell
    const amrex::Box dom(amrex::IntVect(0, 0, 0), amrex::IntVect(7, 7, 7));
    amrex::Geometry geom;
    geom.define(dom, amrex::RealBox({0.0, 0.0, 0.0}, {800.0, 800.0, 200.0}), 0, {1, 1, 0});
    amrex::BoxArray ba(dom);
    ba.maxSize(amrex::IntVect(4, 8, 8));
    amrex::MultiFab fluxes(ba, amrex::DistributionMapping(ba), StructureRadiation::num_comp, 1);
    fluxes.setVal(amrex::Real(-7.0));
    const SolarSource erf(june_noon, 40.0, 0.0, SolarAtmosphere::Clear, 0.0, SolarModel::ErfRadiation);
    const double horizontal = erf.beam(erf.direction(0.0)) * erf.direction(0.0).cos_zenith();
    // the shortwave down falls by 40 W/m^2 per layer toward the ground; the other components hold values that would
    // give another index (an index above 1, or an abort)
    for (int k = -1; k <= 8; ++k) {
        set_layer(fluxes, k, StructureRadiation::sw_down, static_cast<amrex::Real>(300.0 + 40.0 * k));
        set_layer(fluxes, k, StructureRadiation::sw_up, amrex::Real(5000.0));
        set_layer(fluxes, k, StructureRadiation::lw_down, amrex::Real(4000.0));
        set_layer(fluxes, k, StructureRadiation::lw_up, amrex::Real(-3.0));
    }
    const StructureRadiation view{fluxes, true, true};
    // at a cell centre (k = 2: 62.5 m), midway between two centres (75 m), a quarter of the way (93.75 m), in the other box
    const std::vector<amrex::Real> pos{150.0, 250.0, 62.5,   250.0, 450.0, 75.0,   650.0, 350.0, 93.75,   400.0, 400.0, 187.5};
    const std::vector<double> index = erf.clear_sky_indices(&view, nullptr, geom, pos, 0.0);
    ASSERT_EQ(index.size(), 4u);
    const double tol = (sizeof(amrex::Real) == 4) ? 1e-6 : 1e-13;
    EXPECT_NEAR(index[0], 380.0 / horizontal, tol);
    EXPECT_NEAR(index[1], 400.0 / horizontal, tol);
    EXPECT_NEAR(index[2], 430.0 / horizontal, tol);
    EXPECT_NEAR(index[3], 580.0 / horizontal, tol);
    for (const double x : index) { EXPECT_GT(x, 0.3); EXPECT_LT(x, 0.7); }
    // the sun of the time given: six hours later it is lower and the same shortwave is a larger part of the clear sky's
    const std::vector<double> evening = erf.clear_sky_indices(&view, nullptr, geom, pos, 21600.0);
    const double low = erf.beam(erf.direction(21600.0)) * erf.direction(21600.0).cos_zenith();
    ASSERT_GT(low, 0.0);
    EXPECT_LT(low, 0.3 * horizontal);
    EXPECT_NEAR(evening[0], std::min(1.0, 380.0 / low), tol);
    EXPECT_EQ(evening[3], 1.0);
    // without fluxes (the first step of a run or of a restart) and with the clear-sky model every index is 1
    for (const double x : erf.clear_sky_indices(nullptr, nullptr, geom, pos, 0.0)) { EXPECT_EQ(x, 1.0); }
    const SolarSource clear(june_noon, 40.0, 0.0, SolarAtmosphere::Clear, 0.0);
    for (const double x : clear.clear_sky_indices(&view, nullptr, geom, pos, 0.0)) { EXPECT_EQ(x, 1.0); }
    EXPECT_EQ(SolarSource().clear_sky_indices(&view, nullptr, geom, pos, 0.0).size(), 4u);
    // below the lowest cell centre (12.5 m) and above the highest (187.5 m) the value is that of the centre: an
    // extrapolation would give 284 and 588 W/m^2 here, and less than nothing under a thick layer
    const std::vector<double> ends = erf.clear_sky_indices(&view, nullptr, geom, {150.0, 250.0, 2.5,   150.0, 250.0, 195.0}, 0.0);
    EXPECT_NEAR(ends[0], 300.0 / horizontal, tol);
    EXPECT_NEAR(ends[1], 580.0 / horizontal, tol);

    // a domain that is not periodic: the ghost cells outside it hold nothing (0 here). A point within half a cell
    // of a side takes the value at the outermost centres, not a mean with the ghost cells
    amrex::Geometry walls;
    walls.define(dom, amrex::RealBox({0.0, 0.0, 0.0}, {800.0, 800.0, 200.0}), 0, {0, 0, 0});
    amrex::MultiFab inside(ba, amrex::DistributionMapping(ba), StructureRadiation::num_comp, 1);
    inside.setVal(amrex::Real(0.0));
    inside.setVal(amrex::Real(450.0), dom, StructureRadiation::sw_down, 1, amrex::IntVect(1));
    const StructureRadiation walled{inside, true, true};
    // a view without the shortwave is refused where it is read
    const StructureRadiation dark{inside, false, true};
    EXPECT_NE(erf_gtest::abort_message([&] { erf.clear_sky_indices(&dark, nullptr, walls, {400.0, 400.0, 62.5}, 0.0); })
              .find("ERF's radiation model computes no shortwave"), std::string::npos);
    const std::vector<double> edge = erf.clear_sky_indices(&walled, nullptr, walls, {10.0, 250.0, 62.5,   795.0, 790.0, 62.5,   400.0, 3.0, 5.0}, 0.0);
    for (const double x : edge) { EXPECT_NEAR(x, 450.0 / horizontal, tol); }

    // a thick layer at the ground: the cell values are not negative, and neither is the index
    set_layer(fluxes, 0, StructureRadiation::sw_down, amrex::Real(1.0));
    EXPECT_NEAR(erf.clear_sky_indices(&view, nullptr, geom, {150.0, 250.0, 2.5}, 0.0)[0], 1.0 / horizontal, tol);
    // a shortwave that is not finite is refused where it is read
    set_layer(fluxes, 2, StructureRadiation::sw_down, std::numeric_limits<amrex::Real>::quiet_NaN());
    EXPECT_NE(erf_gtest::abort_message([&] { erf.clear_sky_indices(&view, nullptr, geom, pos, 0.0); })
              .find("ERF's shortwave down at a conductor is"), std::string::npos);
}
