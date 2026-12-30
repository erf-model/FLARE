/**
 * @file ERF_SunOnConductor.cpp
 * @brief The sun's direction at a date and place, IEEE Std 738-2012's clear-sky flux, and the part that falls across a conductor
 */
#include "ERF_SunOnConductor.H"

#include <AMReX.H>
#include <AMReX_BLassert.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_ParmParse.H>

// after the AMReX headers: ERF_EpochTime.H uses their qualifiers without including them
#include <ERF_ActuatorSampling.H>
#include <ERF_EpochTime.H>
#include <ERF_StructureModel.H>
#include <ERF_OrbCosZenith.H>

#include <algorithm>
#include <cmath>
#include <ctime>
#include <istream>
#include <sstream>

namespace erf_conductors {

namespace {

constexpr double pi = 3.14159265358979323846;
constexpr double deg = pi / 180.0;

// "not given" for orbital_params(): it then takes the orbit of the year
constexpr double orbit_of_the_year = -9999.0;

} // namespace

SunDirection sun_direction_at (double calday, double declination, double latitude_deg, double longitude_deg)
{
    const double lat = latitude_deg * deg, lon = longitude_deg * deg;
    // the hour angle of orbital_cos_zenith_instant(): cos(H) = -cos(2 pi f + lon)
    const double H = (calday - std::floor(calday)) * 2.0 * pi + lon - pi;
    const double sd = std::sin(declination), cd = std::cos(declination);
    const double sl = std::sin(lat), cl = std::cos(lat);
    SunDirection s;
    s.toward = {{-cd * std::sin(H), cl * sd - sl * cd * std::cos(H), sl * sd + cl * cd * std::cos(H)}};
    return s;
}

SunDirection sun_direction (double epoch_time, double latitude_deg, double longitude_deg)
{
    // the calendar date (UTC), as ERF's radiation models form it
    // beyond +-1e15 s no calendar holds the date, and the cast to time_t below would not be defined
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(std::isfinite(epoch_time) && std::abs(epoch_time) <= 1.0e15,
                                     "sun_direction: the time is not finite, or beyond 1e15 s from 1970");
    std::time_t stamp = static_cast<std::time_t>(std::floor(epoch_time));
    std::tm date{};
#if defined(_WIN32)
    const bool known = gmtime_s(&date, &stamp) == 0;
#else
    const bool known = gmtime_r(&stamp, &date) != nullptr;
#endif
    if (!known) { amrex::Abort("sun_direction: the time " + std::to_string(epoch_time) + " s after 1970 has no calendar date"); }
    int year = date.tm_year + 1900;
    const int sec = date.tm_hour * 3600 + date.tm_min * 60 + date.tm_sec;
    double calday = orbital_calday(year, date.tm_mon + 1, date.tm_mday, sec) + (epoch_time - std::floor(epoch_time)) / 86400.0;

    double eccen = orbit_of_the_year, obliq = orbit_of_the_year, mvelp = orbit_of_the_year;
    double obliqr = 0.0, lambm0 = 0.0, mvelpp = 0.0;
    orbital_params(year, eccen, obliq, mvelp, obliqr, lambm0, mvelpp);
    double declination = 0.0, distance_factor = 1.0;
    orbital_decl(calday, eccen, mvelpp, lambm0, obliqr, declination, distance_factor);
    return sun_direction_at(calday, declination, latitude_deg, longitude_deg);
}

double ieee738_solar_flux (double altitude_deg, SolarAtmosphere atmosphere)
{
    if (!(altitude_deg > 0.0)) { return 0.0; }
    // IEEE Std 738-2012 Table 3, SI: A to G
    static constexpr double clear[7] = {-42.2391, 63.8044, -1.9220, 3.46921e-2, -3.61118e-4, 1.94318e-6, -4.07608e-9};
    static constexpr double industrial[7] = {53.1821, 14.2110, 6.6138e-1, -3.1658e-2, 5.4654e-4, -4.3446e-6, 1.3236e-8};
    const double* c = (atmosphere == SolarAtmosphere::Clear) ? clear : industrial;
    const double h = std::min(altitude_deg, 90.0);
    double q = c[6];
    for (int k = 5; k >= 0; --k) { q = q * h + c[k]; }                                                         // eq 18
    return std::max(q, 0.0);
}

double ieee738_solar_elevation_factor (double elevation)
{
    return 1.0 + 1.148e-4 * elevation - 1.108e-8 * elevation * elevation;                                     // eq 20
}

double sun_across_axis (double beam_flux, const SunDirection& sun, const std::array<double,3>& axis)
{
    if (!(sun.cos_zenith() > 0.0)) { return 0.0; }
    const double along = sun.toward[0] * axis[0] + sun.toward[1] * axis[1] + sun.toward[2] * axis[2];
    return beam_flux * std::sqrt(std::max(0.0, 1.0 - along * along));
}

SolarSource::SolarSource (double start_epoch, double latitude_deg, double longitude_deg, SolarAtmosphere atmosphere, double elevation,
                          SolarModel model)
    : m_model(model), m_start_epoch(start_epoch), m_lat(latitude_deg), m_lon(longitude_deg),
      m_atmosphere(atmosphere), m_elevation_factor(ieee738_solar_elevation_factor(elevation))
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(model != SolarModel::Constant, "SolarSource: the constant model takes no date");
}

SolarSource SolarSource::read (const std::string& prefix, double elevation)
{
    std::string p = prefix;
    if (!p.empty() && p.back() == '.') { p.pop_back(); }
    amrex::ParmParse pp(p);
    std::string model = "constant";
    pp.query("solar_model", model);
    model = amrex::toLower(model);
    if (model != "constant" && model != "clear_sky" && model != "erf_radiation") {
        amrex::Abort(prefix + "solar_model must be constant, clear_sky or erf_radiation, got '" + model + "'");
    }
    std::string air = "clear";
    const bool air_given = pp.query("solar_atmosphere", air) != 0;
    if (model == "constant") {
        if (air_given) { amrex::Abort(prefix + "solar_atmosphere needs " + prefix + "solar_model = clear_sky or erf_radiation"); }
        return SolarSource();
    }
    air = amrex::toLower(air);
    if (air != "clear" && air != "industrial") {
        amrex::Abort(prefix + "solar_atmosphere must be clear or industrial, got '" + air + "'");
    }
    if (pp.contains("solar_flux")) {
        amrex::Abort(prefix + "solar_flux cannot be set with " + prefix + "solar_model = " + model + ", which works the flux out "
                     "from the sun's altitude; remove it, or use solar_model = constant");
    }

    const std::string why = " (needed by " + prefix + "solar_model = " + model + ")";
    // eq 20 is fitted to 0 to 4000 m (Table H.5) and turns down above 5180 m
    if (!(elevation >= -500.0 && elevation <= 4000.0)) {
        amrex::Abort(prefix + "elevation must be in [-500, 4000] m with " + prefix + "solar_model = " + model + ", got "
                     + std::to_string(elevation));
    }
    std::string start;
    if (!amrex::ParmParse().query("start_datetime", start)) {
        amrex::Abort("start_datetime must be given as \"YYYY-MM-DD HH:MM[:SS]\" in UTC" + why);
    }
    if (start.length() == 16) { start += ":00"; }
    const std::time_t t0 = (start.length() == 19) ? getEpochTime(start, "%Y-%m-%d %H:%M:%S") : std::time_t(-1);
    if (t0 == std::time_t(-1)) {
        amrex::Abort("start_datetime = \"" + start + "\" is not of the form \"YYYY-MM-DD HH:MM[:SS]\"" + why);
    }
    // the parser takes any day up to 31 and the calendar then moves it on (31 February to 3 March)
    if (getTimestamp(static_cast<double>(t0), "%Y-%m-%d %H:%M:%S", false) != start) {
        amrex::Abort("start_datetime = \"" + start + "\" is not a date of the calendar" + why);
    }
    amrex::ParmParse pe("erf");
    // the orbit here is the calendar year's and the sun moves: ERF's overrides of either are not followed
    for (const char* key : {"rad_orbital_year", "rad_orbital_eccentricity", "rad_orbital_obliquity", "rad_orbital_mvelp",
                            "fixed_solar_zenith_angle"}) {
        if (pe.contains(key)) {
            amrex::Abort(std::string("erf.") + key + " is not followed by " + prefix + "solar_model = " + model + ", which places the "
                         "sun by the calendar date; remove it, or use solar_model = constant");
        }
    }
    double lat = 0.0, lon = 0.0;
    if (!pe.query("rad_cons_lat", lat)) { amrex::Abort("erf.rad_cons_lat must be given: the lines' latitude in degrees" + why); }
    if (!pe.query("rad_cons_lon", lon)) { amrex::Abort("erf.rad_cons_lon must be given: the lines' longitude in degrees, east positive" + why); }
    if (!(std::isfinite(lat) && lat >= -90.0 && lat <= 90.0)) { amrex::Abort("erf.rad_cons_lat must be in [-90, 90] degrees" + why); }
    if (!(std::isfinite(lon) && lon >= -180.0 && lon <= 180.0)) { amrex::Abort("erf.rad_cons_lon must be in [-180, 180] degrees" + why); }
    if (model == "erf_radiation") {
        // the models that hand their fluxes to a structure model (StructureStep::radiation): without one the
        // index would stay at 1 and the run would be a clear-sky run under another name
        std::string rad = "none";
        pe.query("radiation_model", rad);
        rad = amrex::toLower(rad);
        if (rad != "twostream" && rad != "rrtmgp") {
            amrex::Abort("erf.radiation_model must be TwoStream or RRTMGP, got '" + rad + "'" + why);
        }
        // without the shortwave the two-stream model's flux is zero by day, and so would the conductors' sun be
        bool sw = true;
        amrex::ParmParse("erf.radiation").query("sw_enabled", sw);
        if (rad == "twostream" && !sw) { amrex::Abort("erf.radiation.sw_enabled must be true" + why); }
    }
    return SolarSource(static_cast<double>(t0), lat, lon, (air == "clear") ? SolarAtmosphere::Clear : SolarAtmosphere::Industrial,
                       elevation, (model == "erf_radiation") ? SolarModel::ErfRadiation : SolarModel::ClearSky);
}

double SolarSource::beam (const SunDirection& sun) const
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(follows_sun(), "SolarSource::beam: only with solar_model = clear_sky or erf_radiation");
    const double altitude = std::asin(std::max(-1.0, std::min(1.0, sun.cos_zenith()))) / deg;
    return m_elevation_factor * ieee738_solar_flux(altitude, m_atmosphere);
}

SunDirection SolarSource::direction (double time) const
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(follows_sun(), "SolarSource::direction: only with solar_model = clear_sky or erf_radiation");
    return sun_direction(m_start_epoch + time, m_lat, m_lon);
}

double SolarSource::on_conductor (double solar_flux, const SunDirection& sun, const std::array<double,3>& axis, double index) const
{
    return follows_sun() ? index * sun_across_axis(beam(sun), sun, axis) : solar_flux;
}

double SolarSource::clear_sky_index (double sw_down, const SunDirection& sun) const
{
    if (!(sw_down >= 0.0) || !std::isfinite(sw_down)) {
        amrex::Abort("solar_model = erf_radiation: ERF's shortwave down at a conductor is " + std::to_string(sw_down) +
                     " W/m^2, not a finite value of 0 or more");
    }
    const double horizontal = beam(sun) * sun.cos_zenith();
    if (!(horizontal > 0.0)) { return 1.0; }
    return std::min(1.0, sw_down / horizontal);
}

std::vector<double> SolarSource::clear_sky_indices (const StructureRadiation* radiation, const amrex::MultiFab* z_phys_nd,
                                                    const amrex::Geometry& geom, const std::vector<amrex::Real>& pos, double time) const
{
    std::vector<double> index(pos.size() / 3, 1.0);
    if (!scaled_by_erf() || radiation == nullptr) { return index; }
    // a radiation model that does not compute the shortwave holds zero there by day too
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(radiation->shortwave,
        "solar_model = erf_radiation: ERF's radiation model computes no shortwave (erf.radiation.sw_enabled must be true)");
    // The sampler reads the cells around a point. Beyond the outermost cell centres of a side that is not periodic
    // it would read the ghost cells there, which the radiation does not fill, and below the lowest and above the
    // highest centre it extrapolates, to below zero under a thick layer. The points are held at those centres
    // instead: across a side that is not periodic, and in the height on a mesh of uniform layers.
    std::vector<amrex::Real> at(pos);
    for (int d = 0; d < 3; ++d) {
        if (d < 2 ? geom.isPeriodic(d) : (z_phys_nd != nullptr)) { continue; }
        const amrex::Real lo = geom.ProbLo(d) + amrex::Real(0.5) * geom.CellSize(d), hi = geom.ProbHi(d) - amrex::Real(0.5) * geom.CellSize(d);
        for (std::size_t p = 0; p < index.size(); ++p) {
            at[3*p+static_cast<std::size_t>(d)] = std::max(lo, std::min(hi, at[3*p+static_cast<std::size_t>(d)]));
        }
    }
    std::vector<amrex::Real> sw;
    erf_actuator::sample_cell_scalar(radiation->fluxes, StructureRadiation::sw_down, z_phys_nd, geom, at, sw);
    const SunDirection sun = direction(time);
    for (std::size_t p = 0; p < index.size(); ++p) {
        // over terrain the heights of the centres are the mesh's, and an extrapolated value stops at zero
        index[p] = clear_sky_index(std::isfinite(sw[p]) ? std::max(0.0, static_cast<double>(sw[p])) : static_cast<double>(sw[p]), sun);
    }
    return index;
}

double SolarSource::on_conductor (double solar_flux, double time, const std::array<double,3>& axis) const
{
    return follows_sun() ? on_conductor(solar_flux, direction(time), axis) : solar_flux;
}

std::string SolarSource::restart_record () const
{
    if (!follows_sun()) { return "solar constant"; }
    std::ostringstream os;
    os << "solar " << (scaled_by_erf() ? "erf_radiation " : "clear_sky ") << std::llround(m_start_epoch);
    return os.str();
}

void SolarSource::check_restart (std::istream& in, const std::string& prefix, const std::string& file) const
{
    std::string tag, model;
    if (!(in >> tag)) { return; }                                  // written before the record existed
    if (tag != "solar" || !(in >> model) || (model != "constant" && model != "clear_sky" && model != "erf_radiation")) {
        amrex::Abort("malformed checkpoint '" + file + "': its solar record");
    }
    const std::string mine = scaled_by_erf() ? "erf_radiation" : (follows_sun() ? "clear_sky" : "constant");
    if (model != mine) {
        amrex::Abort(prefix + "solar_model = " + mine + ", but the checkpoint '" + file + "' was written with " + model +
                     ": a restart keeps the solar model (its logs' rows and the sun's flux depend on it); give the value of the run being restarted");
    }
    if (!follows_sun()) { return; }
    long long epoch = 0;
    if (!(in >> epoch)) { amrex::Abort("malformed checkpoint '" + file + "': its solar record"); }
    if (epoch != std::llround(m_start_epoch)) {
        amrex::Abort("start_datetime = \"" + getTimestamp(m_start_epoch, "%Y-%m-%d %H:%M:%S", false) + "\", but the checkpoint '" + file +
                     "' was written with \"" + getTimestamp(static_cast<double>(epoch), "%Y-%m-%d %H:%M:%S", false) + "\": a restart keeps "
                     "the start of the run, which places the sun for " + prefix + "solar_model = " + mine);
    }
}

std::string SolarSource::describe () const
{
    if (!follows_sun()) { return "the sun's flux is solar_flux at every node and time"; }
    std::ostringstream os;
    os << "the sun's flux is IEEE 738's for a " << ((m_atmosphere == SolarAtmosphere::Clear) ? "clear" : "industrial")
       << " atmosphere, times " << m_elevation_factor << " for the elevation, by the date from " << getTimestamp(m_start_epoch, "%Y-%m-%d %H:%M:%S", false)
       << " UTC at latitude " << m_lat << ", longitude " << m_lon << " deg (zero below the horizon, x east and y north)";
    if (scaled_by_erf()) {
        os << ", scaled at each node by ERF's shortwave down over the clear sky's on a horizontal surface (at most 1; 1 until ERF's "
              "radiation has run)";
    }
    return os.str();
}

} // namespace erf_conductors
