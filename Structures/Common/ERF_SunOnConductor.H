#ifndef ERF_SUN_ON_CONDUCTOR_H
#define ERF_SUN_ON_CONDUCTOR_H

/**
 * @file ERF_SunOnConductor.H
 * @brief The sun's direction at a date and place, and the part of its beam that falls across a conductor
 *
 * The conductor heat balance (ERF_LineHeatBalance.H) takes the sun's flux normal to the conductor. With
 * <prefix>solar_model = constant that flux is the input solar_flux at every node and time. With
 * <prefix>solar_model = clear_sky the flux on a surface that faces the sun is IEEE Std 738-2012's for the
 * sun's altitude, a clear or an industrial atmosphere and the lines' elevation (eqs 18 to 20, Tables 3 and 4),
 * and this file gives the part normal to each node's axis: that flux times the sine of the angle between the
 * beam and the axis while the sun is above the horizon, and 0 below it. The sun's direction comes from the
 * run's date and time (start_datetime, UTC, plus the model time) and one latitude and longitude
 * (erf.rad_cons_lat, erf.rad_cons_lon), with the declination and the formula for the cosine of the zenith
 * angle that ERF's radiation models use (ERF_OrbCosZenith.H), so the sun is where those models have it by default; a run that sets
 * erf.rad_orbital_* or erf.fixed_solar_zenith_angle is refused.
 * With <prefix>solar_model = erf_radiation that clear-sky flux is scaled, node by node, by a clear-sky index:
 * the shortwave down ERF's radiation model has at the node (StructureStep::radiation, on a horizontal
 * surface, clouds included) over the clear sky's flux on a horizontal surface, never above 1. The beam keeps
 * its direction; ERF's clouds and aerosols dim it.
 * The grid's x axis is taken as east and its y axis as north.
 *
 * The conductor model (Conductors/ERF_LineThermal.H) and the ratings along a route
 * (Ratings/ERF_LineRatings.H) share it.
 */

#include <array>
#include <iosfwd>
#include <string>
#include <vector>

#include <AMReX_REAL.H>

namespace amrex { class MultiFab; class Geometry; }
struct StructureRadiation;

namespace erf_conductors {

/** Where the sun's flux on a conductor comes from: <prefix>solar_model. */
enum class SolarModel { Constant, ClearSky, ErfRadiation };

/** The air's clarity for the clear-sky flux: <prefix>solar_atmosphere (IEEE Std 738-2012 Table 3). */
enum class SolarAtmosphere { Clear, Industrial };

/** The sun as seen from a place: the unit vector toward it (east, north, up); its third component is the cosine of the zenith angle. */
struct SunDirection
{
    std::array<double,3> toward{{0.0, 0.0, 1.0}};
    double cos_zenith () const { return toward[2]; }
};

/**
 * The direction of the sun at a UTC epoch time [s since 1970-01-01 00:00] and a place.
 *
 * The declination is orbital_decl()'s for the calendar year of the time (orbital_params()), and the hour
 * angle is that of orbital_cos_zenith_instant(): H = 2 pi f + longitude - pi with f the fraction of the UTC
 * day, 0 when the sun crosses the meridian and positive after it. There is no equation of time, as in ERF's
 * radiation models. The components are
 *   east  = -cos(decl) sin(H),
 *   north =  cos(lat) sin(decl) - sin(lat) cos(decl) cos(H),
 *   up    =  sin(lat) sin(decl) + cos(lat) cos(decl) cos(H).
 *
 * @param[in] epoch_time     [s]
 * @param[in] latitude_deg   north positive, in [-90, 90]
 * @param[in] longitude_deg  east positive, in [-180, 180]
 */
SunDirection sun_direction (double epoch_time, double latitude_deg, double longitude_deg);

/**
 * The same from the day of the year with the UTC time of day as its fraction (1.0 at 00:00 on 1 January)
 * and the declination [rad]: the part of sun_direction() after the calendar.
 */
SunDirection sun_direction_at (double calday, double declination, double latitude_deg, double longitude_deg);

/**
 * The heat flux a surface at sea level receives when it faces a sun at the given altitude [W/m^2]:
 * IEEE Std 738-2012 eq 18 with the SI coefficients of Table 3, a sixth-degree polynomial in the altitude in
 * degrees. 0 for a sun at or below the horizon, and where the fit is negative (a clear atmosphere below 0.7
 * degrees). The standard tabulates it from 5 to 90 degrees (Table H.4).
 */
double ieee738_solar_flux (double altitude_deg, SolarAtmosphere atmosphere);

/**
 * The factor on that flux at an elevation [m] above sea level: IEEE Std 738-2012 eq 20 with Table 4,
 * 1 + 1.148e-4 H - 1.108e-8 H^2 (1.10 at 1000 m, 1.19 at 2000 m, 1.28 at 4000 m, the range of Table H.5).
 */
double ieee738_solar_elevation_factor (double elevation);

/**
 * The part of the sun's beam normal to a conductor [W/m^2]: beam_flux times sin(theta), theta the angle
 * between the beam and the conductor's axis (a unit vector, x east, y north, z up); 0 when the sun is at or
 * below the horizon. For a level conductor it is IEEE Std 738's sin(arccos(cos(Hc) cos(Zc - Zl))).
 *
 * @param[in] beam_flux  the beam's flux on a surface that faces the sun [W/m^2]
 */
double sun_across_axis (double beam_flux, const SunDirection& sun, const std::array<double,3>& axis);

/**
 * The solar setting of a model: read once, then asked for the flux at each node.
 */
class SolarSource
{
public:
    /** The constant flux: on_conductor() returns the flux it is given. */
    SolarSource () = default;

    /**
     * The clear sky by date: start_epoch [s] is the UTC epoch time of model time 0, elevation [m] the lines'
     * above sea level. With model = ErfRadiation the flux is scaled by the clear-sky index of each node.
     */
    SolarSource (double start_epoch, double latitude_deg, double longitude_deg, SolarAtmosphere atmosphere, double elevation,
                 SolarModel model = SolarModel::ClearSky);

    /**
     * Read <prefix>solar_model (constant, clear_sky or erf_radiation; prefix as "conductors.thermal."). With
     * erf_radiation it needs all that clear_sky needs and erf.radiation_model = TwoStream or RRTMGP, the models
     * that hand over their fluxes (with TwoStream, erf.radiation.sw_enabled must not be false). With clear_sky it
     * also reads <prefix>solar_atmosphere (clear or industrial), start_datetime ("YYYY-MM-DD HH:MM[:SS]",
     * UTC), erf.rad_cons_lat and erf.rad_cons_lon, and aborts, naming the key, when one is missing or out of
     * range, when <prefix>solar_flux is set (the model works the flux out), and with constant when
     * <prefix>solar_atmosphere is set.
     *
     * @param[in] elevation  the lines' elevation above sea level [m] (<prefix>elevation, read by the caller);
     *                       with clear_sky it must be in [-500, 4000] m, the reach of eq 20
     */
    static SolarSource read (const std::string& prefix, double elevation);

    /** The sun is placed by the date: clear_sky and erf_radiation. */
    bool follows_sun () const { return m_model != SolarModel::Constant; }

    /** The clear sky's flux is scaled by ERF's shortwave: erf_radiation. */
    bool scaled_by_erf () const { return m_model == SolarModel::ErfRadiation; }

    /**
     * The clear-sky index for a shortwave down on a horizontal surface [W/m^2] under the given sun:
     * sw_down / (beam(sun) cos(zenith)), and 1 where that is above 1 or the clear sky has no flux on a
     * horizontal surface (a sun at or below the horizon, where the beam is zero as well). Aborts when sw_down
     * is negative or not finite. Only with follows_sun().
     */
    double clear_sky_index (double sw_down, const SunDirection& sun) const;

    /**
     * The clear-sky index at each of n points (pos: 3 n coordinates [m]) at a model time [s]. The shortwave
     * down is sampled from ERF's fluxes as a cell value is (bilinear in the horizontal, linear in the height);
     * a cell holds the flux through its lower face, so the value is that of half a cell below the point. A
     * point beyond the outermost cell centres takes the value at those centres: across a side that is not
     * periodic, and in the height on a mesh of uniform layers; over terrain the sampler extrapolates in the
     * height and the value stops at zero. The
     * sun is that of `time`, the start of the model's step, the nearest the model has to the radiation call
     * that computed the fluxes (the step before). Every entry is 1 when the model is not erf_radiation or
     * ERF has no fluxes yet (radiation == nullptr: the first step of a run or of a restart). The same on
     * every rank; collective.
     */
    std::vector<double> clear_sky_indices (const StructureRadiation* radiation, const amrex::MultiFab* z_phys_nd,
                                           const amrex::Geometry& geom, const std::vector<amrex::Real>& pos, double time) const;

    /** The sun's direction at a model time [s]; only with follows_sun(). */
    SunDirection direction (double time) const;

    /** The flux on a surface that faces the given sun [W/m^2]: eq 18 times eq 20; only with follows_sun(). */
    double beam (const SunDirection& sun) const;

    /**
     * The flux normal to a conductor with the given axis at a model time [W/m^2]: solar_flux itself with the
     * constant model, sun_across_axis(beam, direction(time), axis) with the clear sky.
     */
    double on_conductor (double solar_flux, double time, const std::array<double,3>& axis) const;

    /**
     * The same with the direction already found (one direction serves every node of a step), times the
     * node's clear-sky index (clear_sky_index(); 1 for the clear sky itself). The constant model ignores the index.
     */
    double on_conductor (double solar_flux, const SunDirection& sun, const std::array<double,3>& axis, double index = 1.0) const;

    /** One line for the start-up print. */
    std::string describe () const;

    /**
     * The line a checkpoint keeps of this setting: "solar constant", or "solar clear_sky <epoch of time 0>"
     * (erf_radiation in place of clear_sky for that model).
     * A restart must find the same model and the same start of the run (check_restart()).
     */
    std::string restart_record () const;

    /**
     * Compare the next record of a checkpoint with this setting and abort, naming <prefix>solar_model or
     * start_datetime, when it differs: a changed model changes the width of the logs' rows, and a changed
     * start moves the sun. A stream with no record (a checkpoint written before the record existed) passes.
     *
     * @param[in] in      the checkpoint, placed after everything read before the record
     * @param[in] prefix  the model's prefix, as "conductors.thermal."
     * @param[in] file    the checkpoint file's name, for the message
     */
    void check_restart (std::istream& in, const std::string& prefix, const std::string& file) const;

private:
    SolarModel m_model{SolarModel::Constant};
    double m_start_epoch{0.0};
    double m_lat{0.0};
    double m_lon{0.0};
    SolarAtmosphere m_atmosphere{SolarAtmosphere::Clear};
    double m_elevation_factor{1.0};
};

} // namespace erf_conductors

#endif
