#ifndef ERF_LINE_HEAT_BALANCE_H
#define ERF_LINE_HEAT_BALANCE_H

/**
 * @file ERF_LineHeatBalance.H
 * @brief The heat balance of a conductor (IEEE Std 738-2023): its terms, its steady temperature and its rating
 *
 * Plain functions of the conductor's data and the weather at a point, without a line or MoorDyn: the conductor
 * model's temperatures (Conductors/ERF_LineThermal.H) and the ratings along a route (Ratings/ERF_LineRatings.H) share them.
 * A conductor with a polymer cover (LineThermalProps::cover) adds the heat conduction of ERF_WireCover.H.
 */

#include <array>
#include <functional>
#include <string>
#include <vector>

namespace erf_conductors {

/// No conductor survives this temperature [C]: a solve that does not stop below it has gone wrong.
constexpr double solver_T_ceiling = 3000.0;
/// The lowest air or conductor temperature the solver looks at [C].
constexpr double solver_T_floor = -150.0;

/// The air's film properties of IEEE Std 738-2023 (SI): viscosity [kg/(m s)], density [kg/m^3], conductivity [W/(m K)].
struct AirFilm { double mu{0.0}, rho{0.0}, k{0.0}; };

/**
 * The air's properties at the film temperature T_film [C] (the mean of the conductor's and the air's) and
 * the elevation [m] above sea level: IEEE Std 738-2023 eqs 13, 15 and 17.
 */
AirFilm ieee738_air (double T_film, double elevation);

/** The wind direction factor K_angle of IEEE Std 738-2023 eq 19; phi [rad] is the angle between the wind and the conductor's axis. */
double ieee738_wind_angle_factor (double phi);

/**
 * The convective heat the conductor gives the air [W/m], IEEE Std 738-2023 eq 6: the larger in magnitude of forced
 * convection (the larger of eqs 9 and 10) and natural convection (eq 7), at the film temperature
 * (T + T_a)/2. Negative when the air is hotter than the conductor: the same correlations with the sign
 * of T - T_a (an extension of the standard, which states them for a conductor hotter than the air).
 *
 * @param[in] D          diameter [m]
 * @param[in] V          wind speed [m/s] (>= 0)
 * @param[in] phi        angle between the wind and the conductor's axis [rad]
 * @param[in] T, T_a     the conductor's and the air's temperature [C]
 * @param[in] elevation  above sea level [m]
 */
double ieee738_convection (double D, double V, double phi, double T, double T_a, double elevation);
/** Forced convection alone [W/m]: the larger of IEEE Std 738-2023 eqs 9 and 10 (signed as ieee738_convection). */
double ieee738_forced_convection (double D, double V, double phi, double T, double T_a, double elevation);
/** Natural convection alone [W/m]: IEEE Std 738-2023 eq 7 with |T - T_a|^1.25 and the sign of T - T_a. */
double ieee738_natural_convection (double D, double T, double T_a, double elevation);
/** The heat the conductor radiates to surroundings at T_s [W/m]: IEEE Std 738-2023 eq 21 (there with T_s = T_a). */
double ieee738_radiation (double D, double emissivity, double T, double T_s);

/** The polymer cover of a covered conductor (tree wire): conductors.<line>.cover_* (ERF_WireCover.H) */
struct CoverProps
{
    bool   on{false};                        //!< cover_thickness is given; else the conductor is bare
    double thickness{0.0};                   //!< of all the cover's layers together [m]
    double conductivity{0.0};                //!< k [W/(m K)]
    double heat_capacity{0.0};               //!< density times specific heat [J/(m^3 K)]
    double damage_temperature{0.0};          //!< the cover counts as damaged once its fire-facing surface reaches this [C]
    bool   damage_temperature_given{false};  //!< not given: no damage is reported
    int    cells{20};                        //!< rings the cover is split into
};

/**
 * One conductor's thermal data: conductors.<line>.*. With a cover, diameter is over the cover, absorptivity and
 * emissivity are the cover's, and heat_capacity and resistance are the metal's.
 */
struct LineThermalProps
{
    double diameter{0.0};            //!< D [m] (conductors.<line>.diameter)
    double absorptivity{0.0};        //!< alpha, of the sun's and the fire's radiation [-]
    double emissivity{0.0};          //!< epsilon [-]
    double heat_capacity{0.0};       //!< m c_p per unit length [J/(m K)]
    double thermal_expansion{0.0};   //!< alpha_T [1/K]
    double current{0.0};             //!< I [A]
    std::array<double,2> resistance{{0.0, 0.0}};               //!< R at the two temperatures below [ohm/m]
    std::array<double,2> resistance_temperatures{{25.0, 75.0}}; //!< [C]
    double max_operating_temperature{0.0}; //!< the conductor temperature the span ratings are for [C]
    bool   max_operating_temperature_given{false}; //!< not given: the line's spans are not rated
    CoverProps cover;                //!< the polymer cover, if any

    /** R(T) [ohm/m]: linear through the two points (IEEE Std 738-2023 eq 33). */
    double resistance_at (double T) const;
};

/** The settings every line shares: conductors.thermal.* */
struct ThermalSettings
{
    double radiative_fraction{0.0};  //!< chi_r: the fraction of the fire's heat release it radiates [-]
    bool   radiative_fraction_given{false};
    double source_height{0.0};       //!< height of the point sources above the ground [m]
    double cutoff_radius{0.0};       //!< sources farther than this from a node are left out [m]; 0: none
    double elevation{0.0};           //!< the lines' elevation above sea level [m], for the air's density
    double solar_flux{0.0};          //!< the sun's flux on the conductor, normal to it [W/m^2] (solar_model = constant; see with_solar_flux())
    double surroundings_rate{5.0};   //!< the fastest the surroundings' temperature follows the air's [K/h]; 0: it keeps the first step's
    double reference_temperature{0.0}; //!< the temperature at which the spans have their input lengths [C]
    bool   reference_temperature_given{false}; //!< not given: the spans' mean steady temperature at the first step
};

/**
 * The settings with another solar flux: the balance below reads s.solar_flux as the flux normal to the
 * conductor, so a caller whose sun differs from node to node (ERF_SunOnConductor.H) passes each node's here.
 */
inline ThermalSettings with_solar_flux (ThermalSettings s, double flux_normal_to_conductor)
{
    s.solar_flux = flux_normal_to_conductor;
    return s;
}

/**
 * The net heat a conductor gains per unit length [W/m]: q_J + q_s + q_f - q_c - q_r.
 *
 * The conductor is at one temperature: for one with a cover this is the balance of a bare conductor of the cover's
 * diameter, which ERF_WireCover.cpp uses, without the current, for the outer surface.
 *
 * @param[in] p       the conductor's thermal data
 * @param[in] s       the shared settings (elevation, solar flux)
 * @param[in] T, T_a  the conductor's and the air's temperature [C] (T_a for convection)
 * @param[in] T_s     the temperature of the surroundings the conductor radiates to [C]
 * @param[in] V, phi  the wind speed [m/s] and its angle to the conductor's axis [rad]
 * @param[in] E_fire  the fire's irradiance on the conductor [W/m^2] (fire_irradiance)
 */
double heat_gain (const LineThermalProps& p, const ThermalSettings& s, double T, double T_a, double T_s, double V, double phi,
                  double E_fire);

/**
 * The temperature [C] at which heat_gain() is zero (the steady state), with the surroundings at the air's
 * temperature; aborts, naming `where`, when none is found below 3000 C. With a cover, the metal's temperature
 * (cover_steady_temperature()).
 */
double steady_temperature (const LineThermalProps& p, const ThermalSettings& s, double T_a, double V, double phi, double E_fire,
                           const std::string& where = std::string());

/**
 * The steady-state rating [A], IEEE Std 738-2023's heat balance (eq 3) solved for the current: the current that
 * holds the conductor at T_max in the given weather, sqrt((q_c + q_r - q_s - q_f) / R(T_max)). The balance is heat_gain()'s, so a line that carries the rating has
 * T_max as its steady temperature (steady_temperature() finds it for T_s = T_a, which it assumes). 0 when the weather alone heats the conductor to T_max or above. The
 * line's own current is not used. With a cover, the current that holds the metal at T_max (cover_steady_rating()).
 *
 * @param[in] T_max  the conductor's temperature [C]
 * The other arguments are heat_gain()'s.
 */
double steady_rating (const LineThermalProps& p, const ThermalSettings& s, double T_max, double T_a, double T_s, double V,
                      double phi, double E_fire);

/** A span's rating: the lowest of its nodes' [A], and the line's node (0-based) that sets it (the first on a tie). */
struct SpanRating { double current{0.0}; unsigned node{0}; };

/**
 * One backward-Euler step of the balance: the T at which m c_p (T - T_old) = dt heat_gain(T), with the air,
 * the surroundings, the wind and the fire held at their values over the step. Aborts, naming `where`, when no
 * such T is found below 3000 C. The bracket is found by doubling steps from T_old and the root by bisection;
 * g(T) = m c_p (T - T_old) - dt heat_gain(T) need not be monotone (steps of 1e4 s at high current), but has
 * one root over the range of the inputs. For a bare conductor only; a covered one steps with cover_step().
 */
double implicit_step (const LineThermalProps& p, const ThermalSettings& s, double T_old, double dt,
                      double T_a, double T_s, double V, double phi, double E_fire, const std::string& where = std::string());

/**
 * The root near T0 of a function g of the temperature [C] that increases in practice: the bracket is found by doubling
 * steps from T0 within [solver_T_floor, solver_T_ceiling] and the root by bisection. Aborts, naming `what`, when there is none.
 */
double solve_heat_balance (const std::function<double(double)>& g, double T0, const std::string& what);

/** The spread of the first step's air temperatures [K] above which first_step_air_note() speaks. */
constexpr double first_step_air_spread = 20.0;

/**
 * A note for the log when the first step's air is far from uniform: the surroundings start at each node's
 * own air temperature, so a node that starts inside a fire's plume radiates to that plume and then leaves
 * it only at surroundings_rate (never with a rate of 0). Returns the empty string when the hottest air is within
 * first_step_air_spread of the coldest; otherwise a sentence that names the hottest entry (group `names[g]`,
 * its id from `ids` or, without one, its 0-based index within the group) and both temperatures. The coldest air stands for the ambient: the model
 * has no other measure of it.
 *
 * @param[in] T_air  the air temperature of every node or member [C], one vector per line or tower
 * @param[in] names  the lines' or towers' names
 * @param[in] what   "node" or "member", for the sentence
 * @param[in] ids    the entries' ids as the logs print them, shaped as T_air; empty (or short) uses the index
 * @param[in] where  what the fire reaches, for the sentence's advice: "lines" or "towers"
 */
std::string first_step_air_note (const std::vector<std::vector<double>>& T_air, const std::vector<std::string>& names,
                                 const std::string& what, const std::vector<std::vector<int>>& ids = {},
                                 const std::string& where = "lines");

/**
 * The surroundings' temperature [C] after a step: T_s moved toward the air's temperature T_a by at most
 * rate dt, and T_a itself once it is within that reach. The ambient air changes by a few K per hour and is
 * followed; a fire's plume heats the air by hundreds of K within minutes and is not. A rate of 0 returns T_s.
 *
 * @param[in] T_s, T_a  the surroundings' temperature before the step and the air's temperature now [C]
 * @param[in] rate      the fastest change [K/h] (conductors.thermal.surroundings_rate), >= 0
 * @param[in] dt        the step [s]
 */
double follow_ambient (double T_s, double T_a, double rate, double dt);

/** The angle [rad] between the wind and the conductor's axis (a unit vector), in [0, pi/2]; pi/2 in a calm. */
double wind_angle (const std::array<double,3>& wind, const std::array<double,3>& axis);

/** The unit axis of a conductor at each of a span's nodes (3 coordinates per node): central differences, one-sided at the ends. */
std::vector<double> span_tangents (const std::vector<double>& nodes);

/** The trapezoid mean of a span's node values (nodes equally spaced along the unstretched conductor). */
double span_mean (const std::vector<double>& v);

} // namespace erf_conductors

#endif
