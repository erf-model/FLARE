#ifndef ERF_LINE_THERMAL_H
#define ERF_LINE_THERMAL_H

/**
 * @file ERF_LineThermal.H
 * @brief The conductors' temperature under a fire, and the sag it adds
 *
 * conductors.thermal_model = ieee738 gives every node of every span a temperature T [C] that follows
 * the heat balance of IEEE Std 738-2023 per unit length (eq 3),
 *
 *   m c_p dT/dt = q_J(T) + q_s + q_f - q_c(T, T_a, V) - q_r(T, T_a)          [W/m]
 *
 * with the Joule heating q_J of the line's current, the solar heating q_s, the radiation q_f the
 * conductor absorbs from the fire, and the convective and radiative losses q_c and q_r to the air
 * around the node. T_a is ERF's air temperature at the node and V its wind there, so a plume that the
 * fire heats (erf.fire.coupling_type lagged or synchronous) heats the conductor by convection as well.
 * The conductor radiates to surroundings that start at the air temperature its node has at the first step and
 * follow that air by at most conductors.thermal.surroundings_rate (follow_ambient()): the ambient air's changes
 * over a day are followed, a plume's are not (hot air is a poor emitter: treating it as a black enclosure would
 * overstate the heating).
 * The fire radiates from every burning fire cell as a point source of chi_r q'' dA at
 * conductors.thermal.source_height above the ground, radiating equally in every direction. The
 * balance is stepped implicitly (backward Euler) with the anchor level's step.
 *
 * Each span's unstretched length follows the mean temperature of its conductor,
 * L = L_ref (1 + alpha_T (Tbar - T_ref)), where T_ref is its mean temperature at the first step and
 * L_ref its length then, so the span sags as it heats (MoorDyn sets the new length before the step).
 * The insulator strings are not heated.
 *
 * A line with a cover (conductors.<line>.cover_thickness) conducts the heat through the cover to the metal
 * (ERF_WireCover.H): its node temperature is the metal's, which sets the length, the strength and the rating, and the cover's
 * fire-facing surface is compared with cover_damage_temperature.
 *
 * The terms, their equations and their limits are in Docs/sphinx_doc/theory/Conductors.rst
 * ("Conductor temperature under a fire"); the inputs in Docs/sphinx_doc/ConductorInputs.rst.
 */

#include "ERF_FireRadiation.H"
#include "ERF_LineHeatBalance.H"
#include "ERF_SunOnConductor.H"
#include "ERF_WireCover.H"

#include <AMReX_REAL.H>

#include <array>
#include <memory>
#include <string>
#include <vector>

namespace erf_conductors {

class ConductorLine;

/**
 * The conductors' temperatures: created by Conductors when conductors.thermal_model = ieee738. It reads
 * its inputs, holds every span node's temperature, steps the balance, sets the spans' lengths, writes
 * <diagnostics_dir>/conductor_temperature.dat (per span and output step: the mean and hottest node's temperature,
 * that node's number (0-based over the line's nodes), air temperature, wind speed, angle to the axis and fire
 * irradiance, the fire's largest irradiance on the span, the thermal strain and the reference temperature) and its
 * checkpoint <chk>/conductors/thermal.
 *
 * For the lines with a max_operating_temperature it also writes <diagnostics_dir>/conductor_rating.dat: per span and
 * output step the rating with the fire's radiation and without it, each with the node that sets it and the weather
 * there. For the lines with a cover it writes <diagnostics_dir>/conductor_cover.dat (per span and output step: the hottest
 * fire-facing surface temperature, its node, that node's circumference-mean surface and metal temperatures and fire irradiance, how many of
 * the span's nodes have reached cover_damage_temperature, and the time of the first, -1 for none) and the checkpoint
 * <chk>/conductors/wire_cover. The ratings read the balance's terms and change nothing in it; they have no state and no checkpoint.
 */
class LineThermal
{
public:
    /** Whether conductors.thermal_model selects a thermal model (none, the default, or ieee738; anything else aborts). */
    static bool selected ();

    /**
     * Read conductors.thermal.* and conductors.<line>.* for every line (diameters from the line inputs) and
     * abort, naming the key, on a value out of range (check()) or a line named "thermal" (its keys would be
     * conductors.thermal.*).
     */
    LineThermal (const std::vector<std::string>& line_names, const std::vector<double>& diameters,
                 const std::string& diagnostics_dir);
    /** For tests: the settings and data given directly, checked as the constructor checks them. */
    LineThermal (const ThermalSettings& s, const std::vector<std::string>& line_names,
                 const std::vector<LineThermalProps>& props, const std::string& diagnostics_dir,
                 const SolarSource& sun = SolarSource());

    /** The first problem with the settings or a line's data (the key and its range), or an empty string. */
    static std::string check (const ThermalSettings& s, const std::string& line, const LineThermalProps& p);

    const ThermalSettings& settings () const { return m_s; }
    const SolarSource& sun () const { return m_sun; }
    const LineThermalProps& props (std::size_t line) const { return m_p[line]; }

    /**
     * Step every span node's temperature over [time, time + dt] and set each span's unstretched length to
     * its mean temperature (the lines step after this). On the first call of a fresh start each node starts
     * at its steady temperature without the fire, its surroundings take the air temperature it has then (on later
     * calls they follow the air by at most surroundings_rate), and the spans' reference temperatures
     * (reference_temperature, or their mean steady temperature) and lengths are taken then. With
     * conductors.thermal.solar_model = clear_sky the sun's flux at each node is that of time + dt (SolarSource). The fire's irradiance at each node comes from `sources` (fire_irradiance, with this
     * class's radiative fraction and cutoff); the air and the wind are held over the step.
     *
     * With solar_model = erf_radiation that flux is times `sun_index`, per line the clear-sky index of each node
     * (SolarSource::clear_sky_indices); left empty, every index is 1.
     *
     * @param[in,out] lines  the lines (their node positions are read, their spans' lengths set)
     * @param[in] wind       per line, the wind at its kinematics points (the nodes first, 3 per point) [m/s]
     * @param[in] T_air      per line, the air temperature at each node [C]
     * @param[in] sources    the fire's point sources (gather_fire_sources, z set); empty: no fire
     * @param[in] r_min2     the floor on the squared distance to a source [m^2] (fire_irradiance)
     * @param[in] period     the domain's length in x and y where periodic, else 0 (fire_irradiance)
     * @param[in] write_row  write the log's rows for this step (the conductors' diagnostics cadence)
     */
    void advance (double time, double dt, std::vector<std::unique_ptr<ConductorLine>>& lines,
                  const std::vector<std::vector<amrex::Real>>& wind, const std::vector<std::vector<double>>& T_air,
                  const std::vector<FireSource>& sources, double r_min2, const std::array<double,2>& period, bool write_row,
                  const std::vector<std::vector<double>>& sun_index = {});

    /** Node m's temperature of line i [C] (0-based over the line's nodes; insulator-string nodes hold their line's air temperature). */
    double temperature (std::size_t i, unsigned m) const { return m_T[i][m]; }
    /** Span k's mean conductor temperature now, and its reference temperature [C]. */
    double span_temperature (std::size_t i, int k) const;
    /** Span k's length change from its reference length, relative to it: alpha (T - T_ref), negative for a shorter span. */
    double span_thermal_strain (std::size_t i, int k) const
    {
        return m_p[i].thermal_expansion * (span_temperature(i, k) - span_reference_temperature(i, k));
    }
    double span_reference_temperature (std::size_t i, int k) const { return m_Tref[i][static_cast<std::size_t>(k)]; }
    /** Span k's reference unstretched length [m] (at span_reference_temperature). */
    double span_reference_length (std::size_t i, int k) const { return m_Lref[i][static_cast<std::size_t>(k)]; }
    /** The sun's flux normal to the conductor [W/m^2] at node m of line i in the last step (solar_flux with the constant model). */
    double node_solar_flux (std::size_t i, unsigned m) const { return m_Es[i][m]; }
    /** The fire's irradiance [W/m^2] at node m of line i in the last step. */
    double node_irradiance (std::size_t i, unsigned m) const { return m_E[i][m]; }
    /**
     * The temperature of the surroundings node m of line i radiates to [C] in the last step (follow_ambient());
     * the strings' nodes keep the first step's.
     */
    double surroundings_temperature (std::size_t i, unsigned m) const { return m_Ts[i][m]; }
    bool started () const { return m_started; }

    /**
     * Save the node temperatures and surroundings temperatures, and the spans' mean, reference temperatures and
     * reference lengths, as <dir>/thermal (I/O rank; dir = <chk>/conductors).
     */
    void write_checkpoint (const std::string& dir) const;
    /**
     * Read them back on a restart and set every span's length again (MoorDyn's saved state does not carry the
     * unstretched length).
     * Aborts when the checkpoint's lines or nodes do not match these lines'. A checkpoint without the file
     * (written without the thermal model) starts the temperatures afresh at the first step.
     */
    void restore (const std::string& dir, std::vector<std::unique_ptr<ConductorLine>>& lines);
    /** The log this class writes, for Conductors::log_files() (trimmed to the restart time on a restart). */
    std::string log_file () const { return m_dir + "/conductor_temperature.dat"; }
    /** Whether any line has a max_operating_temperature, so that its spans are rated. */
    bool rates () const;
    /** The ratings' log, written when rates(). */
    std::string rating_log_file () const { return m_dir + "/conductor_rating.dat"; }
    /** Whether any line has a cover. */
    bool covered () const;
    /** The covers' log, written when covered(). */
    std::string cover_log_file () const { return m_dir + "/conductor_cover.dat"; }
    /** The cover of a covered line's node m: its temperatures, and the time its damage temperature was reached [s] (-1: not yet). */
    const CoverState& cover_state (std::size_t i, unsigned m) const { return m_cover[i][m]; }
    double cover_damage_time (std::size_t i, unsigned m) const { return m_damage_time[i][m]; }
    /**
     * Span k's rating in the air, wind and (with_fire) fire irradiance of the last step, radiating to the surroundings
     * temperature; only for a line with a max_operating_temperature, after a step (not from a checkpoint alone).
     */
    SpanRating span_rating (std::size_t line, int k, bool with_fire, const std::vector<std::unique_ptr<ConductorLine>>& lines) const;

private:
    void set_lengths (std::vector<std::unique_ptr<ConductorLine>>& lines) const;
    void write_log (double time, const std::vector<std::unique_ptr<ConductorLine>>& lines, bool first) const;
    void write_cover_log (double time, const std::vector<std::unique_ptr<ConductorLine>>& lines, bool first) const;
    void write_cover_checkpoint (const std::string& dir) const;
    void restore_cover (const std::string& dir);
    void write_rating_log (double time, const std::vector<std::unique_ptr<ConductorLine>>& lines, bool first) const;

    ThermalSettings m_s;
    SolarSource m_sun;   //!< conductors.thermal.solar_model: solar_flux as it is, or the clear sky's flux by the date
    std::vector<std::string> m_names;
    std::vector<LineThermalProps> m_p;
    std::string m_dir;
    bool m_started{false};
    bool m_sampled{false};    //!< advance() ran in this run: the air, wind and sun of a step are held
    bool m_restored{false};   //!< restore() ran: the log continues rather than starting afresh
    std::vector<std::vector<double>> m_T;     //!< per line, per node [C]
    std::vector<std::vector<double>> m_Ts;    //!< per line, per node: the surroundings' temperature [C]
    std::vector<std::vector<double>> m_E;     //!< per line, per node: the fire's irradiance in the last step [W/m^2]
    std::vector<std::vector<double>> m_Es;    //!< per line, per node: the sun's flux normal to the conductor in the last step [W/m^2]
    std::vector<std::vector<std::array<double,3>>> m_air; //!< per line, per node: the air temperature [C], wind speed [m/s] and angle [rad] of the last step
    std::vector<std::vector<double>> m_span_T; //!< per line, per span: the mean temperature now [C]
    std::vector<std::vector<double>> m_Tref;  //!< per line, per span [C]
    std::vector<std::vector<CoverState>> m_cover;   //!< per covered line, per node; empty for a bare line
    std::vector<std::vector<double>> m_damage_time; //!< per covered line, per node [s]; -1 until the damage temperature is reached
    std::vector<std::vector<double>> m_Lref;  //!< per line, per span [m]
};

} // namespace erf_conductors

#endif
