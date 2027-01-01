#ifndef ERF_WOOD_CHAR_H
#define ERF_WOOD_CHAR_H

/**
 * @file ERF_WoodChar.H
 * @brief The charring of the wood poles' members under a fire, and the sections it leaves
 *
 * conductors.thermal.towers = true (with conductors.thermal_model = ieee738) gives every member of every
 * wood pole (conductors.<type>.structure = wood_pole) a char depth d_char [m], which grows at the type's
 * constant char_rate while the fire's irradiance E on the member (fire_irradiance() of ERF_LineThermal.H,
 * the Gauss mean along the member) is at least the type's char_onset_flux, and never recovers:
 *
 *   d(d_char)/dt = beta_0  when E >= E_on,  else 0
 *
 * The time a member has spent charring, t_exp, is kept with it. The members' strength checks take the
 * section left by wood_effective_depth() (ERF_WoodChecks.H): the char depth, times 1.23 on a rectangular
 * cross-arm, plus the zero-strength layer. A pole's frame is rebuilt on its reduced sections
 * (FrameTower::set_reduction) when a member's bending stiffness has moved by more than the fraction
 * conductors.thermal.tower_reduction_tolerance from the frame's.
 *
 * The rate is an input because no rule in the sources shared for this model gives it for a wildfire's
 * exposure: 0.65 mm/min, the default, is EN 1995-1-2's one-dimensional rate of softwood under the standard
 * fire (Koenig 2005, doi:10.1002/fam.873); measured rates run from 0 to 2.3 mm/min for 5 to 120 kW/m^2 and
 * gas speeds of 1 to 6 m/s (Schmid and Frangi 2021, doi:10.1515/eng-2021-0043, Table 1), and correlate
 * poorly with the heat flux alone (their Fig. 7). The terms and their limits are in
 * Docs/sphinx_doc/theory/TowerFrame.rst ("Wood poles"); the inputs in Docs/sphinx_doc/ConductorInputs.rst.
 */

#include <cstddef>
#include <string>
#include <vector>

#include "ERF_MemberChecks.H"
#include "ERF_WoodChecks.H"

namespace erf_towers { class FrameTower; }

namespace erf_conductors {

/** One wood pole type's charring, in SI units. */
struct WoodCharSettings
{
    double rate{0.65e-3 / 60.0};   //!< beta_0, the one-dimensional char rate [m/s] (conductors.<type>.char_rate, given in mm/min)
    double onset_flux{0.0};        //!< E_on, the fire irradiance from which a member chars [W/m^2]
    double layer{0.007};           //!< the zero-strength layer [m]
    double build_time{1200.0};     //!< the exposure over which it builds up [s]; 0: at once
};

/** The first problem with the settings (what names the type), or an empty string. */
std::string check (const WoodCharSettings& s, const std::string& what);

/**
 * One step of a member's charring over dt [s] under the irradiance E [W/m^2]: depth [m] grows by rate dt and
 * exposed [s] by dt when E >= onset_flux; else both stay.
 */
void char_step (const WoodCharSettings& s, double E, double dt, double& depth, double& exposed);

/**
 * The relative change of a solid section's bending stiffness between the depths frame and now [m] taken off its
 * faces: |1 - (x_now / x_frame)^4| on its narrowest dimension x, neither below floor times the dimension.
 */
double wood_stiffness_change (const erf_towers::WoodSection& s, double frame, double now, double floor);

/**
 * The wood poles' char depths: created by Conductors when conductors.thermal.towers = true and a tower is a
 * wood pole. It holds every member's char depth and exposure time, steps them, sets the members' checks and
 * rebuilds the frames, writes <diagnostics_dir>/wood_char.dat (per pole and output step: the largest char
 * depth, its member's id, the longest exposure, the largest member irradiance, the least fraction left of a
 * member's narrowest dimension in the checks, the frame's rebuilds so far and the members charred through) and
 * <diagnostics_dir>/tower_<tower>_member_char.dat (every member's char depth), and its checkpoint
 * <chk>/conductors/wood_char.
 */
class WoodChar
{
public:
    /**
     * names holds the wood poles' names, settings each pole's charring, designs each pole's member design data
     * (frame order; the wood members' sections are read from it), tolerance the fraction of
     * conductors.thermal.tower_reduction_tolerance. Aborts, naming the pole, on settings out of range.
     */
    WoodChar (const std::vector<std::string>& names, const std::vector<WoodCharSettings>& settings,
              const std::vector<std::vector<erf_towers::MemberDesign>>& designs, double tolerance, const std::string& diagnostics_dir);

    std::size_t num_towers () const { return m_names.size(); }
    const WoodCharSettings& settings (std::size_t t) const { return m_s[t]; }

    /**
     * Step every member's char depth over [time, time + dt], hand the members' checks what the fire has taken
     * (FrameTower::set_check_char) and rebuild a pole's frame when a member's stiffness has moved more than the
     * tolerance.
     *
     * @param[in,out] frames  per pole, its frame model
     * @param[in] E           per pole, per member: the fire's irradiance [W/m^2] (Gauss mean; zeros without a fire)
     * @param[in] write_row   write the logs' rows for this step (the conductors' diagnostics cadence)
     */
    void advance (double time, double dt, const std::vector<erf_towers::FrameTower*>& frames,
                  const std::vector<std::vector<double>>& E, bool write_row);

    /** Member m's char depth of pole t [m], and the time it has charred [s]. */
    double depth (std::size_t t, std::size_t m) const { return m_depth[t][m]; }
    double exposed (std::size_t t, std::size_t m) const { return m_exposed[t][m]; }
    /** What the checks take off member m of pole t (the depth and the char depth, ERF_WoodChecks.H). */
    erf_towers::MemberChar charred (std::size_t t, std::size_t m) const;
    /** charred() of every member of pole t, for FrameTower::set_check_char. */
    std::vector<erf_towers::MemberChar> charred (std::size_t t) const;
    long rebuilds (std::size_t t) const { return m_rebuilds[t]; }
    bool started () const { return m_started; }

    /** Save the char depths, the exposure times and the rebuild counts as <dir>/wood_char (I/O rank). */
    void write_checkpoint (const std::string& dir) const;
    /**
     * Read them back on a restart (the frames' reduced sections come back with the towers' own state,
     * tower_motion). Aborts when the checkpoint's poles or members do not match these. A checkpoint without the
     * file starts the char depths at zero.
     */
    void restore (const std::string& dir);
    /** The logs this class writes, for Conductors::log_files() (trimmed to the restart time on a restart). */
    std::vector<std::string> log_files () const;

private:
    void write_logs (double time, const std::vector<erf_towers::FrameTower*>& frames, bool first) const;
    /** Whether member m of pole t is of wood (an H-frame's bolts are not: they do not char). */
    bool is_wood (std::size_t t, std::size_t m) const;
    erf_towers::WoodSection section (std::size_t t, std::size_t m) const;

    std::vector<std::string> m_names;
    std::vector<WoodCharSettings> m_s;
    std::vector<std::vector<erf_towers::MemberDesign>> m_designs;
    double m_tol{0.01};
    std::string m_dir;
    bool m_started{false};
    bool m_restored{false};
    std::vector<std::vector<double>> m_depth;     //!< per pole, per member [m]
    std::vector<std::vector<double>> m_exposed;   //!< per pole, per member [s]
    std::vector<std::vector<double>> m_E;         //!< per pole, per member: the irradiance of the last step [W/m^2]
    std::vector<long> m_rebuilds;                 //!< per pole
};

} // namespace erf_conductors

#endif
