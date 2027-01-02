#ifndef ERF_CONCRETE_HEAT_H
#define ERF_CONCRETE_HEAT_H

/**
 * @file ERF_ConcreteHeat.H
 * @brief The heating of prestressed concrete poles by a fire: the wall's temperatures, its spalling and the strength left
 *
 * conductors.thermal.towers = true (with conductors.thermal_model = ieee738) gives every shaft member of every
 * concrete pole (conductors.<type>.structure = concrete_pole) a temperature profile through its wall,
 *
 *   C(T) dT/dt = (1/r) d/dr (k(T) r dT/dr),   r_i < r < R,
 *   k dT/dr = eps E + h (T_a - T) + eps sigma (T_s^4 - T^4)  at r = R,   dT/dr = 0 at r = r_i,
 *
 * with the conductivity k and the volumetric heat capacity C of concrete of NIST TN 1681 (Section 4.6, after Lie 1992; its
 * Section 4.2.2.1 lets them stand for high-strength concrete). The heat that drying concrete takes up is not in them.
 * The irradiance E of the fire (fire_irradiance(), on the surface facing it) is taken all around the shaft: concrete
 * conducts too little for the sides to share it, and which strands face the fire is not known. This is an upper bound
 * for a fire on one side.
 *
 * Each ring keeps the highest temperature it has had, as do the strands at their depth: concrete does not recover its
 * strength on cooling. The strands do in part: they have the lower of the hot strength at their temperature now and the
 * residual strength of their highest (Myers and Bailey 2009). When the outer face first reaches the type's spall_temperature, the outer
 * spall_depth of the wall falls off, once: the strength, the frame's stiffness and the new outer face follow. With
 * spall_depth = 0, the default, nothing spalls.
 *
 * The cross-arm is a steel tube, heated as the steel poles' members are (ERF_TowerThermal.H): its strength checks follow
 * its temperature; its stiffness in the frame stays the cold steel's.
 */

#include <cstddef>
#include <string>
#include <vector>

#include "ERF_ConcreteChecks.H"
#include "ERF_TowerThermal.H"

namespace erf_conductors {

/** One concrete pole type's heating, in SI units. */
struct ConcreteHeatSettings
{
    erf_towers::ConcreteMaterial material;
    double emissivity{0.8};           //!< eps of the concrete's surface, also its absorptivity [-]
    double spall_depth{0.0};          //!< [m]; 0: no spalling
    double spall_temperature{0.0};    //!< of the outer face [C]; used with spall_depth > 0
    int cells{40};                    //!< rings through the wall
};

/** The first problem with the settings (what names the type), or an empty string. */
std::string check (const ConcreteHeatSettings& s, const std::string& what);

/** Concrete's conductivity [W/(m K)] at T [C] (NIST TN 1681, Section 4.6): 1.9 - 0.00085 T, 1.22 from 800 C. */
double concrete_conductivity (double T);
/** Its heat content per unit volume above 0 C [J/m^3]: the integral of TN 1681's volumetric heat capacity. */
double concrete_enthalpy (double T);

/**
 * One member's wall: n rings, numbered from the inner face out, of two widths so that spall_depth ends on a ring's edge,
 * and its temperatures.
 */
struct ConcreteWall
{
    std::vector<double> edge;     //!< n + 1 radii, inner face first [m]
    std::vector<double> T;        //!< the rings' temperatures [C]
    std::vector<double> peak;     //!< the highest each has had [C]
    double surface{0.0};          //!< the outer face's temperature [C]
    double strand_peak{0.0};      //!< the strands' highest temperature [C]
    std::size_t kept{0};          //!< the rings left: all, or those under the spalled depth
    double strand_radius{0.0};    //!< [m]

    bool spalled () const { return kept < T.size(); }
    /** The strands' temperature now [C]: linear between the rings' middles and the face, the face's where the spalling has bared them. */
    double strand_temperature () const;
    /** Set every temperature to T0. */
    void start (double T0);
};

ConcreteWall make_wall (const erf_towers::ConcreteSection& s, const ConcreteHeatSettings& h);

/** The rings of a wall left once its outer spall_depth [m] has fallen off: all of them for 0. */
std::size_t rings_under_spall (const ConcreteWall& w, double spall_depth);

/**
 * One backward-Euler step over dt: the rings' heat content is conserved (the capacity is the secant of
 * concrete_enthalpy() over the step) and the properties are those at the step's end, found by iteration. Updates the
 * peaks, then lets the cover spall. convection in W/(m^2 K); T_a, T_s the air's and the surroundings' temperatures [C]; E
 * the irradiance [W/m^2]. Aborts, naming where, when the iteration does not settle.
 */
void wall_step (ConcreteWall& w, const ConcreteHeatSettings& h, double convection, double dt, double T_a, double T_s, double E,
                const std::string& where = std::string());

/** ConcreteHeat::advance() splits a longer step into equal parts no longer than this [s]. */
inline constexpr double longest_wall_step = 2.0;

/** What the wall's temperatures leave of its strength: the concrete's by the peaks, the strands' by the present and the peak. */
erf_towers::ConcreteDamage wall_damage (const ConcreteWall& w);

/**
 * The concrete poles' walls: created by Conductors when conductors.thermal.towers = true and a tower is a concrete
 * pole. It steps the walls and the cross-arms, sets the members' checks, rebuilds a frame whose cover has spalled,
 * writes <diagnostics_dir>/concrete_heat.dat (per pole and output step) and
 * <diagnostics_dir>/tower_<tower>_member_concrete.dat (per member: the strands' peak temperature and the fraction
 * of its ultimate moment it has at the time), and its checkpoint <chk>/conductors/concrete_heat.
 */
class ConcreteHeat
{
public:
    /** names, settings and designs (frame order) hold one entry per pole; steel the cross-arms' settings, whose convection is the concrete's too. */
    ConcreteHeat (const std::vector<std::string>& names, const std::vector<ConcreteHeatSettings>& settings,
                  const std::vector<std::vector<erf_towers::MemberDesign>>& designs, const TowerThermalSettings& steel,
                  const std::string& diagnostics_dir);

    std::size_t num_towers () const { return m_names.size(); }

    /** Step every member over [time, time + dt]; the arguments are TowerThermal::advance()'s. Members start at their air's temperature. */
    void advance (double time, double dt, const std::vector<erf_towers::FrameTower*>& frames, const std::vector<std::vector<double>>& T_air,
                  const std::vector<std::vector<double>>& E, bool write_row);

    /** Member m's wall of pole t; a cross-arm member has none (no rings). */
    const ConcreteWall& wall (std::size_t t, std::size_t m) const { return m_wall[t][m]; }
    /** A cross-arm member's steel temperature [C]. */
    double arm_temperature (std::size_t t, std::size_t m) const { return m_arm[t][m]; }
    /** What is left of every member's capacities (the cross-arm's entries are zero and not used). */
    const std::vector<erf_towers::ConcreteCapacity>& capacities (std::size_t t) const { return m_cap[t]; }
    bool started () const { return m_started; }

    /** Hand the frames' checks the present capacities and cross-arm temperatures (advance() does; also after a restart). */
    void set_checks (const std::vector<erf_towers::FrameTower*>& frames) const;

    void write_checkpoint (const std::string& dir) const;
    /**
     * Read the walls back; aborts when the poles, members, cells, spall depth or strand depth differ, or when a wall has a number of rings
     * that no spalling leaves. Without the file the walls start at the restart.
     */
    void restore (const std::string& dir);
    /** The first member whose wall has spalled and whose frame has not, or the other way round; an empty string when they agree. */
    std::string mismatch (const std::vector<erf_towers::FrameTower*>& frames) const;
    std::vector<std::string> log_files () const;

private:
    bool is_concrete (std::size_t t, std::size_t m) const;
    /** Member m's capacities from its wall; a wall that leaves the same strength as at the last call keeps them (they take a root search). */
    void find_capacity (std::size_t t, std::size_t m);
    void write_logs (double time, bool first) const;

    std::vector<std::string> m_names;
    std::vector<ConcreteHeatSettings> m_s;
    std::vector<std::vector<erf_towers::MemberDesign>> m_designs;
    TowerThermalSettings m_steel;
    std::string m_dir;
    bool m_started{false};
    bool m_restored{false};
    std::vector<std::vector<ConcreteWall>> m_wall;
    std::vector<std::vector<double>> m_arm;                                //!< steel temperatures [C]
    std::vector<std::vector<double>> m_Ts;                                 //!< the surroundings' [C]
    std::vector<std::vector<double>> m_E;                                  //!< the last step's irradiance [W/m^2]
    std::vector<std::vector<erf_towers::ConcreteCapacity>> m_cap;
    std::vector<std::vector<erf_towers::ConcreteDamage>> m_damage;         //!< the damage m_cap was found for
    std::vector<long> m_rebuilds;
};

} // namespace erf_conductors

#endif
