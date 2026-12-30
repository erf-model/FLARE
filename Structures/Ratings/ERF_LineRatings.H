#ifndef ERF_LINE_RATINGS_H
#define ERF_LINE_RATINGS_H

/**
 * @file ERF_LineRatings.H
 * @brief The current each span along a line route may carry in the run's weather (IEEE Std 738-2023), without line motion
 *
 * A route file lists the supports of any number of lines. Each span is a fixed curve between two supports; the wind
 * and the air's temperature are sampled along it, and the span's rating is the lowest steady-state rating of its
 * points (Common/ERF_LineHeatBalance.H, the balance of conductors.thermal_model = ieee738). Nothing moves, nothing
 * acts on the air, and MoorDyn is not used. The inputs are line_ratings.* (Docs: ConductorInputs, Line ratings along a route).
 */

#include <array>
#include <string>
#include <vector>

#include <AMReX_FArrayBox.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include "ERF_FireRadiation.H"
#include "ERF_GroundSurface.H"
#include "ERF_LineHeatBalance.H"
#include "ERF_SunOnConductor.H"

namespace erf_ratings {

/** One support of a line: a row of the route file. */
struct Support
{
    std::string wire;      //!< the wire of the span from this support to the line's next one ("-" allowed on the last)
    double x{0.0}, y{0.0}; //!< [m], in the domain's coordinates
    double height{0.0};    //!< the conductor's attachment above the ground there [m]
};

/** One line: its supports in order; support k and k+1 hold span k. */
struct RouteLine
{
    std::string name;
    std::vector<Support> supports;
};

/**
 * The lines of a route file: one support per row, "line wire x y height", separated by blanks or commas; # starts a
 * comment. A line's rows stand together, in order along it. Aborts, naming the file and the row, on anything else:
 * a row without five fields, a number that is not one, a height not above 0, a line of one support, a line that
 * starts again further down, two supports of a span at one place, a last row whose wire is neither "-" nor that of
 * the span before it, or no rows.
 */
std::vector<RouteLine> parse_route (const std::string& text, const std::string& fname);

/** A wire: line_ratings.<wire>.* */
struct Wire
{
    std::string name;
    erf_conductors::LineThermalProps thermal; //!< heat_capacity, thermal_expansion and current are not used
    double mass_per_length{0.0};              //!< [kg/m], for the sag
    double horizontal_tension{0.0};           //!< the tension's horizontal part H [N], for the sag
};

/** The sag at mid-span [m] of a wire of weight w [N/m] under the horizontal tension H [N] over a span of horizontal length L [m]: w L^2 / (8 H). */
double parabola_sag (double w, double H, double L);

/** The number of equal steps that divide a span of horizontal length L into steps of at most `spacing` [m]; at least 2. */
int span_steps (double L, double spacing);

/** The rating of one span and the weather at the point that sets it. */
struct SpanResult
{
    double rating{0.0};         //!< [A], with the fire's radiation
    double point{0.0};          //!< the line's point (0-based) that sets it
    double T_air{0.0};          //!< [C]
    double wind{0.0};           //!< [m/s]
    double angle{0.0};          //!< between the wind and the conductor [deg]
    double E_fire{0.0};         //!< [W/m^2]
    double rating_no_fire{0.0}; //!< [A], without the fire's radiation (the air is still the fire's)
    double point_no_fire{0.0};
    double E_sun{0.0};          //!< the sun's flux normal to the conductor at `point` [W/m^2]
};

/** The span whose rating is the lowest of its line's (the first on a tie): with the fire's radiation, or without. */
std::size_t limiting_span (const std::vector<SpanResult>& r, std::size_t first, std::size_t n, bool with_fire);

class LineRatings
{
public:
    /** Reads line_ratings.* and the route file; aborts, naming the input, on what is missing or out of range. */
    explicit LineRatings (int max_level);

    /** The level the flow is sampled on; aborts when it does not exist. */
    int level (int finest_level) const;
    /** The terrain's height at the mesh's nodes, for an immersed terrain; before place(). */
    void set_ground_surface (const amrex::FArrayBox& surface, const amrex::Geometry& geom) { m_ground.set(surface, geom); }
    /**
     * Put the spans' points above the terrain. Aborts when one lies outside the domain, on no box of the level, or
     * less than the conductor's radius above the ground. Collective.
     */
    void place (const amrex::BoxArray& ba, const amrex::MultiFab* z_phys_nd, const amrex::Geometry& geom);
    /** Continue at `time` from the checkpoint: the count of steps, and the logs without the rows at `time` and after it. */
    void restore (const std::string& chkfile, double time);
    void write_checkpoint (const std::string& chkfile) const;

    /** Every output_int-th step, starting with the first: rate the spans in the state given and append to the logs. Collective. */
    void advance (int lev, double time, const amrex::MultiFab& U, const amrex::MultiFab& V, const amrex::MultiFab& W,
                  const amrex::MultiFab& cons, const amrex::MultiFab* z_phys_nd, const amrex::Geometry& geom,
                  const StructureFire* fire, const StructureRadiation* radiation = nullptr);

    /**
     * Every span's rating in the state given, in the route's order, the same on every rank. Collective.
     * `time` is the model time [s], which places the sun with line_ratings.solar_model = clear_sky or
     * erf_radiation; with erf_radiation the flux is scaled by each point's clear-sky index from `radiation`
     * (ERF's fluxes, StructureStep::radiation; nullptr: every index is 1).
     */
    std::vector<SpanResult> rate (int lev, const amrex::MultiFab& U, const amrex::MultiFab& V, const amrex::MultiFab& W,
                                  const amrex::MultiFab& cons, const amrex::MultiFab* z_phys_nd, const amrex::Geometry& geom,
                                  const StructureFire* fire, double time, const StructureRadiation* radiation = nullptr) const;

    const std::vector<RouteLine>& lines () const { return m_lines; }
    /** 3 coordinates per point [m], line after line; two spans share the point of the support between them. */
    const std::vector<amrex::Real>& points () const { return m_pos; }

private:
    struct Span
    {
        std::size_t line{0};   //!< in m_lines
        int k{0};              //!< its place in the line, 0-based
        std::size_t wire{0};   //!< in m_wires
        std::size_t first{0};  //!< its first point in m_pos
        std::size_t steps{0};  //!< it has steps + 1 points
        std::size_t line_first{0}; //!< the line's first point in m_pos
    };
    void read_wire (const std::string& name);
    std::string rating_file () const { return m_dir + "/line_rating.dat"; }
    std::string limit_file () const { return m_dir + "/line_limit.dat"; }
    std::string span_name (const Span& s) const;
    void write (double time, const std::vector<SpanResult>& r);

    std::vector<RouteLine> m_lines;
    std::vector<Wire> m_wires;
    std::vector<Span> m_spans;
    std::vector<amrex::Real> m_pos;
    erf_conductors::ThermalSettings m_s;
    erf_conductors::SolarSource m_sun;   //!< line_ratings.solar_model: solar_flux as it is, or the clear sky's flux by the date
    erf_conductors::GroundSurface m_ground;
    std::string m_dir{"line_ratings"};
    bool m_fixed_height{false};       //!< span_shape = fixed_height
    double m_height{0.0};             //!< height_above_ground [m]
    double m_spacing{25.0};           //!< point_spacing [m]
    int m_anchor{0};
    int m_output_int{1};
    int m_step{0};                    //!< steps of the level since the run began
    bool m_truncate{true};            //!< the next row starts the logs anew
};

} // namespace erf_ratings

#endif
