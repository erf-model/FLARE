#ifndef ERF_FIRE_RADIATION_H
#define ERF_FIRE_RADIATION_H

/**
 * @file ERF_FireRadiation.H
 * @brief The fire's radiation on a conductor: the burning fire cells as point sources
 */

#include <array>
#include <string>
#include <vector>

#include <AMReX_BoxArray.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

struct StructureFire;

namespace erf_conductors {

class GroundSurface;
struct ThermalSettings;

/** A burning fire cell as a point source: where it radiates from [m] and its heat release q'' dA [W]. */
struct FireSource { double x{0.0}, y{0.0}, z{0.0}, Q{0.0}; };

/**
 * The fire cells whose heat release is positive, as point sources at their cell centres (z left at 0 for
 * the caller to set), the same list on every rank, sorted by y, x and Q. Only cells whose centre lies
 * horizontally within `reach` of the box [lo, hi] (the line nodes' bounds) are kept; reach < 0 keeps every
 * cell, and so does a direction whose period is positive (a periodic direction, where the distance wraps).
 * keys is the prefix of the caller's inputs (conductors.thermal. for the conductor model), which the messages name.
 * Collective: every rank calls it.
 */
std::vector<FireSource> gather_fire_sources (const StructureFire& fire, const std::array<double,3>& lo,
                                             const std::array<double,3>& hi, double reach,
                                             const std::array<double,2>& period = {{0.0, 0.0}},
                                             const std::string& keys = "conductors.thermal.");

/**
 * The fire's irradiance on a conductor at each node [W/m^2]: sum_j chi_r Q_j sin(psi_j) / (4 pi R_j^2),
 * where R_j is the distance from source j to the node and psi_j the angle between that ray and the
 * conductor's axis there (so the conductor intercepts D sin psi per unit length). R_j^2 is not taken
 * below r_min2 (the square of the radius of a disc of one fire cell's area); sources farther than
 * cutoff (> 0) are left out. In a direction with a positive period (a periodic domain's length) the
 * distance is the nearest image's.
 *
 * @param[in] nodes     3 coordinates per node [m]
 * @param[in] tangents  the conductor's unit axis at each node, 3 per node
 */
std::vector<double> fire_irradiance (const std::vector<double>& nodes, const std::vector<double>& tangents,
                                     const std::vector<FireSource>& sources, double radiative_fraction,
                                     double cutoff, double r_min2, const std::array<double,2>& period = {{0.0, 0.0}});

/** What fire_irradiance() needs of the fire in one step. */
struct FireOnLines
{
    std::vector<FireSource> sources;           //!< the burning cells near the points, at the terrain plus source_height
    double r_min2{0.0};                        //!< the floor on the squared distance to a source [m^2]: a disc of one fire cell's area
    std::array<double,2> period{{0.0, 0.0}};   //!< the domain's length in x and y where periodic, else 0 [m]
};

/**
 * The fire as fire_irradiance() takes it for a set of points (3 coordinates each, m): the burning cells within
 * s.cutoff_radius of the points' bounds, each at the terrain's height under it plus s.source_height. Without a fire
 * (nullptr, or an engine without a heat release) no sources. Aborts, naming the key after `keys`, when the run has
 * a fire and radiative_fraction or cutoff_radius is not given, and when level lev's boxes `ba` do not hold the
 * terrain under a source. Collective: every rank calls it with the same points.
 */
FireOnLines fire_on_lines (const StructureFire* fire, const std::vector<amrex::Real>& points, const ThermalSettings& s,
                           const GroundSurface& surface, const amrex::BoxArray& ba, const amrex::MultiFab* z_phys_nd,
                           const amrex::Geometry& geom, int lev, const std::string& keys);

} // namespace erf_conductors

#endif
