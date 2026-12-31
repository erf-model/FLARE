#ifndef ERF_WOOD_CHECKS_H
#define ERF_WOOD_CHECKS_H

/**
 * The strength checks of a wood pole's members, and the section a fire leaves of them.
 *
 * Strength: a solid round shaft or a solid rectangular cross-arm under its bending moments and axial
 * force, against the wood's designated ultimate bending stress (modulus of rupture, M.O.R.): the
 * moment capacity is M_A = F_b S of USDA RUS Bulletin 1724E-200 (Design Manual for High Voltage
 * Transmission Lines, Eq. 13-1, Tables 13-1 and 13-2, Appendix F), with S the section modulus. The
 * loads are the frame's as computed, without the bulletin's load and strength factors.
 *
 * Charring: the reduced (effective) cross-section method of EN 1995-1-2, as J. Koenig reviews it
 * ("Structural fire design according to Eurocode 5: design rules and their background", Fire and
 * Materials 29, 147-163, 2005, doi:10.1002/fam.873, section 2.3.2): the char depth and a further
 * zero-strength layer are taken off every face, and what is left keeps the wood's cold strength and
 * stiffness. The zero-strength layer is 7 mm, built up linearly over the first 20 minutes, in
 * EN 1995-1-2:2004; the revised standard takes it constant in time, 10 mm for a member in bending
 * (A. Frangi et al., "Eurocode 5 Revision - Fire Design of Timber Structures", INTER 56-16-01, 2023,
 * doi:10.3929/ethz-b-000649537, section 3.2).
 *
 * Conventions: SI units (m, N, Pa); axial forces are tension positive. A member's utilisation is its
 * largest combined stress over the bending strength (1: at the strength).
 */

#include <string>
#include <vector>

#include "ERF_MemberChecks.H"

namespace erf_towers {

/** Koenig (2005), section 2.2.1: the notional char depth of a rectangular solid timber section over the one-dimensional depth (his Eq. 4), which stands for the rounding of its corners. */
constexpr double wood_notional_char_ratio = 1.23;
/** The least fraction of a member's dimension the checks keep, so that a section charred through still has a (vanishing) strength to report against. */
constexpr double wood_check_floor = 0.01;

/** A solid wood cross-section: round (diameter > 0), or a rectangle width x depth, width along the member's local x axis and depth along its local y axis. */
struct WoodSection
{
    double diameter{0.0};   //!< m; 0: a rectangle
    double width{0.0};      //!< m, along local x (a cross-arm's: horizontal, along the line)
    double depth{0.0};      //!< m, along local y (a cross-arm's: vertical)

    bool round () const { return diameter > 0.0; }
    /** An empty string when the section is a round or a rectangle of positive, finite size, else the problem (what names the section). */
    std::string validate (const std::string& what) const;
    /** The area (m^2). */
    double area () const;
    /** The section modulus (m^3) for bending about the local x axis (a round section: about any axis). */
    double modulus_x () const;
    /** And about the local y axis. */
    double modulus_y () const;
};

/**
 * The depth taken off each face of a section whose one-dimensional char depth is char_depth (m, >= 0): the
 * char depth (times wood_notional_char_ratio on a rectangle) plus the zero-strength layer, layer (m) once the
 * face has been exposed for build_time (s), growing linearly with the exposure time exposed (s) before
 * (build_time = 0: the whole layer as soon as the face has charred at all). 0 for a face that has not charred.
 */
double wood_effective_depth (bool round, double char_depth, double exposed, double layer, double build_time);

/**
 * The section left when depth (m, >= 0) is taken off every face. No dimension falls below floor times
 * its first value (floor in (0, 1]); through is set when one would have (the member is charred through).
 */
WoodSection wood_reduced_section (const WoodSection& s, double depth, double floor, bool& through);

/**
 * The least width of a section for which the one-dimensional char rate holds at char depth d (m),
 * Koenig (2005) Eq. (5): 2 d + 0.080 m from d = 0.013 m, 8.15 d below.
 */
double wood_min_width (double char_depth);

/** Whether the whole section s is narrower than wood_min_width() of its char depth (m); false when nothing is charred. */
bool wood_thin (const WoodSection& s, double char_depth);

/** The forces on one cross-section of a wood member, in the member's local axes. */
struct WoodForces
{
    double axial{0.0};      //!< N, tension positive
    double moment_x{0.0};   //!< the bending moment about the local x axis (N m, any sign)
    double moment_y{0.0};   //!< and about the local y axis (N m, any sign)
};

/**
 * The largest normal stress on the section over the bending strength Fb (Pa): a round section's
 * sqrt(Mx^2 + My^2) / S + |P| / A, a rectangle's |Mx| / Sx + |My| / Sy + |P| / A (its corner). The bending
 * part is M / (F_b S) of RUS Bulletin 1724E-200 Eq. 13-1; the axial stress is added to it against the same
 * strength, an assumption of this model (the bulletin's poles carry their vertical load as a P-delta moment).
 */
double wood_utilisation (const WoodSection& s, const WoodForces& f, double Fb);

/**
 * The largest compressive load a wood column of the section s, modulus of elasticity E (Pa) and effective
 * unbraced length length (kl, m, > 0) sustains: A pi^2 E / (kl / r)^2 with r the least radius of gyration
 * (RUS Bulletin 1724E-200 Eq. 13-17, the crossbrace of an H-frame). N.
 */
double wood_column_load (const WoodSection& s, double E, double length);

/**
 * Check one wood member: d holds its section (pole_diameter, or wood_width and wood_depth) and its bending
 * strength at d.yield (Pa); length (m) is the member's; depth (m) is taken off every face (wood_effective_depth());
 * sections holds the forces at the cross-sections to check (the ends of its elements, the member's second end
 * last: a round one is checked there on pole_diameter_top, a tapered segment's narrower upper end, and at the
 * first on 2 pole_diameter - pole_diameter_top, its lower end, pole_diameter being the one at its mid-height).
 * In the result, yield is the bending strength, tension_capacity and compression_capacity are Fb times the
 * reduced area at mid-height, utilisation is the largest wood_utilisation(), through is set when the member is
 * charred through and thin by wood_thin() of its whole section at mid-height and its char depth char_depth (m).
 * A brace (d.wood_buckling_length > 0 or d.wood_axial_capacity > 0) is also checked on its axial force: its
 * compression_capacity is then the least of Fb times the area, wood_column_load() of the section left over
 * wood_buckling_length, and wood_axial_capacity; its tension_capacity the lesser of Fb times the area and
 * wood_axial_capacity; effective is kl / r; and the utilisation is at least the axial force over its capacity.
 */
MemberCheck check_wood_member (const MemberDesign& d, double length, double E, double depth, double char_depth,
                               const std::vector<WoodForces>& sections);

} // namespace erf_towers

#endif
