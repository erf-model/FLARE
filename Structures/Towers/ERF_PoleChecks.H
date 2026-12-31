#ifndef ERF_POLE_CHECKS_H
#define ERF_POLE_CHECKS_H

/**
 * The strength checks of a tubular steel pole's members: the normal and shear stresses of a round
 * or regular polygonal tube under its axial force, bending moments, shear forces and torsion,
 * against the stresses ASCE/SEI 48-19 (Design of Steel Transmission Pole Structures) permits in
 * Section 5.2, with the section properties of its Appendix B. The steel's yield strength and
 * modulus fall with its temperature as in the lattice checks (steel_reduction(), EN 1993-1-2
 * Table 3.1); ASCE/SEI 48 itself has no rule for heated steel.
 *
 * Conventions: SI units (m, N, Pa); axial forces are tension positive; temperatures in degrees
 * Celsius. A member's utilisation is the largest ratio of a combined stress to the stress permitted
 * at that point (1: at the limit). The stresses are nominal: the loads are the frame's as computed,
 * from a linear analysis and without load factors.
 */

#include <string>
#include <vector>

#include "ERF_MemberChecks.H"

namespace erf_towers {

/** Young's modulus of a pole's steel at 20 C (Pa): ASCE/SEI 48-19 Section 5.2.1.2, 200 GPa. */
constexpr double pole_steel_modulus = 2.0e11;

/** A tube's cross-section: round, or a regular polygon of 8, 12 or 16 sides. */
struct PoleSection
{
    double diameter{0.0};     //!< D_o: the outside diameter, across the flats of a polygon (m)
    double wall{0.0};         //!< t: the wall thickness (m)
    int sides{0};             //!< 0: round; 8, 12 or 16: a regular polygon
    double bend_radius{0.0};  //!< the inside bend radius at a polygon's corners (m, in [0, 4 t]; 0: sharp corners)

    /** An empty string when the section is one the checks cover, else the problem (what names the section). */
    std::string validate (const std::string& what) const;
};

/** The properties of a thin-walled tube from its mid-line, D = D_o - t across the flats (ASCE/SEI 48-19 Appendix B). */
struct PoleProperties
{
    double A{0.0};          //!< area (m^2)
    double I{0.0};          //!< second moment about any axis through the centre (m^4)
    double J{0.0};          //!< torsion constant of the closed wall, 4 A_e^2 t / p (m^4)
    double r{0.0};          //!< radius of gyration (m)
    double c{0.0};          //!< the extreme fibre's distance: D_o / 2, a polygon's corner at D_o / (2 cos(pi/n)) (m)
    double flat{0.0};       //!< w: a polygon's flat width between its bends, tan(pi/n) (D_o - 2 t - 2 BR) (m; 0: round)
    double shear{0.0};      //!< the largest flexural shear stress per unit shear force, Q / (I b) with b = 2 t (1/m^2)
    double torsion{0.0};    //!< the torsional shear stress per unit torque at the outer wall, c / J in Appendix B's form (1/m^3)
    double perimeter{0.0};  //!< the outside perimeter, which exchanges heat (m)
};

PoleProperties pole_properties (const PoleSection& s);

/** The wind shape factor of a pole's cross-section (RUS Bulletin 1724E-204): 1.0 round and 12 sides, 1.4 for 8 sides; 0: none given (16 sides). */
double pole_shape_factor (int sides);

/**
 * The compressive stress permitted on a tube's wall, F_a (Pa), at yield strength Fy and modulus E:
 * - a polygon, by its sides (bend angle) and, for 8 sides, the axial stress f_a (Pa): eqs (5.2-6) to (5.2-11)
 *   in lambda = (w/t) sqrt(Fy/E); above their range the elastic stress 3.62 E / (w/t)^2 of the commentary
 *   (C5.2-1 to C5.2-3), which continues them and which no tests support (thin is then set);
 * - a round tube: eqs (5.2-13) and (5.2-14) in D_o/t; above 0.414 E/Fy eq (5.2-14) is continued (thin is set).
 */
double pole_compression_stress (const PoleSection& s, double axial_stress, double yield, double E, bool& thin);

/** The bending stress permitted on a round tube, F_b (Pa): eqs (5.2-15) and (5.2-16), continued above 0.414 E/Fy (thin is set). */
double pole_bending_stress (const PoleSection& s, double yield, double E, bool& thin);

/** Whether the section is within the range of ASCE/SEI 48-19's equations at Fy and E: lambda or D_o/t at most their upper limit. */
bool pole_within_equations (const PoleSection& s, double yield, double E);

/** The forces on one cross-section of a member. */
struct PoleForces
{
    double axial{0.0};    //!< N, tension positive
    double shear{0.0};    //!< the resultant shear force (N, >= 0)
    double moment{0.0};   //!< the resultant bending moment (N m, >= 0)
    double torque{0.0};   //!< the torsional moment (N m, any sign)
};

/**
 * The largest ratio of stress to permitted stress on the section under f, at three points, each with the
 * flexural and the torsional shear (f holds magnitudes, so the shear may peak at any of them; this bounds
 * eqs (5.2-20) and (5.2-21) around the whole wall): the compression fibre (normal stress M c / I - P / A,
 * against F_a for a polygon and F_b for a round tube, and eq (5.2-12), f_a / F_a + f_b / F_b, for a round
 * tube in compression), the tension fibre (M c / I + P / A, against Fy) and the neutral axis (P / A, against
 * F_a when the member bends or is in compression, Fy in pure tension).
 * Infinite when the steel has no strength left and the section carries a load. Fa returns F_a.
 */
double pole_utilisation (const PoleSection& s, const PoleProperties& p, const PoleForces& f, double yield, double E, double& Fa,
                         bool& thin);

/**
 * Check one pole member: d holds its section (pole_diameter, pole_wall, pole_sides, pole_bend_radius) and
 * yield strength at 20 C; length (m) is the member's; E (Pa) its modulus at 20 C; theta (C) its temperature;
 * sections the forces at the cross-sections to check (the ends of its elements, the member's second end
 * last: that one is checked on pole_diameter_top, a tapered segment's narrower upper end). In the result, w_t is w/t
 * of a polygon and D_o/t of a round tube, the capacities are Fy A and F_a A at the member's temperature, and
 * utilisation is the largest pole_utilisation().
 */
MemberCheck check_pole_member (const MemberDesign& d, double length, double E, double theta, const std::vector<PoleForces>& sections);

} // namespace erf_towers

#endif
