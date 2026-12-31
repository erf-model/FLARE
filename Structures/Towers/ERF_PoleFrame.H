#ifndef ERF_POLE_FRAME_H
#define ERF_POLE_FRAME_H

/**
 * The frame of a tubular steel pole: a tapered shaft of round or regular polygonal section fixed at
 * one foundation, a peak above the cross-arm at the shaft's top diameter, and a round tube as the
 * cross-arm, fixed to the shaft at the cross-arm's height. The shaft is stepped: each of its beam
 * elements has the section at its mid-height. Tower-local axes: the origin at the base centre,
 * x along the line, y along the cross-arm, z up.
 */

#include <string>
#include <vector>

#include "ERF_FrameInputs.H"
#include "ERF_MemberChecks.H"

namespace erf_towers {

/** The dimensions and the steel of a generated pole. */
struct PoleSpec
{
    double base_diameter{0.0};  //!< the shaft's outside diameter at the ground, across the flats of a polygon (m, > 0)
    double top_diameter{0.0};   //!< and at the cross-arm (m, in (0, base_diameter]); the peak keeps it
    double wall{0.0};           //!< the shaft's wall thickness (m)
    int sides{0};               //!< 0: round; 8, 12 or 16: a regular polygon
    double bend_radius{0.0};    //!< the inside bend radius at a polygon's corners (m)
    double arm_height{0.0};     //!< the height of the cross-arm's axis, where the lines hang (m, > 0)
    double arm_length{0.0};     //!< tip to tip (m, > top_diameter)
    double arm_diameter{0.0};   //!< the round cross-arm's outside diameter (m)
    double arm_wall{0.0};       //!< and wall thickness (m)
    double peak{0.0};           //!< the shaft above the cross-arm (m, >= 0)
    int segments{0};            //!< the shaft's beam elements below the cross-arm (>= 1)
    double E{2.0e11};           //!< Young's modulus (Pa)
    double G{7.7e10};           //!< shear modulus (Pa)
    double rho{7850.0};         //!< density (kg/m^3)
    double yield{3.45e8};       //!< yield strength (Pa)

    /** An empty string when the dimensions describe a pole, else the first problem. */
    std::string validate () const;
    /** The shaft's outside diameter at height z above the base (m): linear to the cross-arm, the top diameter above it. */
    double diameter_at (double z) const;
};

/**
 * Generate the pole's frame (Euler-Bernoulli beams, one element per member) and the design data of its
 * members, every one a pole member (MemberRole::Pole) with its tube's section. The shaft's joints run
 * up from the one support at the base centre, fixed in all six directions; the interface joint is the
 * shaft's joint at the cross-arm. The cross-arm has a joint at each tip and one between the shaft and
 * each tip. load_joints, when not null, receives every joint's id. Returns an empty string, or the
 * problem with the dimensions.
 */
std::string pole_frame (const PoleSpec& spec, FrameInputs& in, std::vector<MemberDesign>& designs, std::vector<int>* load_joints = nullptr);

/**
 * Write the pole members' design data, one row per member: MemberID Role Fy(Pa) Do(m) t(m) Sides BendRadius(m) DoTop(m),
 * Do the diameter the member's stiffness is found from and DoTop the one at its upper end.
 * Returns false when the file cannot be written. Not collective: call it on the I/O rank only.
 */
bool write_pole_designs (const std::string& path, const std::vector<MemberDesign>& designs, const std::string& title);

} // namespace erf_towers

#endif
