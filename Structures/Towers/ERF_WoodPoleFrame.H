#ifndef ERF_WOOD_POLE_FRAME_H
#define ERF_WOOD_POLE_FRAME_H

/**
 * The frame of a wood pole: a solid round shaft tapering from the ground to the cross-arm, fixed at
 * one foundation, a peak above the cross-arm at the shaft's top diameter, and a solid rectangular
 * timber as the cross-arm, fixed to the shaft at the cross-arm's height. The shaft is stepped: each
 * of its beam elements has the section at its mid-height. Tower-local axes: the origin at the base
 * centre, x along the line, y along the cross-arm, z up. The layout of joints and members is that of
 * the tubular steel pole (ERF_PoleFrame.H).
 */

#include <string>
#include <vector>

#include "ERF_FrameInputs.H"
#include "ERF_MemberChecks.H"

namespace erf_towers {

/** The dimensions and the wood of a generated wood pole. */
struct WoodPoleSpec
{
    double base_diameter{0.0};  //!< the shaft's diameter at the ground (m, > 0)
    double top_diameter{0.0};   //!< and at the cross-arm (m, in (0, base_diameter]); the peak keeps it
    double arm_height{0.0};     //!< the height of the cross-arm's axis, where the lines hang (m, > 0)
    double arm_length{0.0};     //!< tip to tip (m, > top_diameter)
    double arm_width{0.0};      //!< the cross-arm's horizontal width, along the line (m, > 0)
    double arm_depth{0.0};      //!< and its vertical depth (m, > 0)
    double peak{0.0};           //!< the shaft above the cross-arm (m, >= 0)
    int segments{0};            //!< the shaft's beam elements below the cross-arm (>= 1)
    double E{0.0};              //!< the wood's modulus of elasticity (Pa, > 0)
    double G{0.0};              //!< its shear modulus (Pa, > 0)
    double rho{0.0};            //!< its density (kg/m^3, > 0)
    double strength{0.0};       //!< the shaft's bending strength, the modulus of rupture (Pa, > 0)
    double arm_strength{0.0};   //!< the cross-arm's (Pa, > 0)

    /** An empty string when the dimensions describe a pole, else the first problem. */
    std::string validate () const;
    /** The shaft's diameter at height z above the base (m): linear to the cross-arm, the top diameter above it. */
    double diameter_at (double z) const;
};

/**
 * Generate the wood pole's frame (Euler-Bernoulli beams, one element per member, every member with its
 * own property set) and the design data of its members, every one a wood member (MemberRole::Wood) with
 * its section and its bending strength in MemberDesign::yield. The shaft's joints run up from the one
 * support at the base centre, fixed in all six directions; the interface joint is the shaft's joint at
 * the cross-arm. The cross-arm has a joint at each tip and one between the shaft and each tip.
 * load_joints, when not null, receives every joint's id. Returns an empty string, or the problem with
 * the dimensions.
 */
std::string wood_pole_frame (const WoodPoleSpec& spec, FrameInputs& in, std::vector<MemberDesign>& designs, std::vector<int>* load_joints = nullptr);

/**
 * Write the wood members' design data, one row per member: MemberID Role Fb(Pa) D(m) DTop(m) Width(m) Depth(m)
 * BucklingLength(m) AxialCapacity(N), D the diameter a round member's stiffness is found from and DTop the one
 * at its upper end (0 0 for a rectangle, whose Width and Depth follow; 0 0 for a round member); the last two
 * are an H-frame's braces' (0 0 otherwise). An H-frame's bolts have a row of zeros with the role bolt.
 * Returns false when the file cannot be written. Not collective: call it on the I/O rank only.
 */
bool write_wood_designs (const std::string& path, const std::vector<MemberDesign>& designs, const std::string& title);

} // namespace erf_towers

#endif
