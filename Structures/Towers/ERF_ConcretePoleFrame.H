#ifndef ERF_CONCRETE_POLE_FRAME_H
#define ERF_CONCRETE_POLE_FRAME_H

/**
 * The frame of a prestressed concrete pole (conductors.<type>.structure = concrete_pole): a hollow round shaft,
 * stepped in segments of constant section, on one fixed support, a peak above the cross-arm and a round steel tube
 * as the cross-arm. Axes: x along the line, y along the cross-arm, z up, the origin at the base's centre.
 */

#include <string>
#include <vector>

#include "ERF_ConcreteChecks.H"
#include "ERF_FrameInputs.H"

namespace erf_towers {

struct ConcretePoleSpec
{
    double base_diameter{0.0};    //!< the shaft's outside diameter at the ground (m)
    double top_diameter{0.0};     //!< at the cross-arm and above (m)
    double base_wall{0.0};        //!< its wall at the ground (m)
    double top_wall{0.0};         //!< at the cross-arm and above (m)
    double arm_height{0.0};       //!< m above the base
    double arm_length{0.0};       //!< tip to tip (m)
    double arm_diameter{0.0};     //!< the cross-arm tube's outside diameter (m)
    double arm_wall{0.0};         //!< and wall (m)
    double arm_yield{0.0};        //!< its steel's yield strength (Pa)
    double peak{0.0};             //!< the shaft above the cross-arm (m)
    int segments{10};
    double density{0.0};          //!< the reinforced concrete's (kg/m^3)
    ConcreteMaterial material;

    std::string validate () const;
    double diameter_at (double z) const;
    double wall_at (double z) const;
};

/**
 * Build the frame, one property set per member, and its members' design data: the shaft's and the peak's members
 * (MemberRole::Concrete) with their cold capacities, the cross-arm's as steel tubes (MemberRole::Pole). The sections
 * are the whole, uncracked concrete's, without the strands' stiffness. load_joints, when given, returns the ids
 * of the joints loads may be tied to. Returns an empty string, or the first problem.
 */
std::string concrete_pole_frame (const ConcretePoleSpec& s, FrameInputs& in, std::vector<MemberDesign>& designs,
                                 std::vector<int>* load_joints = nullptr);

/** The cross-sections at a concrete member's first and second end, from its design data (the section at mid-height and the upper end's). */
void concrete_ends (const MemberDesign& d, ConcreteSection& below, ConcreteSection& above);

/** Write a generated concrete pole's design data, one row per member; false when the file cannot be written. Call on the I/O rank only. */
bool write_concrete_designs (const std::string& path, const std::vector<MemberDesign>& designs, const std::string& title);

} // namespace erf_towers

#endif
