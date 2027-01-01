#ifndef ERF_WOOD_H_FRAME_H
#define ERF_WOOD_H_FRAME_H

/**
 * The frame of a wood H-frame: two solid round wood poles, each on its own foundation, a rectangular
 * timber cross-arm across both and, optionally, an X-brace of two crossed timbers between them.
 * Tower-local axes: the origin midway between the poles' bases, x along the line, y along the cross-arm,
 * z up; the poles stand at y = +spacing/2 (the first) and y = -spacing/2.
 *
 * Each pole is a stepped shaft as a wood pole's (ERF_WoodPoleFrame.H): one beam element per segment with
 * the section at its mid-height, and a joint more at each height an X-brace meets it.
 *
 * The cross-arm is one continuous timber beside the poles, its axis at x = (top diameter + arm width)/2,
 * held to each pole by a through-bolt along x. A bolt is a short beam with the bending and axial stiffness
 * of the pole's top section and next to no torsional stiffness: it passes forces and the moments about y
 * and z, and turns freely about its own axis, so the cross-arm is hinged to the poles in the frame's
 * plane, as RUS Bulletin 1724E-200 section 13.e takes the poles of an H-frame (a point of zero moment at
 * the cross-arm). A bolt is a member of role MemberRole::Bolt: not checked, not charred, without mass.
 *
 * The X-brace lies in the poles' plane: four members from the poles' joints at its bottom and top heights
 * to one joint where the two timbers cross and are bolted together. Its members are fixed to the poles'
 * joints (no hinge). Each is checked as a wood member and as a column over its clear length
 * (RUS Bulletin 1724E-200 Eq. 13-17 and Table 13-3: half the diagonal between the poles' faces).
 */

#include <string>
#include <vector>

#include "ERF_FrameInputs.H"
#include "ERF_MemberChecks.H"
#include "ERF_WoodPoleFrame.H"

namespace erf_towers {

/** The dimensions and the wood of a generated wood H-frame. */
struct WoodHFrameSpec
{
    /** each pole and the cross-arm, as a wood pole's; arm_length is the cross-arm's from tip to tip, across both poles */
    WoodPoleSpec pole;
    double spacing{0.0};        //!< the poles' axes apart (m, > base_diameter; arm_length must exceed spacing + top_diameter)
    double brace_bottom{0.0};   //!< the height the X-brace meets the poles at its foot (m; 0 with brace_top = 0: no X-brace)
    double brace_top{0.0};      //!< and at its head (m, in (brace_bottom, arm_height))
    double brace_width{0.0};    //!< an X-brace timber's width along the line (m, > 0 with an X-brace)
    double brace_depth{0.0};    //!< and its depth in the poles' plane (m, > 0 with an X-brace)
    double brace_capacity{0.0}; //!< the tension or compression a brace's hardware holds (N, >= 0; 0: not checked)

    /**
     * Where lines hang from the cross-arm between the poles (m along it from its centre): the cross-arm gets a joint there, so that its
     * bending moment under the load is found. One within h_frame_min_element of a pole, the centre or another adds none.
     */
    std::vector<double> arm_loads;

    bool braced () const { return brace_bottom != 0.0 || brace_top != 0.0; }
    /** An empty string when the dimensions describe an H-frame, else the first problem. */
    std::string validate () const;
    /** The heights of a pole's joints from its base to the cross-arm, ascending: the segments' ends and the X-brace's two. */
    std::vector<double> shaft_heights () const;
    /** The cross-arm's offset from the poles' plane along x (m): half the top diameter and half the cross-arm's width. */
    double arm_offset () const { return 0.5 * (pole.top_diameter + pole.arm_width); }
    /** A brace member's effective unbraced length (m): half the diagonal between the poles' faces at the brace's mid-height. */
    double brace_length () const;
};

/** A bolt's torsion constant over the polar moment of the pole's top section: small enough that the hinge passes no moment. */
constexpr double h_frame_bolt_torsion = 1.0e-8;

/** The least distance between an X-brace's height and a segment's end that it does not coincide with (m): shorter beams are refused. */
constexpr double h_frame_min_element = 0.05;
//! a brace's height within this fraction of the cross-arm's height of a segment's end is on that end (an input
//! read in single precision lies about 1e-7 of it off)
constexpr double h_frame_on_end = 1.0e-5;

/**
 * Generate the H-frame and the design data of its members: the first pole's shaft and peak, the second
 * pole's, the cross-arm's four members (one more per joint of arm_loads) from the tip at -y to the tip at +y, the two bolts (first pole's
 * first), then the X-brace's four members (first pole's foot, first pole's head, second pole's foot,
 * second pole's head, each to the crossing). Supports: the two bases, the first pole's first, fixed in
 * all six directions. The interface joint is the cross-arm's centre. load_joints, when not null, receives
 * every joint's id. Returns an empty string, or the problem with the dimensions.
 */
std::string wood_h_frame (const WoodHFrameSpec& spec, FrameInputs& in, std::vector<MemberDesign>& designs, std::vector<int>* load_joints = nullptr);

} // namespace erf_towers

#endif
