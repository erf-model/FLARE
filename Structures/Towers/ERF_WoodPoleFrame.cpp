// The frame of a wood pole: a stepped solid round shaft on one fixed support, a peak and a rectangular timber cross-arm.

#include "ERF_WoodPoleFrame.H"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>

#include "ERF_WoodChecks.H"

namespace erf_towers {

std::string WoodPoleSpec::validate () const
{
    auto positive = [] (double x) { return std::isfinite(x) && x > 0.0; };
    if (!positive(base_diameter)) { return "the base diameter must be finite and positive (m)"; }
    if (!(positive(top_diameter) && top_diameter <= base_diameter)) { return "the top diameter must be positive and at most the base diameter (m)"; }
    if (!positive(arm_height)) { return "the cross-arm's height must be finite and positive (m)"; }
    if (!(positive(arm_length) && arm_length > top_diameter)) { return "the cross-arm's length must exceed the shaft's top diameter (m)"; }
    if (!(positive(arm_width) && positive(arm_depth))) { return "the cross-arm's width and depth must be finite and positive (m)"; }
    if (!(std::isfinite(peak) && peak >= 0.0)) { return "the peak must be finite and >= 0 (m)"; }
    if (segments < 1) { return "the shaft needs at least one segment"; }
    if (!(positive(E) && positive(G) && positive(rho))) { return "the wood's E, G and density must be positive"; }
    if (!(positive(strength) && positive(arm_strength))) { return "the wood's bending strengths must be positive (Pa)"; }
    return std::string();
}

double WoodPoleSpec::diameter_at (double z) const
{
    if (z >= arm_height) { return top_diameter; }
    return base_diameter + (top_diameter - base_diameter) * std::max(0.0, z) / arm_height;
}

std::string wood_pole_frame (const WoodPoleSpec& s, FrameInputs& in, std::vector<MemberDesign>& designs, std::vector<int>* load_joints)
{
    const std::string err = s.validate();
    if (!err.empty()) { return err; }
    in = FrameInputs();
    designs.clear();
    in.theory = BeamTheory::EulerBernoulli;
    in.divisions = 1;

    auto joint = [&] (double x, double y, double z) {
        FrameJoint j;
        j.id = static_cast<int>(in.joints.size()) + 1;
        j.x = {{x, y, z}};
        in.joints.push_back(j);
        return j.id;
    };
    // a member of the section sec between joints a and b, with its own property set (a fire reduces each member's alone)
    auto member = [&] (int a, int b, const WoodSection& sec, double strength) {
        FrameSection fs;
        fs.id = static_cast<int>(in.sections.size()) + 1;
        fs.E = s.E; fs.G = s.G; fs.rho = s.rho;
        if (sec.round()) {
            fs.shape = SectionShape::Circular;
            fs.D = sec.diameter;
        } else {
            fs.shape = SectionShape::Rectangular;
            fs.Sa = sec.width;
            fs.Sb = sec.depth;
        }
        in.sections.push_back(fs);
        FrameMember m;
        m.id = static_cast<int>(in.members.size()) + 1;
        m.joint_a = a; m.joint_b = b; m.section = fs.id; m.shape = fs.shape;
        in.members.push_back(m);
        MemberDesign d;
        d.member = m.id;
        d.role = MemberRole::Wood;
        d.yield = strength;
        d.pole_diameter = sec.diameter; d.wood_width = sec.width; d.wood_depth = sec.depth;
        designs.push_back(d);
    };

    // the shaft to the cross-arm, each element with the section at its mid-height
    const double dz = s.arm_height / s.segments;
    int below = joint(0.0, 0.0, 0.0);
    const int base = below;
    for (int i = 1; i <= s.segments; ++i) {
        const int above = joint(0.0, 0.0, (i == s.segments) ? s.arm_height : i * dz);
        member(below, above, WoodSection{s.diameter_at((i - 0.5) * dz), 0.0, 0.0}, s.strength);
        // the stresses at the segment's upper end are found on the shaft's diameter there
        designs.back().pole_diameter_top = (i == s.segments) ? s.top_diameter : s.diameter_at(i * dz);
        below = above;
    }
    const int top = below;
    // the peak, at the top diameter
    if (s.peak > 0.0) {
        const int np = std::max(1, static_cast<int>(std::ceil(s.peak / dz - 1.0e-9)));
        for (int i = 1; i <= np; ++i) {
            const int above = joint(0.0, 0.0, s.arm_height + s.peak * i / np);
            member(below, above, WoodSection{s.top_diameter, 0.0, 0.0}, s.strength);
            below = above;
        }
    }
    // the cross-arm, a timber through the shaft along y: its local x axis is the frame's x (the line's direction) and
    // its local y axis vertical, so the section's width lies along the line and its depth is vertical. On each side a
    // joint half way from the shaft's surface to the tip, and the tip
    const WoodSection arm{0.0, s.arm_width, s.arm_depth};
    const double inner = 0.5 * s.top_diameter, half = 0.5 * s.arm_length;
    for (const double side : {-1.0, 1.0}) {
        const int mid = joint(0.0, side * 0.5 * (inner + half), s.arm_height);
        const int tip = joint(0.0, side * half, s.arm_height);
        member(top, mid, arm, s.arm_strength);
        member(mid, tip, arm, s.arm_strength);
    }
    FrameSupport sup;
    sup.joint = base;
    in.supports.push_back(sup);
    in.interface_joints.push_back(top);
    if (load_joints != nullptr) {
        load_joints->clear();
        for (const auto& j : in.joints) { load_joints->push_back(j.id); }
    }
    return in.validate();
}

bool write_wood_designs (const std::string& path, const std::vector<MemberDesign>& designs, const std::string& title)
{
    std::ofstream out(path, std::ios::trunc);
    if (!out) { return false; }
    out << "# " << title << "\n"
        << "# MemberID  Role  Fb(Pa)  D(m)  DTop(m)  Width(m)  Depth(m)  BucklingLength(m)  AxialCapacity(N)\n";
    out << std::setprecision(10);
    for (const auto& d : designs) {
        const double top = (d.pole_diameter > 0.0) ? (d.pole_diameter_top > 0.0 ? d.pole_diameter_top : d.pole_diameter) : 0.0;
        out << d.member << " " << role_name(d.role) << " " << d.yield << " " << d.pole_diameter << " " << top << " "
            << d.wood_width << " " << d.wood_depth << " " << d.wood_buckling_length << " " << d.wood_axial_capacity << "\n";
    }
    return static_cast<bool>(out);
}

} // namespace erf_towers
