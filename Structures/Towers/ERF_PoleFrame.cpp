// The frame of a tubular steel pole: a stepped shaft on one fixed support, a peak and a round cross-arm.

#include "ERF_PoleFrame.H"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>

#include "ERF_PoleChecks.H"

namespace erf_towers {

std::string PoleSpec::validate () const
{
    auto positive = [] (double x) { return std::isfinite(x) && x > 0.0; };
    if (!positive(base_diameter)) { return "the base diameter must be finite and positive (m)"; }
    if (!(positive(top_diameter) && top_diameter <= base_diameter)) { return "the top diameter must be positive and at most the base diameter (m)"; }
    if (!positive(arm_height)) { return "the cross-arm's height must be finite and positive (m)"; }
    if (!(positive(arm_length) && arm_length > top_diameter)) { return "the cross-arm's length must exceed the shaft's top diameter (m)"; }
    if (!(std::isfinite(peak) && peak >= 0.0)) { return "the peak must be finite and >= 0 (m)"; }
    if (segments < 1) { return "the shaft needs at least one segment"; }
    if (!(positive(E) && positive(G) && positive(rho) && positive(yield))) { return "the steel's E, G, density and yield strength must be positive"; }
    for (const double d : {top_diameter, base_diameter}) {
        const std::string err = PoleSection{d, wall, sides, bend_radius}.validate("the shaft at a diameter of " + std::to_string(d) + " m");
        if (!err.empty()) { return err; }
    }
    return PoleSection{arm_diameter, arm_wall, 0, 0.0}.validate("the cross-arm's tube");
}

double PoleSpec::diameter_at (double z) const
{
    if (z >= arm_height) { return top_diameter; }
    return base_diameter + (top_diameter - base_diameter) * std::max(0.0, z) / arm_height;
}

std::string pole_frame (const PoleSpec& s, FrameInputs& in, std::vector<MemberDesign>& designs, std::vector<int>* load_joints)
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
    // a member of the tube sec between joints a and b, with its own property set
    auto member = [&] (int a, int b, const PoleSection& sec) {
        const PoleProperties p = pole_properties(sec);
        FrameSection fs;
        fs.id = static_cast<int>(in.sections.size()) + 1;
        fs.E = s.E; fs.G = s.G; fs.rho = s.rho;
        if (sec.sides == 0) {
            fs.shape = SectionShape::Circular;
            fs.D = sec.diameter;
            fs.t = sec.wall;
        } else {
            // a regular polygon bends alike about every axis through its centre
            fs.shape = SectionShape::Arbitrary;
            fs.A = p.A; fs.Asx = 0.5 * p.A; fs.Asy = 0.5 * p.A;
            fs.Ixx = p.I; fs.Iyy = p.I; fs.J0 = 2.0 * p.I; fs.Jt = p.J;
        }
        in.sections.push_back(fs);
        FrameMember m;
        m.id = static_cast<int>(in.members.size()) + 1;
        m.joint_a = a; m.joint_b = b; m.section = fs.id; m.shape = fs.shape;
        in.members.push_back(m);
        MemberDesign d;
        d.member = m.id;
        d.role = MemberRole::Pole;
        d.yield = s.yield;
        d.pole_diameter = sec.diameter; d.pole_wall = sec.wall; d.pole_sides = sec.sides; d.pole_bend_radius = sec.bend_radius;
        designs.push_back(d);
    };

    // the shaft to the cross-arm, each element with the section at its mid-height
    const double dz = s.arm_height / s.segments;
    int below = joint(0.0, 0.0, 0.0);
    const int base = below;
    for (int i = 1; i <= s.segments; ++i) {
        const int above = joint(0.0, 0.0, (i == s.segments) ? s.arm_height : i * dz);
        member(below, above, PoleSection{s.diameter_at((i - 0.5) * dz), s.wall, s.sides, s.bend_radius});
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
            member(below, above, PoleSection{s.top_diameter, s.wall, s.sides, s.bend_radius});
            below = above;
        }
    }
    // the cross-arm, a round tube through the shaft: on each side a joint half way from the shaft's wall to the tip, and the tip
    const PoleSection arm{s.arm_diameter, s.arm_wall, 0, 0.0};
    const double inner = 0.5 * s.top_diameter, half = 0.5 * s.arm_length;
    for (const double side : {-1.0, 1.0}) {
        const int mid = joint(0.0, side * 0.5 * (inner + half), s.arm_height);
        const int tip = joint(0.0, side * half, s.arm_height);
        member(top, mid, arm);
        member(mid, tip, arm);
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

bool write_pole_designs (const std::string& path, const std::vector<MemberDesign>& designs, const std::string& title)
{
    std::ofstream out(path, std::ios::trunc);
    if (!out) { return false; }
    out << "# " << title << "\n"
        << "# MemberID  Role  Fy(Pa)  Do(m)  t(m)  Sides  BendRadius(m)  DoTop(m)\n";
    out << std::setprecision(10);
    for (const auto& d : designs) {
        out << d.member << " " << role_name(d.role) << " " << d.yield << " " << d.pole_diameter << " " << d.pole_wall << " "
            << d.pole_sides << " " << d.pole_bend_radius << " " << (d.pole_diameter_top > 0.0 ? d.pole_diameter_top : d.pole_diameter) << "\n";
    }
    return static_cast<bool>(out);
}

} // namespace erf_towers
