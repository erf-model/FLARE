// The frame of a wood H-frame: two stepped wood poles on two fixed supports, a timber cross-arm hinged to them by bolts, an X-brace.

#include "ERF_WoodHFrame.H"

#include <algorithm>
#include <array>
#include <cmath>

#include "ERF_WoodChecks.H"

namespace erf_towers {

std::string WoodHFrameSpec::validate () const
{
    const std::string err = pole.validate();
    if (!err.empty()) { return err; }
    auto positive = [] (double x) { return std::isfinite(x) && x > 0.0; };
    if (!(positive(spacing) && spacing > pole.base_diameter)) { return "the poles' spacing must exceed the base diameter (m)"; }
    if (!std::all_of(arm_loads.begin(), arm_loads.end(), [&] (double y) { return std::abs(y) < 0.5 * spacing; })) {
        return "a joint of the cross-arm for a line must lie between the poles";
    }
    if (!(pole.arm_length > spacing + pole.top_diameter)) {
        return "the cross-arm's length must exceed the poles' spacing plus the top diameter (m): it runs past both poles";
    }
    if (!(std::isfinite(brace_capacity) && brace_capacity >= 0.0)) { return "the brace's hardware capacity must be finite and >= 0 (N)"; }
    if (!braced()) { return std::string(); }
    if (!(positive(brace_bottom) && std::isfinite(brace_top) && brace_top > brace_bottom && brace_top < pole.arm_height)) {
        return "the X-brace's heights must satisfy 0 < bottom < top < the cross-arm's height (m)";
    }
    if (!(positive(brace_width) && positive(brace_depth))) { return "the X-brace's width and depth must be finite and positive (m)"; }
    // a brace's joint on a pole coincides with a segment's end, or stands clear of it
    const double dz = pole.arm_height / pole.segments;
    for (const double z : {brace_bottom, brace_top}) {
        const double off = std::abs(z - dz * std::round(z / dz));
        if (off > h_frame_on_end * pole.arm_height && off < h_frame_min_element) {
            return "the X-brace's height (x_brace) " + std::to_string(z) + " m lies " + std::to_string(off) + " m from a segment's end: put it on "
                   "the end or at least " + std::to_string(h_frame_min_element) + " m from it";
        }
    }
    if (brace_top - brace_bottom < h_frame_min_element) { return "the X-brace's heights must be at least " + std::to_string(h_frame_min_element) + " m apart"; }
    return std::string();
}

std::vector<double> WoodHFrameSpec::shaft_heights () const
{
    const double dz = pole.arm_height / pole.segments;
    std::vector<double> z;
    for (int i = 0; i <= pole.segments; ++i) { z.push_back((i == pole.segments) ? pole.arm_height : i * dz); }
    if (braced()) {
        for (const double zb : {brace_bottom, brace_top}) {
            const bool on = std::any_of(z.begin(), z.end(), [&] (double q) { return std::abs(q - zb) <= h_frame_on_end * pole.arm_height; });
            if (!on) { z.push_back(zb); }
        }
        std::sort(z.begin(), z.end());
    }
    return z;
}

double WoodHFrameSpec::brace_length () const
{
    if (!braced()) { return 0.0; }
    const double half = 0.5 * std::hypot(spacing, brace_top - brace_bottom);
    const double D = pole.diameter_at(0.5 * (brace_bottom + brace_top));
    return half * (spacing - D) / spacing;
}

std::string wood_h_frame (const WoodHFrameSpec& s, FrameInputs& in, std::vector<MemberDesign>& designs, std::vector<int>* load_joints)
{
    const std::string err = s.validate();
    if (!err.empty()) { return err; }
    const WoodPoleSpec& p = s.pole;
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
    auto add_member = [&] (int a, int b, const FrameSection& fs) {
        in.sections.push_back(fs);
        FrameMember m;
        m.id = static_cast<int>(in.members.size()) + 1;
        m.joint_a = a; m.joint_b = b; m.section = fs.id; m.shape = fs.shape;
        in.members.push_back(m);
        return m.id;
    };
    // a wood member of the section sec between joints a and b, with its own property set (a fire reduces each member's alone)
    auto member = [&] (int a, int b, const WoodSection& sec, double strength) {
        FrameSection fs;
        fs.id = static_cast<int>(in.sections.size()) + 1;
        fs.E = p.E; fs.G = p.G; fs.rho = p.rho;
        if (sec.round()) {
            fs.shape = SectionShape::Circular;
            fs.D = sec.diameter;
        } else {
            fs.shape = SectionShape::Rectangular;
            fs.Sa = sec.width;
            fs.Sb = sec.depth;
        }
        MemberDesign d;
        d.member = add_member(a, b, fs);
        d.role = MemberRole::Wood;
        d.yield = strength;
        d.pole_diameter = sec.diameter; d.wood_width = sec.width; d.wood_depth = sec.depth;
        designs.push_back(d);
    };

    const std::vector<double> zs = s.shaft_heights();
    const double dz = p.arm_height / p.segments;
    const double tol = h_frame_on_end * p.arm_height;
    auto at_height = [&] (const std::vector<int>& ids, double z) {
        for (std::size_t i = 0; i < zs.size(); ++i) { if (std::abs(zs[i] - z) <= tol) { return ids[i]; } }
        return -1;
    };
    // the two poles: the shaft to the cross-arm, each element with the section at its mid-height, then the peak
    std::array<int,2> base{}, top{}, foot{}, head{};
    for (std::size_t k = 0; k < 2; ++k) {
        const double y = (k == 0 ? 0.5 : -0.5) * s.spacing;
        std::vector<int> ids;
        for (std::size_t i = 0; i < zs.size(); ++i) {
            ids.push_back(joint(0.0, y, zs[i]));
            if (i > 0) {
                member(ids[i - 1], ids[i], WoodSection{p.diameter_at(0.5 * (zs[i - 1] + zs[i])), 0.0, 0.0}, p.strength);
                // the stresses at the element's upper end are found on the shaft's diameter there
                designs.back().pole_diameter_top = p.diameter_at(zs[i]);
            }
        }
        base[k] = ids.front();
        top[k] = ids.back();
        if (s.braced()) { foot[k] = at_height(ids, s.brace_bottom); head[k] = at_height(ids, s.brace_top); }
        if (p.peak > 0.0) {
            const int np = std::max(1, static_cast<int>(std::ceil(p.peak / dz - 1.0e-9)));
            int below = top[k];
            for (int i = 1; i <= np; ++i) {
                const int above = joint(0.0, y, p.arm_height + p.peak * i / np);
                member(below, above, WoodSection{p.top_diameter, 0.0, 0.0}, p.strength);
                below = above;
            }
        }
    }
    // the cross-arm beside the poles, from the tip at -y to the tip at +y: its local x axis is the frame's x (the line's
    // direction) and its local y axis vertical, so the section's width lies along the line and its depth is vertical
    const double e = s.arm_offset(), half = 0.5 * p.arm_length;
    const WoodSection arm{0.0, p.arm_width, p.arm_depth};
    std::vector<double> ys{-half, -0.5 * s.spacing, 0.0, 0.5 * s.spacing, half};
    for (const double y : s.arm_loads) {
        if (std::all_of(ys.begin(), ys.end(), [&] (double q) { return std::abs(q - y) >= h_frame_min_element; })) { ys.push_back(y); }
    }
    std::sort(ys.begin(), ys.end());
    int at_a = 0, at_b = 0, centre = 0, before = 0;
    for (const double y : ys) {
        const int here = joint(e, y, p.arm_height);
        if (before != 0) { member(before, here, arm, p.arm_strength); }
        if (y == -0.5 * s.spacing) { at_b = here; }
        if (y == 0.0) { centre = here; }
        if (y == 0.5 * s.spacing) { at_a = here; }
        before = here;
    }
    // the bolts: the pole's top section in bending and along the bolt, and a torsion constant that leaves the hinge free
    {
        const double pi = 3.14159265358979323846;
        const double D = p.top_diameter;
        for (std::size_t k = 0; k < 2; ++k) {
            FrameSection fs;
            fs.id = static_cast<int>(in.sections.size()) + 1;
            fs.shape = SectionShape::Arbitrary;
            fs.E = p.E; fs.G = p.G; fs.rho = 0.0;
            fs.A = 0.25 * pi * D * D;
            fs.Asx = fs.A; fs.Asy = fs.A;
            fs.Ixx = pi * std::pow(D, 4) / 64.0;
            fs.Iyy = fs.Ixx;
            fs.J0 = 0.0;
            fs.Jt = h_frame_bolt_torsion * 2.0 * fs.Ixx;
            MemberDesign d;
            d.member = add_member(top[k], (k == 0) ? at_a : at_b, fs);
            d.role = MemberRole::Bolt;
            designs.push_back(d);
        }
    }
    // the X-brace: its timbers' width along the line (local x) and their depth in the poles' plane (local y)
    if (s.braced()) {
        const int cross = joint(0.0, 0.0, 0.5 * (s.brace_bottom + s.brace_top));
        const WoodSection brace{0.0, s.brace_width, s.brace_depth};
        const double kl = s.brace_length();
        for (std::size_t k = 0; k < 2; ++k) {
            for (const int end : {foot[k], head[k]}) {
                member(end, cross, brace, p.arm_strength);
                designs.back().wood_buckling_length = kl;
                designs.back().wood_axial_capacity = s.brace_capacity;
            }
        }
    }
    for (std::size_t k = 0; k < 2; ++k) {
        FrameSupport sup;
        sup.joint = base[k];
        in.supports.push_back(sup);
    }
    in.interface_joints.push_back(centre);
    if (load_joints != nullptr) {
        load_joints->clear();
        for (const auto& j : in.joints) { load_joints->push_back(j.id); }
    }
    return in.validate();
}

} // namespace erf_towers
