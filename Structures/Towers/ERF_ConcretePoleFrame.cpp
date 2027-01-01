// The frame of a prestressed concrete pole: a stepped hollow round shaft on one fixed support, a peak and a steel cross-arm.

#include "ERF_ConcretePoleFrame.H"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>

#include "ERF_PoleChecks.H"

namespace erf_towers {

std::string ConcretePoleSpec::validate () const
{
    auto positive = [] (double x) { return std::isfinite(x) && x > 0.0; };
    if (!positive(base_diameter)) { return "the base diameter must be finite and positive (m)"; }
    if (!(positive(top_diameter) && top_diameter <= base_diameter)) { return "the top diameter must be positive and at most the base diameter (m)"; }
    if (!(positive(base_wall) && positive(top_wall) && 2.0 * base_wall < base_diameter && 2.0 * top_wall < top_diameter)) {
        return "the walls must be positive and under half the diameter (m)";
    }
    if (!positive(arm_height)) { return "the cross-arm's height must be finite and positive (m)"; }
    if (!(positive(arm_length) && arm_length > top_diameter)) { return "the cross-arm's length must exceed the shaft's top diameter (m)"; }
    if (!(std::isfinite(peak) && peak >= 0.0)) { return "the peak must be finite and >= 0 (m)"; }
    if (segments < 1) { return "the shaft needs at least one segment"; }
    if (!(positive(density) && positive(arm_yield))) { return "the concrete's density and the cross-arm's yield strength must be positive"; }
    const std::string err = material.validate();
    if (!err.empty()) { return err; }
    if (!(material.strand_depth < std::min(base_wall, top_wall))) { return "the strands must lie within the wall"; }
    return PoleSection{arm_diameter, arm_wall, 0, 0.0}.validate("the cross-arm's tube");
}

double ConcretePoleSpec::diameter_at (double z) const
{
    if (z >= arm_height) { return top_diameter; }
    return base_diameter + (top_diameter - base_diameter) * std::max(0.0, z) / arm_height;
}

double ConcretePoleSpec::wall_at (double z) const
{
    if (z >= arm_height) { return top_wall; }
    return base_wall + (top_wall - base_wall) * std::max(0.0, z) / arm_height;
}

void concrete_ends (const MemberDesign& d, ConcreteSection& below, ConcreteSection& above)
{
    above = ConcreteSection{d.pole_diameter_top > 0.0 ? d.pole_diameter_top : d.pole_diameter,
                            d.concrete_wall_top > 0.0 ? d.concrete_wall_top : d.pole_wall};
    // the design holds the section at mid-height: the lower end is as far from it as the upper
    below = ConcreteSection{2.0 * d.pole_diameter - above.diameter, 2.0 * d.pole_wall - above.wall};
}

std::string concrete_pole_frame (const ConcretePoleSpec& s, FrameInputs& in, std::vector<MemberDesign>& designs, std::vector<int>* load_joints)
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
    // a round tube between joints a and b, with its own property set (a fire reduces each member's alone)
    auto member = [&] (int a, int b, double D, double t, double E, double G, double rho) -> MemberDesign& {
        FrameSection fs;
        fs.id = static_cast<int>(in.sections.size()) + 1;
        fs.E = E; fs.G = G; fs.rho = rho;
        fs.shape = SectionShape::Circular;
        fs.D = D;
        fs.t = t;
        in.sections.push_back(fs);
        FrameMember m;
        m.id = static_cast<int>(in.members.size()) + 1;
        m.joint_a = a; m.joint_b = b; m.section = fs.id; m.shape = fs.shape;
        in.members.push_back(m);
        MemberDesign d;
        d.member = m.id;
        d.pole_diameter = D; d.pole_wall = t;
        designs.push_back(d);
        return designs.back();
    };
    // G from Poisson's ratio 0.2; only the shaft's twist depends on it
    const double Ec = s.material.modulus, Gc = Ec / 2.4;
    bool overstressed = false;
    auto concrete = [&] (int a, int b, double z_mid, double z_top) {
        MemberDesign& d = member(a, b, s.diameter_at(z_mid), s.wall_at(z_mid), Ec, Gc, s.density);
        d.role = MemberRole::Concrete;
        d.yield = s.material.strength;
        d.pole_diameter_top = s.diameter_at(z_top);
        d.concrete_wall_top = s.wall_at(z_top);
        ConcreteSection below, above;
        concrete_ends(d, below, above);
        const ConcreteCapacity c = concrete_capacity(s.material, below, above, ConcreteDamage());
        d.concrete_moment = c.moment; d.concrete_moment_top = c.moment_top;
        d.concrete_tension = c.tension; d.concrete_compression = c.compression;
        overstressed = overstressed || c.compression < 0.01 * s.material.strength * above.area();
        d.concrete_cracking = concrete_cracking_moment(s.material, below);
        d.concrete_cracking_top = concrete_cracking_moment(s.material, above);
    };

    // the shaft to the cross-arm, each element with the section at its mid-height
    const double dz = s.arm_height / s.segments;
    int below = joint(0.0, 0.0, 0.0);
    const int base = below;
    for (int i = 1; i <= s.segments; ++i) {
        const double z = (i == s.segments) ? s.arm_height : i * dz;
        const int above = joint(0.0, 0.0, z);
        concrete(below, above, (i - 0.5) * dz, z);
        below = above;
    }
    const int top = below;
    // the peak, with the section at the cross-arm
    if (s.peak > 0.0) {
        const int np = std::max(1, static_cast<int>(std::ceil(s.peak / dz - 1.0e-9)));
        for (int i = 1; i <= np; ++i) {
            const int above = joint(0.0, 0.0, s.arm_height + s.peak * i / np);
            concrete(below, above, s.arm_height, s.arm_height);
            below = above;
        }
    }
    // the cross-arm, a steel tube through the shaft: on each side a joint half way from the shaft's face to the tip, and the tip
    const double inner = 0.5 * s.top_diameter, half = 0.5 * s.arm_length;
    for (const double side : {-1.0, 1.0}) {
        const int mid = joint(0.0, side * 0.5 * (inner + half), s.arm_height);
        const int tip = joint(0.0, side * half, s.arm_height);
        const int ends[2][2] = {{top, mid}, {mid, tip}};
        for (const auto& e : ends) {
            MemberDesign& d = member(e[0], e[1], s.arm_diameter, s.arm_wall, pole_steel_modulus, pole_steel_modulus / 2.6, 7850.0);
            d.role = MemberRole::Pole;
            d.yield = s.arm_yield;
        }
    }
    FrameSupport sup;
    sup.joint = base;
    in.supports.push_back(sup);
    in.interface_joints.push_back(top);
    if (load_joints != nullptr) {
        load_joints->clear();
        for (const auto& j : in.joints) { load_joints->push_back(j.id); }
    }
    if (overstressed) {
        return "the strands' prestress uses up the concrete's strength at the shaft's top: fewer or smaller strands, less strand_prestress or a thicker concrete_wall";
    }
    return in.validate();
}

bool write_concrete_designs (const std::string& path, const std::vector<MemberDesign>& designs, const std::string& title)
{
    std::ofstream out(path, std::ios::trunc);
    if (!out) { return false; }
    out << "# " << title << "\n"
        << "# MemberID  Role  fc_or_Fy(Pa)  Do(m)  t(m)  DoTop(m)  tTop(m)  Mn(N_m)  MnTop(N_m)  Mcr(N_m)  McrTop(N_m)  Tension(N)  Compression(N)\n";
    out << std::setprecision(10);
    for (const auto& d : designs) {
        out << d.member << " " << role_name(d.role) << " " << d.yield << " " << d.pole_diameter << " " << d.pole_wall << " "
            << (d.pole_diameter_top > 0.0 ? d.pole_diameter_top : d.pole_diameter) << " "
            << (d.concrete_wall_top > 0.0 ? d.concrete_wall_top : d.pole_wall) << " " << d.concrete_moment << " " << d.concrete_moment_top
            << " " << d.concrete_cracking << " " << d.concrete_cracking_top << " " << d.concrete_tension << " " << d.concrete_compression << "\n";
    }
    return static_cast<bool>(out);
}

} // namespace erf_towers
