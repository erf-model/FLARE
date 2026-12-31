// The strength checks of a wood pole's members and the section a fire leaves of them (RUS Bulletin 1724E-200; Koenig 2005).

#include "ERF_WoodChecks.H"

#include <algorithm>
#include <cmath>
#include <limits>

namespace erf_towers {

namespace {
constexpr double pi = 3.14159265358979323846;
}

std::string WoodSection::validate (const std::string& what) const
{
    auto positive = [] (double x) { return std::isfinite(x) && x > 0.0; };
    if (diameter != 0.0) {
        if (!positive(diameter)) { return what + ": the diameter must be finite and positive (m)"; }
        if (width != 0.0 || depth != 0.0) { return what + ": a round section has no width or depth"; }
        return std::string();
    }
    if (!(positive(width) && positive(depth))) { return what + ": the width and the depth must be finite and positive (m)"; }
    return std::string();
}

double WoodSection::area () const
{
    return round() ? 0.25 * pi * diameter * diameter : width * depth;
}

double WoodSection::modulus_x () const
{
    return round() ? pi * diameter * diameter * diameter / 32.0 : width * depth * depth / 6.0;
}

double WoodSection::modulus_y () const
{
    return round() ? modulus_x() : depth * width * width / 6.0;
}

double wood_effective_depth (bool round, double char_depth, double exposed, double layer, double build_time)
{
    if (!(char_depth > 0.0)) { return 0.0; }
    const double grown = (build_time > 0.0) ? std::min(1.0, std::max(0.0, exposed) / build_time) : 1.0;
    return (round ? 1.0 : wood_notional_char_ratio) * char_depth + layer * grown;
}

WoodSection wood_reduced_section (const WoodSection& s, double depth, double floor, bool& through)
{
    through = false;
    WoodSection r = s;
    auto reduce = [&] (double x) {
        const double left = x - 2.0 * std::max(0.0, depth);
        if (!(left > floor * x)) { through = true; return floor * x; }
        return left;
    };
    if (s.round()) {
        r.diameter = reduce(s.diameter);
    } else {
        r.width = reduce(s.width);
        r.depth = reduce(s.depth);
    }
    return r;
}

double wood_min_width (double char_depth)
{
    const double d = std::max(0.0, char_depth);
    return (d >= 0.013) ? 2.0 * d + 0.080 : 8.15 * d;
}

double wood_utilisation (const WoodSection& s, const WoodForces& f, double Fb)
{
    if (!(std::isfinite(f.axial) && std::isfinite(f.moment_x) && std::isfinite(f.moment_y))) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const double bending = s.round() ? std::hypot(f.moment_x, f.moment_y) / s.modulus_x()
                                     : std::abs(f.moment_x) / s.modulus_x() + std::abs(f.moment_y) / s.modulus_y();
    return (bending + std::abs(f.axial) / s.area()) / Fb;
}

bool wood_thin (const WoodSection& s, double char_depth)
{
    const double x = s.round() ? s.diameter : std::min(s.width, s.depth);
    return (char_depth > 0.0) && (x < wood_min_width(char_depth));
}

double wood_column_load (const WoodSection& s, double E, double length)
{
    // A pi^2 E / (kl/r)^2 on the least radius of gyration: pi^2 E I_min / (kl)^2
    const double I = s.round() ? pi * std::pow(s.diameter, 4) / 64.0
                               : std::max(s.width, s.depth) * std::pow(std::min(s.width, s.depth), 3) / 12.0;
    return pi * pi * E * I / (length * length);
}

MemberCheck check_wood_member (const MemberDesign& d, double length, double E, double depth, double char_depth,
                               const std::vector<WoodForces>& sections)
{
    MemberCheck c;
    c.member = d.member;
    c.role = d.role;
    c.length = length;
    c.yield = d.yield;
    c.E = E;
    const WoodSection first{d.pole_diameter, d.wood_width, d.wood_depth};
    bool through = false;
    const WoodSection left = wood_reduced_section(first, depth, wood_check_floor, through);
    c.through = through;
    c.thin = wood_thin(first, char_depth);
    c.r = left.round() ? 0.25 * left.diameter : std::min(left.width, left.depth) / std::sqrt(12.0);
    c.slenderness = length / c.r;
    c.effective = c.slenderness;
    c.compression_stress = d.yield;
    c.tension_capacity = d.yield * left.area();
    c.compression_capacity = c.tension_capacity;
    for (std::size_t i = 0; i < sections.size(); ++i) {
        const WoodForces& f = sections[i];
        c.tension = std::max(c.tension, f.axial);
        c.compression = std::max(c.compression, -f.axial);
        WoodSection s = left;
        if (first.round() && d.pole_diameter_top > 0.0 && (i == 0 || i + 1 == sections.size())) {
            // a tapered segment's ends, on the diameters there: pole_diameter is the one at its mid-height
            const double at = (i + 1 == sections.size() && sections.size() > 1) ? d.pole_diameter_top : 2.0 * d.pole_diameter - d.pole_diameter_top;
            bool end_through = false;
            s = wood_reduced_section(WoodSection{at, 0.0, 0.0}, depth, wood_check_floor, end_through);
            c.through = c.through || end_through;
        }
        const double u = wood_utilisation(s, f, d.yield);
        // a force that is not finite gives a utilisation that is not: the caller refuses it
        if (!std::isfinite(u)) { c.utilisation = u; return c; }
        c.utilisation = std::max(c.utilisation, u);
    }
    if (d.wood_buckling_length > 0.0 || d.wood_axial_capacity > 0.0) {
        // a brace: a column of the section left, and the load its hardware holds
        if (d.wood_buckling_length > 0.0) {
            c.effective = d.wood_buckling_length / c.r;
            c.compression_capacity = std::min(c.compression_capacity, wood_column_load(left, E, d.wood_buckling_length));
        }
        if (d.wood_axial_capacity > 0.0) {
            c.tension_capacity = std::min(c.tension_capacity, d.wood_axial_capacity);
            c.compression_capacity = std::min(c.compression_capacity, d.wood_axial_capacity);
        }
        c.compression_stress = c.compression_capacity / left.area();
        // the axial force over its capacity, and with it the bending stress over the strength (the brace's ends are
        // rigid, so it bends too): a linear sum, which is never under the stress ratio found above
        for (const WoodForces& f : sections) {
            WoodForces bending = f;
            bending.axial = 0.0;
            const double axial = (f.axial > 0.0) ? f.axial / c.tension_capacity : -f.axial / c.compression_capacity;
            c.utilisation = std::max(c.utilisation, axial + wood_utilisation(left, bending, d.yield));
        }
    }
    return c;
}

} // namespace erf_towers
