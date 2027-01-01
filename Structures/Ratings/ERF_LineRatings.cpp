/**
 * @file ERF_LineRatings.cpp
 * @brief The current each span along a line route may carry in the run's weather (IEEE Std 738-2023), without line motion
 */
#include "ERF_LineRatings.H"
#include "ERF_LogTrim.H"
#include "ERF_WireCover.H"

#include "ERF_ActuatorSampling.H"
#include "ERF_Constants.H"
#include "ERF_DiagnosticsLog.H"
#include "ERF_EOS.H"
#include "ERF_IndexDefines.H"

#include <AMReX.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_Utility.H>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>

using namespace amrex;

namespace erf_ratings {

namespace {

const std::string prefix = "line_ratings.";

bool in_range (double v, double lo, double hi) { return std::isfinite(v) && v >= lo && v <= hi; }

/// A whole field as a finite number, or false.
bool to_number (const std::string& s, double& v)
{
    std::istringstream is(s);
    return (is >> v) && is.peek() == std::istringstream::traits_type::eof() && std::isfinite(v);
}

bool is_name (const std::string& s)
{
    return !s.empty() && std::all_of(s.begin(), s.end(), [] (unsigned char c) { return std::isalnum(c) || c == '_' || c == '-'; });
}

} // namespace

std::vector<RouteLine> parse_route (const std::string& text, const std::string& fname)
{
    std::vector<RouteLine> lines;
    std::set<std::string> seen;
    std::istringstream in(text);
    std::string row;
    int n = 0;
    auto where = [&] () { return prefix + "route_file '" + fname + "', row " + std::to_string(n) + ": "; };
    // the line that ends at the row before this one is whole now
    auto finish = [&] () {
        if (lines.empty()) { return; }
        const RouteLine& l = lines.back();
        const std::string at = prefix + "route_file '" + fname + "': line " + l.name + ": ";
        if (l.supports.size() < 2) { Abort(at + "it has one support; a line needs at least two rows"); }
        const std::string& last = l.supports.back().wire;
        if (last != "-" && last != l.supports[l.supports.size() - 2].wire) {
            Abort(at + "no span starts at its last support, so the wire there must be - or that of the last span, got '" + last + "'");
        }
    };
    while (std::getline(in, row)) {
        ++n;
        row = row.substr(0, row.find('#'));
        // an empty field between two commas must not shift the fields after it
        std::string spaced;
        for (const char c : row) { if (c == ',') { spaced += " , "; } else { spaced += c; } }
        std::istringstream rs(spaced);
        std::vector<std::string> f;
        std::string word;
        bool comma = false;   // the last token was a comma
        bool any = false;
        while (rs >> word) {
            any = true;
            if (word == ",") {
                if (comma || f.empty()) { Abort(where() + "an empty field"); }
                comma = true;
                continue;
            }
            comma = false;
            f.push_back(word);
        }
        if (!any) { continue; }
        if (comma) { Abort(where() + "an empty field"); }
        if (f.size() != 5) {
            Abort(where() + "a support has five fields (line, wire, x, y, height above the ground), got " + std::to_string(f.size()));
        }
        if (!is_name(f[0])) { Abort(where() + "the line's name must be letters, digits, _ and -, got '" + f[0] + "'"); }
        if (!is_name(f[1])) { Abort(where() + "the wire's name must be letters, digits, _ and -, got '" + f[1] + "'"); }
        Support s;
        s.wire = f[1];
        const std::array<double*,3> v{{&s.x, &s.y, &s.height}};
        const std::array<const char*,3> what{{"x", "y", "height"}};
        for (std::size_t c = 0; c < 3; ++c) {
            if (!to_number(f[c + 2], *v[c])) { Abort(where() + what[c] + " must be a finite number (m), got '" + f[c + 2] + "'"); }
        }
        if (!(s.height > 0.0)) { Abort(where() + "the height of the conductor above the ground must be positive (m)"); }
        if (lines.empty() || lines.back().name != f[0]) {
            finish();
            if (!seen.insert(f[0]).second) {
                Abort(where() + "line " + f[0] + " has rows further up; a line's rows must stand together, in order along it");
            }
            lines.push_back(RouteLine{f[0], {}});
        } else {
            const Support& p = lines.back().supports.back();
            if (p.wire == "-") { Abort(where() + "the support before it has no wire (-), which only a line's last support may"); }
            if (!(std::hypot(s.x - p.x, s.y - p.y) > 0.0)) { Abort(where() + "the support is at the same place as the one before it"); }
        }
        lines.back().supports.push_back(s);
    }
    finish();
    if (lines.empty()) { Abort(prefix + "route_file '" + fname + "' holds no supports"); }
    return lines;
}

double parabola_sag (double w, double H, double L) { return w * L * L / (8.0 * H); }

int span_steps (double L, double spacing)
{
    // the tolerance keeps a span of exactly n spacings at n steps
    return std::max(2, static_cast<int>(std::ceil(L / spacing - 1.0e-9)));
}

std::size_t limiting_span (const std::vector<SpanResult>& r, std::size_t first, std::size_t n, bool with_fire)
{
    std::size_t best = first;
    for (std::size_t s = first; s < first + n; ++s) {
        const double a = with_fire ? r[s].rating : r[s].rating_no_fire;
        const double b = with_fire ? r[best].rating : r[best].rating_no_fire;
        if (a < b) { best = s; }
    }
    return best;
}

LineRatings::LineRatings (int max_level)
{
    ParmParse pp("line_ratings");
    std::string route;
    if (!pp.query("route_file", route)) {
        Abort("erf.structures.model = line_ratings needs the lines' supports: name their file in line_ratings.route_file");
    }
    std::string shape = "sag";
    pp.query("span_shape", shape);
    shape = amrex::toLower(shape);
    if (shape != "sag" && shape != "fixed_height") { Abort(prefix + "span_shape must be sag or fixed_height, got '" + shape + "'"); }
    m_fixed_height = (shape == "fixed_height");
    const bool has_height = pp.query("height_above_ground", m_height);
    if (m_fixed_height && !(has_height && in_range(m_height, 0.1, 1.0e3))) {
        Abort(prefix + "height_above_ground must be in [0.1, 1000] m (needed with line_ratings.span_shape = fixed_height)");
    }
    if (!m_fixed_height && has_height) { Abort(prefix + "height_above_ground needs line_ratings.span_shape = fixed_height"); }
    pp.query("point_spacing", m_spacing);
    if (!in_range(m_spacing, 0.1, 1.0e4)) { Abort(prefix + "point_spacing must be in [0.1, 10000] m"); }
    pp.query("output_int", m_output_int);
    if (m_output_int < 1) { Abort(prefix + "output_int must be at least 1 (steps between ratings)"); }
    pp.query("diagnostics_dir", m_dir);
    if (m_dir.empty()) { Abort(prefix + "diagnostics_dir must name a directory"); }
    int anchor = -1;
    pp.query("anchor_level", anchor);
    if (anchor < -1 || anchor > max_level) {
        Abort(prefix + "anchor_level must be -1 (amr.max_level) or a level from 0 to amr.max_level = " + std::to_string(max_level));
    }
    m_anchor = (anchor < 0) ? max_level : anchor;

    m_s.radiative_fraction_given = pp.query("radiative_fraction", m_s.radiative_fraction);
    if (m_s.radiative_fraction_given && !(std::isfinite(m_s.radiative_fraction) && m_s.radiative_fraction > 0.0 && m_s.radiative_fraction <= 1.0)) {
        Abort(prefix + "radiative_fraction must be in (0, 1] (the fraction of the fire's heat release it radiates)");
    }
    pp.query("source_height", m_s.source_height);
    if (!in_range(m_s.source_height, 0.0, 1.0e3)) { Abort(prefix + "source_height must be in [0, 1000] m (above the ground)"); }
    pp.query("cutoff_radius", m_s.cutoff_radius);
    if (!in_range(m_s.cutoff_radius, 0.0, 1.0e6)) { Abort(prefix + "cutoff_radius must be in [0, 1e6] m (needed, > 0, when the run has a fire)"); }
    pp.query("elevation", m_s.elevation);
    if (!in_range(m_s.elevation, -500.0, 9000.0)) { Abort(prefix + "elevation must be in [-500, 9000] m above sea level"); }
    pp.query("solar_flux", m_s.solar_flux);
    if (!in_range(m_s.solar_flux, 0.0, 1500.0)) { Abort(prefix + "solar_flux must be in [0, 1500] W/m^2"); }
    m_sun = erf_conductors::SolarSource::read(prefix, m_s.elevation);
    if (m_sun.follows_sun()) { Print() << "line_ratings: " << m_sun.describe() << "\n"; }

    Vector<char> buffer;
    if (!erf_actuator::file_exists_everywhere(route)) { Abort(prefix + "route_file: cannot open '" + route + "'"); }
    ParallelDescriptor::ReadAndBcastFile(route, buffer);
    m_lines = parse_route(std::string(buffer.dataPtr()), route);

    std::size_t next = 0;
    for (std::size_t i = 0; i < m_lines.size(); ++i) {
        const auto& sup = m_lines[i].supports;
        const std::size_t line_first = next;
        for (std::size_t k = 0; k + 1 < sup.size(); ++k) {
            read_wire(sup[k].wire);
            std::size_t w = 0;
            while (m_wires[w].name != sup[k].wire) { ++w; }
            const double L = std::hypot(sup[k+1].x - sup[k].x, sup[k+1].y - sup[k].y);
            // the points' count must fit an int: the samplers and the reductions take one
            if (static_cast<double>(next) + L / m_spacing > 1.0e8) { Abort(prefix + "point_spacing: more than 1e8 points; set it larger"); }
            const auto steps = static_cast<std::size_t>(span_steps(L, m_spacing));
            m_spans.push_back(Span{i, static_cast<int>(k), w, next, steps, line_first});
            next += steps;   // the span's last point is the next span's first
        }
        ++next;
    }
    Print() << "line_ratings: " << m_lines.size() << " line(s), " << m_spans.size() << " span(s), " << next << " points from '"
            << route << "'\n";
}

void LineRatings::read_wire (const std::string& name)
{
    for (const Wire& w : m_wires) { if (w.name == name) { return; } }
    Wire w;
    w.name = name;
    const std::string k = prefix + name + ".";
    ParmParse pp("line_ratings." + name);
    auto need = [&] (const char* key, double& v) {
        if (!pp.query(key, v)) { Abort(k + key + " is needed: the route file has a span of wire " + name); }
    };
    auto need_two = [&] (const char* key, std::array<double,2>& v) {
        std::vector<double> a;
        if (!pp.queryarr(key, a)) { Abort(k + key + " is needed: the route file has a span of wire " + name); }
        if (a.size() != 2) { Abort(k + key + " takes two values"); }
        v = {{a[0], a[1]}};
    };
    auto& p = w.thermal;
    need("diameter", p.diameter);
    if (!in_range(p.diameter, 1.0e-3, 1.0)) { Abort(k + "diameter must be in [0.001, 1] m"); }
    need("absorptivity", p.absorptivity);
    if (!in_range(p.absorptivity, 0.0, 1.0)) { Abort(k + "absorptivity must be in [0, 1]"); }
    need("emissivity", p.emissivity);
    if (!in_range(p.emissivity, 0.0, 1.0)) { Abort(k + "emissivity must be in [0, 1]"); }
    need("max_operating_temperature", p.max_operating_temperature);
    if (!in_range(p.max_operating_temperature, 0.0, 300.0)) { Abort(k + "max_operating_temperature must be in [0, 300] C"); }
    p.max_operating_temperature_given = true;
    need_two("resistance", p.resistance);
    need_two("resistance_temperatures", p.resistance_temperatures);
    const auto& t = p.resistance_temperatures;
    if (!in_range(t[0], -50.0, 500.0) || !in_range(t[1], -50.0, 500.0) || !(t[1] > t[0])) {
        Abort(k + "resistance_temperatures must be two increasing temperatures in [-50, 500] C");
    }
    if (!in_range(p.resistance[0], 1.0e-9, 1.0) || !in_range(p.resistance[1], 1.0e-9, 1.0) ||
        !(p.resistance_at(p.max_operating_temperature) > 0.0)) {
        Abort(k + "resistance must be two values in [1e-9, 1] ohm/m, on a line that is positive at max_operating_temperature");
    }
    p.cover = erf_conductors::read_cover(k, true);
    const std::string bad_cover = erf_conductors::check_cover(k, p.cover, p.diameter, true);
    if (!bad_cover.empty()) { Abort(bad_cover); }
    if (!m_fixed_height) {
        need("mass_per_length", w.mass_per_length);
        if (!in_range(w.mass_per_length, 1.0e-3, 100.0)) { Abort(k + "mass_per_length must be in [0.001, 100] kg/m"); }
        need("horizontal_tension", w.horizontal_tension);
        if (!in_range(w.horizontal_tension, 1.0, 1.0e6)) { Abort(k + "horizontal_tension must be in [1, 1e6] N"); }
    }
    m_wires.push_back(w);
}

int LineRatings::level (int finest_level) const
{
    if (m_anchor > finest_level) {
        Abort(prefix + "anchor_level: the flow is sampled on level " + std::to_string(m_anchor) + ", which does not exist now "
              "(the finest level is " + std::to_string(finest_level) + "); give a level that exists for the whole run");
    }
    return m_anchor;
}

std::string LineRatings::span_name (const Span& s) const
{
    return "line " + m_lines[s.line].name + ", span " + std::to_string(s.k);
}

void LineRatings::place (const BoxArray& ba, const MultiFab* z_phys_nd, const Geometry& geom)
{
    // the points' places over the ground come first: the terrain is read under them
    const Span& last = m_spans.back();
    m_pos.assign(3 * (last.first + last.steps + 1), Real(0.0));
    for (const Span& s : m_spans) {
        const Support& a = m_lines[s.line].supports[static_cast<std::size_t>(s.k)];
        const Support& b = m_lines[s.line].supports[static_cast<std::size_t>(s.k) + 1];
        for (std::size_t m = 0; m <= s.steps; ++m) {
            const double f = static_cast<double>(m) / static_cast<double>(s.steps);
            // the ends exactly, so that a support on the domain's edge stays there and two spans share their point
            m_pos[3*(s.first+m)]   = static_cast<Real>((m == s.steps) ? b.x : a.x + f * (b.x - a.x));
            m_pos[3*(s.first+m)+1] = static_cast<Real>((m == s.steps) ? b.y : a.y + f * (b.y - a.y));
            for (int d = 0; d < 2; ++d) {
                const Real x = m_pos[3*(s.first+m)+static_cast<std::size_t>(d)];
                if (!geom.isPeriodic(d) && !(x >= geom.ProbLo(d) && x <= geom.ProbHi(d))) {
                    Abort(prefix + "route_file: " + span_name(s) + " leaves the domain: " + (d == 0 ? "x" : "y") + " = " + std::to_string(x) + " m");
                }
            }
        }
    }
    if (z_phys_nd != nullptr && !m_ground.given()) {
        std::string outside;
        if (!erf_actuator::points_covered_by(ba, geom, m_pos, Real(0.0), outside, erf_actuator::CoverZ::Footprint)) {
            Abort(prefix + "anchor_level: the grids of level " + std::to_string(m_anchor) + " do not cover the route's point " + outside +
                  "; refine along the whole route or give a coarser level");
        }
    }
    std::vector<Real> ground;
    m_ground.heights(z_phys_nd, geom, m_pos, ground);
    for (const Span& s : m_spans) {
        const Support& a = m_lines[s.line].supports[static_cast<std::size_t>(s.k)];
        const Support& b = m_lines[s.line].supports[static_cast<std::size_t>(s.k) + 1];
        const Wire& w = m_wires[s.wire];
        const double za = static_cast<double>(ground[s.first]) + a.height;
        const double zb = static_cast<double>(ground[s.first + s.steps]) + b.height;
        const double sag = m_fixed_height ? 0.0 : parabola_sag(w.mass_per_length * static_cast<double>(CONST_GRAV), w.horizontal_tension,
                                                               std::hypot(b.x - a.x, b.y - a.y));
        for (std::size_t m = 0; m <= s.steps; ++m) {
            const double f = static_cast<double>(m) / static_cast<double>(s.steps);
            const double g = static_cast<double>(ground[s.first + m]);
            const double z = m_fixed_height ? g + m_height : za + f * (zb - za) - 4.0 * sag * f * (1.0 - f);
            if (!(z - g > 0.5 * w.thermal.diameter)) {
                Abort(prefix + "route_file: " + span_name(s) + " touches the ground at x = " + std::to_string(m_pos[3*(s.first+m)]) +
                      ", y = " + std::to_string(m_pos[3*(s.first+m)+1]) + " m (its sag there is " + std::to_string(4.0 * sag * f * (1.0 - f)) +
                      " m); check the supports' heights and " + prefix + w.name + ".horizontal_tension");
            }
            if (!(z <= static_cast<double>(geom.ProbHi(2)))) {
                Abort(prefix + "route_file: " + span_name(s) + " rises above the domain's top, z = " + std::to_string(z) + " m");
            }
            m_pos[3*(s.first+m)+2] = static_cast<Real>(z);
        }
    }
}

std::vector<SpanResult> LineRatings::rate (int lev, const MultiFab& U, const MultiFab& V, const MultiFab& W, const MultiFab& cons,
                                           const MultiFab* z_phys_nd, const Geometry& geom, const StructureFire* fire,
                                           double time, const StructureRadiation* radiation) const
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!m_pos.empty(), "LineRatings::rate: before place()");
    // the sampler reads the cells around each point, which must be on the level's grids now (they change in a regrid)
    std::string outside;
    if (!erf_actuator::points_covered_by(U.boxArray(), geom, m_pos, std::max(geom.CellSize(0), geom.CellSize(1)), outside,
                                         (z_phys_nd == nullptr) ? erf_actuator::CoverZ::Reach : erf_actuator::CoverZ::Footprint)) {
        Abort(prefix + "anchor_level: the grids of level " + std::to_string(lev) + " do not cover the route's point " + outside +
              " and the cells around it; refine along the whole route or give a coarser level");
    }
    std::vector<Real> vel, rho, rth;
    erf_actuator::sample_velocity(U, V, W, z_phys_nd, geom, m_pos, vel);
    erf_actuator::sample_cell_scalar(cons, Rho_comp, z_phys_nd, geom, m_pos, rho);
    erf_actuator::sample_cell_scalar(cons, RhoTheta_comp, z_phys_nd, geom, m_pos, rth);
    for (std::size_t p = 0; p < rho.size(); ++p) {
        if (!(rho[p] > Real(0.0)) || !(rth[p] > Real(0.0)) || !std::isfinite(rho[p]) || !std::isfinite(rth[p]) ||
            !std::isfinite(vel[3*p]) || !std::isfinite(vel[3*p+1]) || !std::isfinite(vel[3*p+2])) {
            Abort(prefix + "at (" + std::to_string(m_pos[3*p]) + ", " + std::to_string(m_pos[3*p+1]) + ", " + std::to_string(m_pos[3*p+2]) +
                  ") m the air's density, rho theta or velocity is not finite and positive: the span has no weather to be rated in");
        }
    }
    const erf_conductors::FireOnLines on = erf_conductors::fire_on_lines(fire, m_pos, m_s, m_ground, U.boxArray(), z_phys_nd, geom, lev, prefix);

    // the ranks share the spans out; each span is worked out whole on one rank, so the results do not depend on their number
    constexpr std::size_t nv = 9;
    std::vector<double> all(nv * m_spans.size(), 0.0);
    const erf_conductors::SunDirection sun = m_sun.follows_sun() ? m_sun.direction(time) : erf_conductors::SunDirection{};
    // line_ratings.solar_model = erf_radiation: each point's clear-sky index from ERF's shortwave down (1 otherwise)
    const std::vector<double> sun_index = m_sun.clear_sky_indices(radiation, z_phys_nd, geom, m_pos, time);
    const auto me = static_cast<std::size_t>(ParallelDescriptor::MyProc()), np = static_cast<std::size_t>(ParallelDescriptor::NProcs());
    for (std::size_t i = me; i < m_spans.size(); i += np) {
        const Span& s = m_spans[i];
        const auto& p = m_wires[s.wire].thermal;
        const std::vector<double> nodes(m_pos.begin() + static_cast<std::ptrdiff_t>(3 * s.first),
                                        m_pos.begin() + static_cast<std::ptrdiff_t>(3 * (s.first + s.steps + 1)));
        const std::vector<double> t = erf_conductors::span_tangents(nodes);
        const std::vector<double> E_fire = erf_conductors::fire_irradiance(nodes, t, on.sources, m_s.radiative_fraction, m_s.cutoff_radius,
                                                                           on.r_min2, on.period);
        SpanResult r;
        r.rating = r.rating_no_fire = std::numeric_limits<double>::max();
        for (std::size_t m = 0; m <= s.steps; ++m) {
            const std::size_t q = s.first + m;
            const std::array<double,3> u{{static_cast<double>(vel[3*q]), static_cast<double>(vel[3*q+1]), static_cast<double>(vel[3*q+2])}};
            const double speed = std::sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
            const double phi = erf_conductors::wind_angle(u, {{t[3*m], t[3*m+1], t[3*m+2]}});
            const double T = static_cast<double>(getTgivenRandRTh(rho[q], rth[q])) - 273.15;
            const double E = E_fire[m];
            // the surroundings are at the air's temperature now, as IEEE Std 738-2023 takes them
            // the sun's flux normal to the conductor here: solar_flux, or the clear sky's part across the point's axis
            const double Es = m_sun.on_conductor(m_s.solar_flux, sun, {{t[3*m], t[3*m+1], t[3*m+2]}}, sun_index[q]);
            const erf_conductors::ThermalSettings sn = erf_conductors::with_solar_flux(m_s, Es);
            const double I = erf_conductors::steady_rating(p, sn, p.max_operating_temperature, T, T, speed, phi, E);
            const double I0 = (E > 0.0) ? erf_conductors::steady_rating(p, sn, p.max_operating_temperature, T, T, speed, phi, 0.0) : I;
            const auto point = static_cast<double>(q - s.line_first);
            if (I < r.rating) {
                r.rating = I;
                r.point = point;
                r.T_air = T;
                r.wind = speed;
                r.angle = phi * 180.0 / 3.14159265358979323846;
                r.E_fire = E;
                r.E_sun = Es;
            }
            if (I0 < r.rating_no_fire) { r.rating_no_fire = I0; r.point_no_fire = point; }
        }
        const std::array<double,nv> v{{r.rating, r.point, r.T_air, r.wind, r.angle, r.E_fire, r.rating_no_fire, r.point_no_fire, r.E_sun}};
        std::copy(v.begin(), v.end(), all.begin() + static_cast<std::ptrdiff_t>(nv * i));
    }
    ParallelAllReduce::Sum(all.data(), static_cast<int>(all.size()), ParallelDescriptor::Communicator());
    std::vector<SpanResult> out(m_spans.size());
    for (std::size_t i = 0; i < out.size(); ++i) {
        const double* v = &all[nv * i];
        out[i] = SpanResult{v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8]};
    }
    return out;
}

void LineRatings::advance (int lev, double time, const MultiFab& U, const MultiFab& V, const MultiFab& W, const MultiFab& cons,
                           const MultiFab* z_phys_nd, const Geometry& geom, const StructureFire* fire,
                           const StructureRadiation* radiation)
{
    if (m_step % m_output_int == 0) { write(time, rate(lev, U, V, W, cons, z_phys_nd, geom, fire, time, radiation)); }
    ++m_step;
}

void LineRatings::write (double time, const std::vector<SpanResult>& r)
{
    const bool truncate = m_truncate;
    m_truncate = false;
    if (!ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream out, lim;
    // the columns of the conductor model's conductor_rating.dat
    if (erf_actuator::open_log(out, rating_file(), truncate)) {
        out << "# time line span T_max_C rating_A node T_air_C wind_m_s wind_angle_deg E_fire_W_m2 "
               "rating_no_fire_radiation_A node_no_fire_radiation" << (m_sun.follows_sun() ? " E_sun_W_m2\n" : "\n");
    }
    if (erf_actuator::open_log(lim, limit_file(), truncate)) {
        lim << "# time line rating_A span node x_m y_m z_m rating_no_fire_radiation_A span_no_fire_radiation\n";
    }
    out << std::setprecision(10);
    lim << std::setprecision(10);
    for (std::size_t first = 0; first < m_spans.size();) {
        const std::string& name = m_lines[m_spans[first].line].name;
        const std::size_t n = m_lines[m_spans[first].line].supports.size() - 1;
        for (std::size_t i = first; i < first + n; ++i) {
            out << time << " " << name << " " << m_spans[i].k << " " << m_wires[m_spans[i].wire].thermal.max_operating_temperature << " "
                << r[i].rating << " " << r[i].point << " " << r[i].T_air << " " << r[i].wind << " " << r[i].angle << " " << r[i].E_fire << " "
                << r[i].rating_no_fire << " " << r[i].point_no_fire;
            // with the sun following the date: its flux normal to the conductor at the point that sets the rating
            if (m_sun.follows_sun()) { out << " " << r[i].E_sun; }
            out << "\n";
        }
        const std::size_t a = limiting_span(r, first, n, true), b = limiting_span(r, first, n, false);
        const std::size_t q = m_spans[a].line_first + static_cast<std::size_t>(r[a].point);
        lim << time << " " << name << " " << r[a].rating << " " << m_spans[a].k << " " << r[a].point << " " << m_pos[3*q] << " " << m_pos[3*q+1]
            << " " << m_pos[3*q+2] << " " << r[b].rating_no_fire << " " << m_spans[b].k << "\n";
        first += n;
    }
    // a full disk shows only once the rows are written out
    out.close();
    lim.close();
    if (!out || !lim) { Abort(prefix + "diagnostics_dir: cannot write the ratings in '" + m_dir + "'"); }
}

void LineRatings::write_checkpoint (const std::string& chkfile) const
{
    if (!ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream out(chkfile + "/line_ratings", std::ios::trunc);
    out << "step = " << m_step << "\n" << m_sun.restart_record() << "\n";
    out.close();
    if (!out) { Abort("cannot write the checkpoint file '" + chkfile + "/line_ratings'"); }
}

void LineRatings::restore (const std::string& chkfile, double time)
{
    m_truncate = false;
    int step = 0;
    if (ParallelDescriptor::IOProcessor()) {
        const std::string f = chkfile + "/line_ratings";
        if (FileExists(f)) {
            std::ifstream in(f);
            std::string key, eq;
            if (!(in >> key >> eq >> step) || key != "step" || eq != "=" || step < 0) { Abort("cannot read the checkpoint file '" + f + "'"); }
            m_sun.check_restart(in, prefix, f);
        } else {
            Print() << "line_ratings: '" << chkfile << "' was written without the ratings; they start here\n";
        }
        // a row carries the time its step starts at, so the step from `time` writes its row again
        for (const std::string& log : {rating_file(), limit_file()}) { erf_conductors::trim_log_after(log, time, true); }
    }
    ParallelDescriptor::Bcast(&step, 1, ParallelDescriptor::IOProcessorNumber());
    m_step = step;
}

} // namespace erf_ratings
