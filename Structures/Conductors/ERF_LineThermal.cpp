/**
 * @file ERF_LineThermal.cpp
 * @brief The conductors' temperature under a fire (IEEE Std 738-2023 heat balance) and the sag it adds
 */
#include "ERF_LineThermal.H"
#include "ERF_ConductorLine.H"

#include <ERF_DiagnosticsLog.H>

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Utility.H>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>

using namespace amrex;

namespace erf_conductors {

namespace {

constexpr double pi = 3.14159265358979323846;

/** m_damage_time of a node whose cover has not reached its damage temperature (the log prints it). */
constexpr double not_damaged = -1.0;

bool in_range (double v, double lo, double hi) { return std::isfinite(v) && v >= lo && v <= hi; }

} // namespace

bool LineThermal::selected ()
{
    std::string model = "none";
    ParmParse("conductors").query("thermal_model", model);
    model = amrex::toLower(model);
    if (model != "none" && model != "ieee738") {
        Abort("conductors.thermal_model must be none or ieee738, got '" + model + "'");
    }
    return model == "ieee738";
}

std::string LineThermal::check (const ThermalSettings& s, const std::string& line, const LineThermalProps& p)
{
    const std::string t = "conductors.thermal.";
    if (s.radiative_fraction_given && !(std::isfinite(s.radiative_fraction) && s.radiative_fraction > 0.0 && s.radiative_fraction <= 1.0)) {
        return t + "radiative_fraction must be in (0, 1] (the fraction of the fire's heat release it radiates)";
    }
    if (!in_range(s.source_height, 0.0, 1.0e3)) { return t + "source_height must be in [0, 1000] m (above the ground)"; }
    if (!in_range(s.cutoff_radius, 0.0, 1.0e6)) { return t + "cutoff_radius must be in [0, 1e6] m (needed, > 0, when the run has a fire)"; }
    if (!in_range(s.elevation, -500.0, 9000.0)) { return t + "elevation must be in [-500, 9000] m above sea level"; }
    if (!in_range(s.solar_flux, 0.0, 1500.0)) { return t + "solar_flux must be in [0, 1500] W/m^2"; }
    if (!in_range(s.surroundings_rate, 0.0, 3600.0)) {
        return t + "surroundings_rate must be in [0, 3600] K/h (the fastest the surroundings follow the air temperature; 0 keeps the first step's)";
    }
    if (s.reference_temperature_given && !in_range(s.reference_temperature, -50.0, 300.0)) {
        return t + "reference_temperature must be in [-50, 300] C (the temperature of the spans' input lengths)";
    }
    if (line.empty()) { return std::string(); }
    const std::string k = "conductors." + line + ".";
    if (!(std::isfinite(p.diameter) && p.diameter > 0.0)) { return k + "diameter must be positive (m)"; }
    if (!in_range(p.absorptivity, 0.0, 1.0)) { return k + "absorptivity must be in [0, 1] (needed with conductors.thermal_model = ieee738)"; }
    if (!in_range(p.emissivity, 0.0, 1.0)) { return k + "emissivity must be in [0, 1] (needed with conductors.thermal_model = ieee738)"; }
    if (!(std::isfinite(p.heat_capacity) && p.heat_capacity > 0.0)) {
        return k + "heat_capacity must be positive (J/(m K), the conductor's m c_p per unit length; needed with conductors.thermal_model = ieee738)";
    }
    if (!in_range(p.thermal_expansion, 0.0, 1.0e-4)) {
        return k + "thermal_expansion must be in [0, 1e-4] 1/K (needed with conductors.thermal_model = ieee738)";
    }
    const std::string bad_cover = check_cover(k, p.cover, p.diameter);
    if (!bad_cover.empty()) { return bad_cover; }
    if (!in_range(p.current, 0.0, 1.0e5)) { return k + "current must be in [0, 1e5] A"; }
    const auto& rt = p.resistance_temperatures;
    if (!(in_range(rt[0], -50.0, 500.0) && in_range(rt[1], -50.0, 500.0) && rt[1] > rt[0])) {
        return k + "resistance_temperatures must be two increasing values in [-50, 500] C";
    }
    if (p.max_operating_temperature_given && !in_range(p.max_operating_temperature, 0.0, 300.0)) {
        return k + "max_operating_temperature must be in [0, 300] C (the conductor temperature the span ratings are for)";
    }
    if (p.current > 0.0 || p.max_operating_temperature_given) {
        if (!(std::isfinite(p.resistance[0]) && p.resistance[0] > 0.0 && std::isfinite(p.resistance[1]) && p.resistance[1] > 0.0)) {
            return k + "resistance must be two positive values (ohm/m at the two resistance_temperatures; needed with a current or a max_operating_temperature)";
        }
        // the line through them stays positive over every temperature the solver looks at
        if (!(p.resistance_at(solver_T_floor) > 0.0 && p.resistance_at(solver_T_ceiling) > 0.0)) {
            return k + "resistance: the line through the two values must stay positive from " + std::to_string(static_cast<int>(solver_T_floor)) +
                   " to " + std::to_string(static_cast<int>(solver_T_ceiling)) + " C";
        }
    }
    return std::string();
}

LineThermal::LineThermal (const ThermalSettings& s, const std::vector<std::string>& line_names,
                          const std::vector<LineThermalProps>& props, const std::string& diagnostics_dir,
                          const SolarSource& sun)
    : m_s(s), m_sun(sun), m_names(line_names), m_p(props), m_dir(diagnostics_dir)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_names.size() == m_p.size(), "LineThermal: one set of thermal data per line");
    for (const auto& n : m_names) {
        if (n == "thermal") {
            Abort("conductors.lines: a line may not be named 'thermal' with conductors.thermal_model = ieee738 "
                  "(its keys would be the shared conductors.thermal.* settings)");
        }
    }
    std::string err = check(m_s, std::string(), LineThermalProps{});
    for (std::size_t i = 0; err.empty() && i < m_p.size(); ++i) { err = check(m_s, m_names[i], m_p[i]); }
    if (!err.empty()) { Abort(err); }
}

namespace {

ThermalSettings read_settings ()
{
    ThermalSettings s;
    ParmParse pt("conductors.thermal");
    s.radiative_fraction_given = pt.query("radiative_fraction", s.radiative_fraction) != 0;
    pt.query("source_height", s.source_height);
    pt.query("cutoff_radius", s.cutoff_radius);
    pt.query("elevation", s.elevation);
    pt.query("solar_flux", s.solar_flux);
    pt.query("surroundings_rate", s.surroundings_rate);
    s.reference_temperature_given = pt.query("reference_temperature", s.reference_temperature) != 0;
    return s;
}

std::vector<LineThermalProps> read_props (const std::vector<std::string>& names, const std::vector<double>& diameters)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(names.size() == diameters.size(), "LineThermal: one diameter per line");
    std::vector<LineThermalProps> v(names.size());
    for (std::size_t i = 0; i < names.size(); ++i) {
        ParmParse pl("conductors." + names[i]);
        LineThermalProps& p = v[i];
        p.diameter = diameters[i];
        const std::string k = "conductors." + names[i] + ".";
        const char* required[] = {"absorptivity", "emissivity", "heat_capacity", "thermal_expansion"};
        double* dst[] = {&p.absorptivity, &p.emissivity, &p.heat_capacity, &p.thermal_expansion};
        for (int r = 0; r < 4; ++r) {
            if (pl.query(required[r], *dst[r]) == 0) {
                Abort(k + required[r] + " is needed with conductors.thermal_model = ieee738");
            }
        }
        p.cover = read_cover(k);
        pl.query("current", p.current);
        std::vector<double> rv;
        const bool r_given = pl.queryarr("resistance", rv) != 0;
        if (r_given) {
            if (rv.size() != 2) { Abort(k + "resistance needs two values (ohm/m at the two resistance_temperatures)"); }
            p.resistance = {{rv[0], rv[1]}};
        }
        std::vector<double> tv;
        if (pl.queryarr("resistance_temperatures", tv)) {
            if (tv.size() != 2) { Abort(k + "resistance_temperatures needs two values (C)"); }
            p.resistance_temperatures = {{tv[0], tv[1]}};
        }
        p.max_operating_temperature_given = pl.query("max_operating_temperature", p.max_operating_temperature) != 0;
        if (r_given && !(p.current > 0.0) && !p.max_operating_temperature_given) {
            Print() << "conductors: " << k << "resistance is not used: the line carries no current and has no max_operating_temperature\n";
        }
    }
    return v;
}

} // namespace

LineThermal::LineThermal (const std::vector<std::string>& line_names, const std::vector<double>& diameters,
                          const std::string& diagnostics_dir)
    : LineThermal(read_settings(), line_names, read_props(line_names, diameters), diagnostics_dir,
                  SolarSource::read("conductors.thermal.", read_settings().elevation))
{
    Print() << "conductors: thermal model IEEE 738 on " << m_names.size() << " line(s)"
            << (m_s.radiative_fraction_given ? ", fire radiation fraction " + std::to_string(m_s.radiative_fraction) : std::string())
            << ", sources " << m_s.source_height << " m above the ground"
            << (m_s.cutoff_radius > 0.0 ? ", cutoff " + std::to_string(m_s.cutoff_radius) + " m" : std::string())
            << (m_s.surroundings_rate > 0.0 ? ", surroundings follow the air by at most " + std::to_string(m_s.surroundings_rate) + " K/h"
                                            : std::string(", surroundings at the first step's air temperature"))
            << (m_s.reference_temperature_given ? ", input lengths at " + std::to_string(m_s.reference_temperature) + " C"
                                                : std::string(", input lengths at the first step's steady temperature"))
            << (m_sun.follows_sun() ? "; " + m_sun.describe() : std::string()) << "\n";
}

double LineThermal::span_temperature (std::size_t i, int k) const
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_started, "LineThermal::span_temperature: before the first step");
    return m_span_T.at(i).at(static_cast<std::size_t>(k));
}

void LineThermal::advance (double time, double dt, std::vector<std::unique_ptr<ConductorLine>>& lines,
                           const std::vector<std::vector<Real>>& wind, const std::vector<std::vector<double>>& T_air,
                           const std::vector<FireSource>& sources, double r_min2, const std::array<double,2>& period, bool write_row,
                           const std::vector<std::vector<double>>& sun_index)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(sun_index.empty() || sun_index.size() == lines.size(),
                                     "LineThermal::advance: one set of clear-sky indices per line, or none");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(lines.size() == m_p.size() && wind.size() == lines.size() && T_air.size() == lines.size(),
                                     "LineThermal::advance: one set of data per line");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dt > 0.0 && std::isfinite(dt), "LineThermal::advance: dt must be positive and finite");
    if (!sources.empty() && !m_s.radiative_fraction_given) {
        Abort("conductors.thermal.radiative_fraction is needed when the run has a fire (the fraction of its heat release it radiates)");
    }
    const bool fresh = !m_started;
    if (fresh) {
        m_T.assign(lines.size(), {});
        m_Ts.assign(lines.size(), {});
        m_Tref.assign(lines.size(), {});
        m_Lref.assign(lines.size(), {});
        m_cover.assign(lines.size(), {});
        m_damage_time.assign(lines.size(), {});
    }
    m_E.assign(lines.size(), {});
    m_Es.assign(lines.size(), {});
    m_air.assign(lines.size(), {});
    m_span_T.assign(lines.size(), {});
    if (fresh) {
        const std::string note = first_step_air_note(T_air, m_names, "node");
        if (!note.empty()) { Print() << "conductors: WARNING: " << note << "\n"; }
    }
    // the sun at the end of the step, the time the log's rows carry
    const SunDirection sun = m_sun.follows_sun() ? m_sun.direction(time + dt) : SunDirection{};
    for (std::size_t i = 0; i < lines.size(); ++i) {
        ConductorLine& line = *lines[i];
        const unsigned nn = line.num_nodes();
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(T_air[i].size() == nn && wind[i].size() >= 3 * static_cast<std::size_t>(nn),
                                         "LineThermal::advance: the air temperature and wind need every node");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(sun_index.empty() || sun_index[i].size() == nn,
                                         "LineThermal::advance: the clear-sky indices need every node");
        const std::vector<Real> pos = line.node_positions();
        if (fresh) {
            m_T[i].assign(T_air[i].begin(), T_air[i].end());
            // the surroundings each node radiates to start at the air around it; follow_ambient() moves them later
            m_Ts[i].assign(T_air[i].begin(), T_air[i].end());
            if (m_p[i].cover.on) {
                m_cover[i].assign(nn, CoverState{});
                m_damage_time[i].assign(nn, not_damaged);
            }
        }
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_T[i].size() == nn && m_Ts[i].size() == nn, "LineThermal::advance: the line's nodes changed");
        m_E[i].assign(nn, 0.0);
        m_Es[i].assign(nn, 0.0);
        m_air[i].assign(nn, {{0.0, 0.0, 0.0}});
        m_span_T[i].assign(static_cast<std::size_t>(line.num_spans()), 0.0);
        const LineThermalProps& p = m_p[i];
        for (int k = 0; k < line.num_spans(); ++k) {
            const unsigned n0 = line.span_first_node(k), ns = line.span_num_nodes(k);
            std::vector<double> x(3 * static_cast<std::size_t>(ns));
            for (unsigned m = 0; m < ns; ++m) {
                for (int c = 0; c < 3; ++c) { x[3*m+static_cast<std::size_t>(c)] = static_cast<double>(pos[3*(n0+m)+static_cast<std::size_t>(c)]); }
            }
            const std::vector<double> t = span_tangents(x);
            const std::vector<double> E = sources.empty() ? std::vector<double>(ns, 0.0)
                                        : fire_irradiance(x, t, sources, m_s.radiative_fraction, m_s.cutoff_radius, r_min2, period);
            std::vector<double> Ts(ns), T0(ns);
            for (unsigned m = 0; m < ns; ++m) {
                const unsigned node = n0 + m;
                const double u = static_cast<double>(wind[i][3*node]), v = static_cast<double>(wind[i][3*node+1]),
                             w = static_cast<double>(wind[i][3*node+2]);
                const double V = std::sqrt(u * u + v * v + w * w);
                const double phi = wind_angle({{u, v, w}}, {{t[3*m], t[3*m+1], t[3*m+2]}});
                const double Ta = T_air[i][node];
                if (!std::isfinite(Ta) || !std::isfinite(V)) {
                    Abort("conductors." + m_names[i] + ": the air temperature or the wind is not finite at node " + std::to_string(node));
                }
                const std::string where = "line " + m_names[i] + ", node " + std::to_string(node);
                // the sun's flux normal to the conductor here: solar_flux, or the clear sky's part across the node's axis
                const double Es = m_sun.on_conductor(m_s.solar_flux, sun, {{t[3*m], t[3*m+1], t[3*m+2]}},
                                                     sun_index.empty() ? 1.0 : sun_index[i][node]);
                const ThermalSettings sn = with_solar_flux(m_s, Es);
                if (fresh) {
                    m_T[i][node] = p.cover.on ? cover_steady_temperature(p, sn, Ta, V, phi, 0.0, m_cover[i][node], where)
                                              : steady_temperature(p, sn, Ta, V, phi, 0.0, where);
                    T0[m] = m_T[i][node];
                } else {
                    // the surroundings follow the ambient air, not a plume: at most surroundings_rate
                    m_Ts[i][node] = follow_ambient(m_Ts[i][node], Ta, m_s.surroundings_rate, dt);
                }
                if (p.cover.on) {
                    CoverState& c = m_cover[i][node];
                    m_T[i][node] = cover_step(p, sn, m_T[i][node], c, dt, Ta, m_Ts[i][node], V, phi, E[m], where);
                    if (p.cover.damage_temperature_given && m_damage_time[i][node] == not_damaged && c.facing_surface >= p.cover.damage_temperature) {
                        if (std::all_of(m_damage_time[i].begin() + n0, m_damage_time[i].begin() + n0 + ns, [] (double t0) { return t0 == not_damaged; })) {
                            Print() << "conductors: line " << m_names[i] << ", span " << k << ": the cover reaches its damage temperature, "
                                    << p.cover.damage_temperature << " C, at node " << node << " at t = " << time + dt << " s\n";
                        }
                        m_damage_time[i][node] = time + dt;
                    }
                } else {
                    m_T[i][node] = implicit_step(p, sn, m_T[i][node], dt, Ta, m_Ts[i][node], V, phi, E[m], where);
                }
                m_E[i][node] = E[m];
                m_Es[i][node] = Es;
                m_air[i][node] = {{Ta, V, phi}};
                Ts[m] = m_T[i][node];
            }
            m_span_T[i][static_cast<std::size_t>(k)] = span_mean(Ts);
            if (fresh) {
                // the reference: the temperature of the input lengths, or the span's mean steady temperature without the fire
                m_Tref[i].push_back(m_s.reference_temperature_given ? m_s.reference_temperature : span_mean(T0));
                m_Lref[i].push_back(line.span_unstretched_length(k));
            }
        }
        // the strings' nodes are not heated: they hold the air's temperature
        for (unsigned node = line.span_first_node(line.num_spans()); node < nn; ++node) { m_T[i][node] = T_air[i][node]; }
    }
    m_started = true;
    m_sampled = true;
    set_lengths(lines);
    if (fresh || write_row) {
        write_log(time + dt, lines, fresh && !m_restored);
        if (rates()) { write_rating_log(time + dt, lines, fresh && !m_restored); }
        if (covered()) { write_cover_log(time + dt, lines, fresh && !m_restored); }
    }
}

void LineThermal::set_lengths (std::vector<std::unique_ptr<ConductorLine>>& lines) const
{
    for (std::size_t i = 0; i < lines.size(); ++i) {
        for (int k = 0; k < lines[i]->num_spans(); ++k) {
            const double Tbar = m_span_T[i][static_cast<std::size_t>(k)];
            const double L = m_Lref[i][static_cast<std::size_t>(k)] * (1.0 + m_p[i].thermal_expansion * (Tbar - m_Tref[i][static_cast<std::size_t>(k)]));
            if (!(std::isfinite(L) && L > 0.0)) {
                Abort("conductors." + m_names[i] + ": span " + std::to_string(k) + "'s thermal length is not positive");
            }
            lines[i]->set_span_unstretched_length(k, L);
        }
    }
}

void LineThermal::write_log (double t, const std::vector<std::unique_ptr<ConductorLine>>& lines, bool truncate) const
{
    if (!ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream out;
    // the header after truncating, or when a restart appends to a missing or empty file
    if (erf_actuator::open_log(out, log_file(), truncate)) {
        out << "# time line span T_mean_C T_max_C node_of_max T_air_C wind_m_s wind_angle_deg E_fire_W_m2 E_fire_max_W_m2 strain T_ref_C"
            << (m_sun.follows_sun() ? " E_sun_W_m2\n" : "\n");
    }
    out << std::setprecision(10);
    for (std::size_t i = 0; i < lines.size(); ++i) {
        for (int k = 0; k < lines[i]->num_spans(); ++k) {
            const unsigned n0 = lines[i]->span_first_node(k), ns = lines[i]->span_num_nodes(k);
            double Tmax = -std::numeric_limits<double>::infinity(), Emax = 0.0;
            unsigned at = n0;
            for (unsigned m = n0; m < n0 + ns; ++m) {
                if (m_T[i][m] > Tmax) { Tmax = m_T[i][m]; at = m; }
                Emax = std::max(Emax, m_E[i][m]);
            }
            const double Tbar = m_span_T[i][static_cast<std::size_t>(k)];
            const double strain = m_p[i].thermal_expansion * (Tbar - m_Tref[i][static_cast<std::size_t>(k)]);
            const auto& air = m_air[i][at];
            out << t << " " << m_names[i] << " " << k << " " << Tbar << " " << Tmax << " " << at << " " << air[0] << " " << air[1]
                << " " << air[2] * 180.0 / pi << " " << m_E[i][at] << " " << Emax << " " << strain << " " << m_Tref[i][static_cast<std::size_t>(k)];
            // with the sun following the date: its flux normal to the conductor at the hottest node
            if (m_sun.follows_sun()) { out << " " << m_Es[i][at]; }
            out << "\n";
        }
    }
}

bool LineThermal::rates () const
{
    return std::any_of(m_p.begin(), m_p.end(), [] (const LineThermalProps& p) { return p.max_operating_temperature_given; });
}

bool LineThermal::covered () const
{
    return std::any_of(m_p.begin(), m_p.end(), [] (const LineThermalProps& p) { return p.cover.on; });
}

void LineThermal::write_cover_log (double t, const std::vector<std::unique_ptr<ConductorLine>>& lines, bool truncate) const
{
    if (!ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream out;
    if (erf_actuator::open_log(out, cover_log_file(), truncate)) {
        out << "# time line span T_surface_max_C node_of_max T_surface_mean_round_C T_metal_C E_fire_W_m2 nodes_damaged nodes first_damage_time_s\n";
    }
    out << std::setprecision(10);
    for (std::size_t i = 0; i < lines.size(); ++i) {
        if (!m_p[i].cover.on) { continue; }
        for (int k = 0; k < lines[i]->num_spans(); ++k) {
            const unsigned n0 = lines[i]->span_first_node(k), ns = lines[i]->span_num_nodes(k);
            unsigned at = n0, damaged = 0;
            double first = not_damaged;
            for (unsigned m = n0; m < n0 + ns; ++m) {
                if (m_cover[i][m].facing_surface > m_cover[i][at].facing_surface) { at = m; }
                const double td = m_damage_time[i][m];
                if (td != not_damaged) { ++damaged; first = (first == not_damaged) ? td : std::min(first, td); }
            }
            out << t << " " << m_names[i] << " " << k << " " << m_cover[i][at].facing_surface << " " << at << " " << m_cover[i][at].round_surface
                << " " << m_T[i][at] << " " << m_E[i][at] << " " << damaged << " " << ns << " " << first << "\n";
        }
    }
}

SpanRating LineThermal::span_rating (std::size_t i, int k, bool with_fire, const std::vector<std::unique_ptr<ConductorLine>>& lines) const
{
    const LineThermalProps& p = m_p.at(i);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(p.max_operating_temperature_given, "LineThermal::span_rating: the line has no max_operating_temperature");
    // a restore() alone holds no air, wind or sun yet: a rating needs a step of this run
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_sampled && i < m_air.size() && !m_air[i].empty(), "LineThermal::span_rating: before the first step");
    const unsigned n0 = lines[i]->span_first_node(k), ns = lines[i]->span_num_nodes(k);
    SpanRating r{std::numeric_limits<double>::infinity(), n0};
    for (unsigned m = n0; m < n0 + ns; ++m) {
        const auto& air = m_air[i][m];
        const double I = steady_rating(p, with_solar_flux(m_s, m_Es[i][m]), p.max_operating_temperature, air[0], m_Ts[i][m],
                                       air[1], air[2], with_fire ? m_E[i][m] : 0.0);
        if (I < r.current) { r.current = I; r.node = m; }
    }
    return r;
}

void LineThermal::write_rating_log (double t, const std::vector<std::unique_ptr<ConductorLine>>& lines, bool truncate) const
{
    if (!ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream out;
    if (erf_actuator::open_log(out, rating_log_file(), truncate)) {
        out << "# time line span T_max_C rating_A node T_air_C wind_m_s wind_angle_deg E_fire_W_m2 "
               "rating_no_fire_radiation_A node_no_fire_radiation" << (m_sun.follows_sun() ? " E_sun_W_m2\n" : "\n");
    }
    out << std::setprecision(10);
    for (std::size_t i = 0; i < lines.size(); ++i) {
        if (!m_p[i].max_operating_temperature_given) { continue; }
        for (int k = 0; k < lines[i]->num_spans(); ++k) {
            const SpanRating r = span_rating(i, k, true, lines), r0 = span_rating(i, k, false, lines);
            const auto& air = m_air[i][r.node];
            out << t << " " << m_names[i] << " " << k << " " << m_p[i].max_operating_temperature << " " << r.current << " " << r.node
                << " " << air[0] << " " << air[1] << " " << air[2] * 180.0 / pi << " " << m_E[i][r.node] << " " << r0.current << " "
                << r0.node;
            // with the sun following the date: its flux normal to the conductor at the node that sets the rating
            if (m_sun.follows_sun()) { out << " " << m_Es[i][r.node]; }
            out << "\n";
        }
    }
}

void LineThermal::write_checkpoint (const std::string& dir) const
{
    if (!m_started || !ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream out(dir + "/thermal", std::ios::trunc);
    if (!out) { Abort("cannot write the conductor checkpoint '" + dir + "/thermal'"); }
    out << std::setprecision(std::numeric_limits<double>::max_digits10) << "thermal_lines " << m_T.size() << "\n";
    for (std::size_t i = 0; i < m_T.size(); ++i) {
        out << m_names[i] << " " << m_T[i].size() << " " << m_Tref[i].size() << "\n";
        for (const auto* v : {&m_T[i], &m_Ts[i], &m_span_T[i], &m_Tref[i], &m_Lref[i]}) {
            for (const double x : *v) { out << x << " "; }
            out << "\n";
        }
    }
    // after the lines, where a reader that predates it stops: the solar setting a restart must keep
    out << m_sun.restart_record() << "\n";
    out.close();   // a small file is still in the stream's buffer: a full disk shows only once it is written out
    if (!out) { Abort("cannot write the conductor checkpoint '" + dir + "/thermal'"); }
    if (covered()) { write_cover_checkpoint(dir); }
}

void LineThermal::write_cover_checkpoint (const std::string& dir) const
{
    const std::string file = dir + "/wire_cover";
    std::ofstream out(file, std::ios::trunc);
    if (!out) { Abort("cannot write the conductor checkpoint '" + file + "'"); }
    out << std::setprecision(std::numeric_limits<double>::max_digits10) << "covered_lines " << m_p.size() << "\n";
    for (std::size_t i = 0; i < m_p.size(); ++i) {
        const CoverProps& c = m_p[i].cover;
        out << m_names[i] << " " << (c.on ? c.cells : 0) << " " << (c.on ? c.thickness : 0.0) << " "
            << (c.damage_temperature_given ? c.damage_temperature : 0.0) << "\n";
        if (!c.on) { continue; }
        for (std::size_t m = 0; m < m_cover[i].size(); ++m) {
            const CoverState& v = m_cover[i][m];
            // the strings' nodes have no cover
            out << v.round.size() << " " << v.round_surface << " " << v.facing_surface << " " << m_damage_time[i][m];
            for (const double x : v.round) { out << " " << x; }
            for (const double x : v.facing) { out << " " << x; }
            out << "\n";
        }
    }
    out << "end\n";   // a file cut short is then refused
    out.close();
    if (!out) { Abort("cannot write the conductor checkpoint '" + file + "'"); }
}

void LineThermal::restore_cover (const std::string& dir)
{
    const std::string file = dir + "/wire_cover";
    m_cover.assign(m_p.size(), {});
    m_damage_time.assign(m_p.size(), {});
    const bool held = erf_actuator::file_exists_everywhere(file);
    if (!held && !covered()) { return; }
    const std::string advice = "; a restart keeps the wires of the run being restarted";
    if (!held) { Abort("conductors: cover_thickness is set, but the checkpoint '" + dir + "' holds bare wires only" + advice); }
    Vector<char> chars;
    ParallelDescriptor::ReadAndBcastFile(file, chars);
    std::istringstream in{std::string(chars.dataPtr())};
    auto bad = [&] () { Abort("malformed conductor checkpoint '" + file + "'"); };
    std::string tag;
    std::size_t nl = 0;
    if (!(in >> tag >> nl) || tag != "covered_lines" || nl != m_p.size()) { bad(); }
    for (std::size_t i = 0; i < m_p.size(); ++i) {
        const CoverProps& c = m_p[i].cover;
        std::string name;
        int cells = 0;
        double thickness = 0.0, damage_temperature = 0.0;
        if (!(in >> name >> cells >> thickness >> damage_temperature) || name != m_names[i]) { bad(); }
        if (cells != (c.on ? c.cells : 0) || thickness != (c.on ? c.thickness : 0.0)) {
            std::ostringstream msg;
            msg << std::setprecision(10) << "conductors." << name << ": the checkpoint '" << file << "' holds cover_thickness = " << thickness
                << " m and cover_cells = " << cells << " (0: a bare wire), this run has " << (c.on ? c.thickness : 0.0) << " and "
                << (c.on ? c.cells : 0) << advice;
            Abort(msg.str());
        }
        if (!c.on) { continue; }
        if (damage_temperature != (c.damage_temperature_given ? c.damage_temperature : 0.0)) {
            Print() << "conductors: WARNING conductors." << name << ".cover_damage_temperature differs from the checkpoint's (" << damage_temperature
                    << " C; 0: none); the nodes damaged before the restart stay damaged\n";
        }
        auto get = [&] (double& x) { if (!(in >> x) || !std::isfinite(x)) { bad(); } };
        m_cover[i].assign(m_T[i].size(), CoverState{});
        m_damage_time[i].assign(m_T[i].size(), not_damaged);
        for (std::size_t m = 0; m < m_cover[i].size(); ++m) {
            CoverState& v = m_cover[i][m];
            std::size_t n = 0;
            if (!(in >> n) || (n != 0 && n != static_cast<std::size_t>(cells))) { bad(); }
            get(v.round_surface); get(v.facing_surface); get(m_damage_time[i][m]);
            v.round.resize(n); v.facing.resize(n);
            for (double& x : v.round) { get(x); }
            for (double& x : v.facing) { get(x); }
        }
    }
    if (!(in >> tag) || tag != "end") { bad(); }
}

void LineThermal::restore (const std::string& dir, std::vector<std::unique_ptr<ConductorLine>>& lines)
{
    m_restored = true;
    m_sampled = false;
    if (!erf_actuator::file_exists_everywhere(dir + "/thermal")) {
        Print() << "conductors: the checkpoint '" << dir << "' holds no conductor temperatures; they start at the restart, "
                << "at their steady temperatures without the fire, and the spans' input lengths belong to "
                << (m_s.reference_temperature_given ? "conductors.thermal.reference_temperature\n" : "those temperatures\n");
        return;
    }
    Vector<char> chars;
    ParallelDescriptor::ReadAndBcastFile(dir + "/thermal", chars);
    // ReadAndBcastFile ends the buffer with a NUL
    std::istringstream in{std::string(chars.dataPtr())};
    std::string tag;
    std::size_t nl = 0;
    if (!(in >> tag >> nl) || tag != "thermal_lines") { Abort("malformed conductor checkpoint '" + dir + "/thermal'"); }
    if (nl != lines.size()) {
        Abort("the conductor checkpoint '" + dir + "/thermal' holds " + std::to_string(nl) + " line(s), this run has " +
              std::to_string(lines.size()) + "; conductors.lines must match the run being restarted");
    }
    m_T.assign(nl, {}); m_Ts.assign(nl, {}); m_span_T.assign(nl, {}); m_Tref.assign(nl, {}); m_Lref.assign(nl, {});
    m_E.assign(nl, {}); m_Es.assign(nl, {}); m_air.assign(nl, {});
    for (std::size_t i = 0; i < nl; ++i) {
        std::string name;
        std::size_t nn = 0, nk = 0;
        if (!(in >> name >> nn >> nk)) { Abort("malformed conductor checkpoint '" + dir + "/thermal'"); }
        if (name != m_names[i] || nn != lines[i]->num_nodes() || nk != static_cast<std::size_t>(lines[i]->num_spans())) {
            Abort("the conductor checkpoint '" + dir + "/thermal': line " + name + " does not match line " + m_names[i] +
                  " of this run (its name, nodes or spans)");
        }
        auto read_n = [&] (std::vector<double>& v, std::size_t count) {
            v.resize(count);
            for (auto& x : v) { if (!(in >> x) || !std::isfinite(x)) { Abort("malformed conductor checkpoint '" + dir + "/thermal'"); } }
        };
        read_n(m_T[i], nn);
        read_n(m_Ts[i], nn);
        read_n(m_span_T[i], nk);
        read_n(m_Tref[i], nk);
        read_n(m_Lref[i], nk);
        // the lengths belong to the temperatures they were taken at: a restart may not change them
        for (std::size_t k = 0; m_s.reference_temperature_given && k < nk; ++k) {
            if (m_Tref[i][k] != m_s.reference_temperature) {
                std::ostringstream msg;
                msg << std::setprecision(10) << "conductors.thermal.reference_temperature = " << m_s.reference_temperature
                    << " C, but the checkpoint '" << dir << "/thermal' holds " << m_Tref[i][k] << " C for span " << k + 1 << " of line "
                    << m_names[i] << ": a restart keeps the temperature its spans' input lengths belong to; give the value of the run "
                    << "being restarted, or leave the key out";
                Abort(msg.str());
            }
        }
        m_E[i].assign(nn, 0.0);
        m_Es[i].assign(nn, 0.0);
        m_air[i].assign(nn, {{0.0, 0.0, 0.0}});
    }
    m_sun.check_restart(in, "conductors.thermal.", dir + "/thermal");
    restore_cover(dir);
    m_started = true;
    set_lengths(lines);
    if (!m_s.reference_temperature_given) {
        Print() << "conductors: the spans' input lengths belong to the temperatures the checkpoint holds, not to this restart's first step\n";
    }
}

} // namespace erf_conductors
