/**
 * @file ERF_ConcreteHeat.cpp
 * @brief The heating of prestressed concrete poles by a fire: the wall's temperatures, its spalling and the strength left
 */
#include "ERF_ConcreteHeat.H"

#include "ERF_ConcretePoleFrame.H"
#include "ERF_FrameTower.H"
#include "ERF_LineHeatBalance.H"

#include <ERF_DiagnosticsLog.H>

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>
#include <AMReX_Utility.H>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>

using namespace amrex;
using erf_towers::MemberRole;

namespace erf_conductors {

namespace {

constexpr double stefan_boltzmann = 5.670374419e-8;
constexpr double to_kelvin = 273.15;
constexpr double steel_limit_C = 1200.0;

} // namespace

std::string check (const ConcreteHeatSettings& s, const std::string& what)
{
    const std::string err = s.material.validate();
    if (!err.empty()) { return what + err; }
    if (!(std::isfinite(s.emissivity) && s.emissivity > 0.0 && s.emissivity <= 1.0)) { return what + "concrete_emissivity must be in (0, 1]"; }
    if (!(std::isfinite(s.spall_depth) && s.spall_depth >= 0.0)) { return what + "spall_depth must be finite and >= 0 (m)"; }
    if (s.spall_depth > 0.0 && !(std::isfinite(s.spall_temperature) && s.spall_temperature >= 100.0 && s.spall_temperature <= 1000.0)) {
        return what + "spall_temperature must be in [100, 1000] (C) with spall_depth";
    }
    if (s.cells < 10 || s.cells > 200) { return what + "concrete_cells must be in [10, 200]"; }
    return std::string();
}

double concrete_conductivity (double T)
{
    return 1.9 - 0.00085 * std::min(std::max(T, 0.0), 800.0);
}

double concrete_enthalpy (double T)
{
    // C in MJ/(m^3 K): 0.005 T + 1.7 up to 200 C, 2.7 to 400, 0.013 T - 2.5 to 500, 10.5 - 0.013 T to 600, 2.7 above
    if (T <= 0.0) { return 1.7e6 * T; }
    double H = 0.0;
    auto linear = [&] (double a, double b, double lo, double hi) {
        const double t = std::min(T, hi);
        if (t > lo) { H += 0.5 * a * (t * t - lo * lo) + b * (t - lo); }
    };
    linear(0.005, 1.7, 0.0, 200.0);
    linear(0.0, 2.7, 200.0, 400.0);
    linear(0.013, -2.5, 400.0, 500.0);
    linear(-0.013, 10.5, 500.0, 600.0);
    linear(0.0, 2.7, 600.0, std::numeric_limits<double>::infinity());
    return 1.0e6 * H;
}

double ConcreteWall::strand_temperature () const
{
    if (strand_radius >= edge[kept]) { return surface; }
    double r0 = edge[0], T0 = T[0];
    for (std::size_t i = 0; i < kept; ++i) {
        const double r1 = 0.5 * (edge[i] + edge[i+1]);
        if (strand_radius <= r1) { return T0 + (T[i] - T0) * (strand_radius - r0) / (r1 - r0); }
        r0 = r1; T0 = T[i];
    }
    return T0 + (surface - T0) * (strand_radius - r0) / (edge[kept] - r0);
}

void ConcreteWall::start (double T0)
{
    std::fill(T.begin(), T.end(), T0);
    std::fill(peak.begin(), peak.end(), T0);
    surface = T0;
    strand_peak = T0;
}

ConcreteWall make_wall (const erf_towers::ConcreteSection& s, const ConcreteHeatSettings& h)
{
    ConcreteWall w;
    const double R = 0.5 * s.diameter;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(h.spall_depth < s.wall && h.material.strand_depth < s.wall, "make_wall: the strands and the spalling lie within the wall");
    const int outer = (h.spall_depth > 0.0) ? std::min(h.cells - 1, std::max(1, static_cast<int>(std::lround(h.cells * h.spall_depth / s.wall)))) : 0;
    const int inner = h.cells - outer;
    const double rs = R - h.spall_depth, ri = R - s.wall;
    for (int i = 0; i < inner; ++i) { w.edge.push_back(ri + (rs - ri) * i / inner); }
    for (int i = 0; i < outer; ++i) { w.edge.push_back(rs + h.spall_depth * i / outer); }
    w.edge.push_back(R);
    w.T.assign(static_cast<std::size_t>(h.cells), 20.0);
    w.peak = w.T;
    w.surface = w.strand_peak = 20.0;
    w.kept = w.T.size();
    w.strand_radius = R - h.material.strand_depth;
    return w;
}

std::size_t rings_under_spall (const ConcreteWall& w, double spall_depth)
{
    const double left = w.edge.back() - spall_depth;
    std::size_t kept = w.T.size();
    while (kept > 1 && w.edge[kept] > left * (1.0 + 1.0e-12)) { --kept; }
    return kept;
}

void wall_step (ConcreteWall& w, const ConcreteHeatSettings& h, double convection, double dt, double T_a, double T_s, double E,
                const std::string& where)
{
    const std::size_t n = w.kept;
    const double R = w.edge[n];
    const double ts4 = std::pow(T_s + to_kelvin, 4);
    std::vector<double> mid(n), volume(n), H0(n), a(n), b(n), now(w.T.begin(), w.T.begin() + static_cast<std::ptrdiff_t>(n)), next(n);
    for (std::size_t i = 0; i < n; ++i) {
        mid[i] = 0.5 * (w.edge[i] + w.edge[i+1]);
        volume[i] = 0.5 * (w.edge[i+1] * w.edge[i+1] - w.edge[i] * w.edge[i]);   // per radian
        H0[i] = concrete_enthalpy(w.T[i]);
    }
    double face = w.surface;
    bool settled = false;
    constexpr int most = 200;
    for (int it = 0; it < most && !settled; ++it) {
        double al = 0.0, bl = 0.0, G = 0.0;     // no heat through the inner face
        for (std::size_t i = 0; i < n; ++i) {
            const double d = now[i] - w.T[i];
            const double C = (std::abs(d) > 1.0e-6) ? (concrete_enthalpy(now[i]) - H0[i]) / d
                                                    : (concrete_enthalpy(w.T[i] + 0.5e-3) - concrete_enthalpy(w.T[i] - 0.5e-3)) / 1.0e-3;
            const double m = volume[i] * C / dt;
            const double Go = (i + 1 < n) ? concrete_conductivity(0.5 * (now[i] + now[i+1])) / std::log(mid[i+1] / mid[i])
                                          : concrete_conductivity(0.5 * (now[i] + face)) / std::log(R / mid[i]);
            const double D = m + G * (1.0 - bl) + Go;
            a[i] = (m * w.T[i] + G * al) / D;
            b[i] = Go / D;
            al = a[i]; bl = b[i]; G = Go;
        }
        // the face: G (T - a - b T) = R q(T), increasing and convex in T above absolute zero, so Newton's method settles
        double Tf = face;
        for (int k = 0; k < 100; ++k) {
            const double tk = Tf + to_kelvin;
            const double q = h.emissivity * E + convection * (T_a - Tf) + h.emissivity * stefan_boltzmann * (ts4 - tk * tk * tk * tk);
            const double f = G * (Tf - al - bl * Tf) - R * q;
            const double df = G * (1.0 - bl) + R * (convection + 4.0 * h.emissivity * stefan_boltzmann * tk * tk * tk);
            const double step = f / df;
            Tf = std::max(Tf - step, -to_kelvin + 1.0);
            if (std::abs(step) < 1.0e-10) { break; }
        }
        double change = std::abs(Tf - face), x = Tf;
        for (std::size_t i = n; i-- > 0; ) {
            next[i] = a[i] + b[i] * x;
            x = next[i];
            change = std::max(change, std::abs(next[i] - now[i]));
        }
        // after a while, half steps: the heat capacity's peak at 500 C can make the iteration swing
        const double take = (it < 20) ? 1.0 : 0.5;
        face += take * (Tf - face);
        for (std::size_t i = 0; i < n; ++i) { now[i] += take * (next[i] - now[i]); }
        settled = change < 1.0e-8;
    }
    if (!settled || !std::isfinite(face)) {
        Abort((where.empty() ? std::string("conductors.thermal.towers: a concrete wall") : where) +
              ": the wall's temperatures do not settle in a step of " + std::to_string(dt) + " s; use a shorter step");
    }
    for (std::size_t i = 0; i < n; ++i) { w.T[i] = now[i]; w.peak[i] = std::max(w.peak[i], now[i]); }
    w.surface = face;
    w.strand_peak = std::max(w.strand_peak, w.strand_temperature());
    if (!w.spalled() && h.spall_depth > 0.0 && w.surface >= h.spall_temperature) {
        w.kept = rings_under_spall(w, h.spall_depth);
        w.surface = w.T[w.kept - 1];
        w.strand_peak = std::max(w.strand_peak, w.strand_temperature());
    }
}

erf_towers::ConcreteDamage wall_damage (const ConcreteWall& w)
{
    erf_towers::ConcreteDamage d;
    const double R = w.edge.back();
    for (std::size_t i = w.kept; i-- > 0; ) {
        d.depth.push_back(R - w.edge[i+1]);
        d.factor.push_back(erf_towers::concrete_strength_factor(w.peak[i]));
    }
    d.depth.push_back(R - w.edge[0]);
    d.strand_factor = erf_towers::strand_factor(w.strand_temperature(), w.strand_peak);
    d.strand_hottest = erf_towers::strand_strength_factor(w.strand_peak);
    return d;
}

ConcreteHeat::ConcreteHeat (const std::vector<std::string>& names, const std::vector<ConcreteHeatSettings>& settings,
                            const std::vector<std::vector<erf_towers::MemberDesign>>& designs, const TowerThermalSettings& steel,
                            const std::string& diagnostics_dir)
    : m_names(names), m_s(settings), m_designs(designs), m_steel(steel), m_dir(diagnostics_dir), m_rebuilds(names.size(), 0)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_names.size() == m_s.size() && m_names.size() == m_designs.size(),
                                     "ConcreteHeat: one set of settings and of member designs per pole");
    const std::string serr = check(m_steel);
    if (!serr.empty()) { Abort(serr); }
    std::size_t members = 0;
    for (std::size_t t = 0; t < m_names.size(); ++t) {
        const std::string err = check(m_s[t], "concrete pole " + m_names[t] + ": ");
        if (!err.empty()) { Abort(err); }
        const std::size_t nm = m_designs[t].size();
        m_wall.emplace_back(nm);
        m_arm.emplace_back(nm, 20.0);
        m_Ts.emplace_back(nm, 20.0);
        m_E.emplace_back(nm, 0.0);
        m_cap.emplace_back(nm);
        m_damage.emplace_back(nm);
        for (std::size_t m = 0; m < nm; ++m) {
            const erf_towers::MemberDesign& d = m_designs[t][m];
            if (!is_concrete(t, m)) {
                if (d.role != MemberRole::Pole) { Abort("concrete pole " + m_names[t] + ": member " + std::to_string(d.member) + " is neither concrete nor a steel tube"); }
                continue;
            }
            m_wall[t][m] = make_wall(erf_towers::ConcreteSection{d.pole_diameter, d.pole_wall}, m_s[t]);
            find_capacity(t, m);
            ++members;
        }
    }
    Print() << "conductors: concrete heated (NIST TN 1681's properties) on " << m_names.size() << " concrete pole(s), " << members
            << " shaft member(s)";
    for (std::size_t t = 0; t < m_names.size(); ++t) {
        if (m_s[t].spall_depth > 0.0) {
            Print() << "; " << m_names[t] << " spalls " << m_s[t].spall_depth << " m at " << m_s[t].spall_temperature << " C";
        } else {
            Print() << "; " << m_names[t] << " does not spall (spall_depth = 0)";
        }
    }
    Print() << "\n";
}

bool ConcreteHeat::is_concrete (std::size_t t, std::size_t m) const
{
    return m_designs[t][m].role == MemberRole::Concrete;
}

void ConcreteHeat::find_capacity (std::size_t t, std::size_t m)
{
    erf_towers::ConcreteDamage now = wall_damage(m_wall[t][m]), &last = m_damage[t][m];
    if (!last.depth.empty() && now.depth == last.depth && now.factor == last.factor && now.strand_factor == last.strand_factor &&
        now.strand_hottest == last.strand_hottest) { return; }
    erf_towers::ConcreteSection below, above;
    erf_towers::concrete_ends(m_designs[t][m], below, above);
    m_cap[t][m] = erf_towers::concrete_capacity(m_s[t].material, below, above, now);
    last = std::move(now);
}

void ConcreteHeat::advance (double time, double dt, const std::vector<erf_towers::FrameTower*>& frames,
                            const std::vector<std::vector<double>>& T_air, const std::vector<std::vector<double>>& E, bool write_row)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(frames.size() == m_names.size() && T_air.size() == m_names.size() && E.size() == m_names.size(),
                                     "ConcreteHeat::advance: one set of data per pole");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dt > 0.0 && std::isfinite(dt), "ConcreteHeat::advance: dt must be positive and finite");
    const bool fresh = !m_started;
    // the spalling is looked for at the end of a wall step: short ones keep a long coupling step from delaying it
    const int parts = std::max(1, static_cast<int>(std::ceil(dt / longest_wall_step - 1.0e-6)));
    if (fresh) {
        std::vector<std::vector<int>> ids(m_names.size());
        for (std::size_t t = 0; t < m_names.size(); ++t) { for (const auto& d : m_designs[t]) { ids[t].push_back(d.member); } }
        const std::string note = first_step_air_note(T_air, m_names, "member", ids, "towers");
        if (!note.empty()) { Print() << "conductors.thermal.towers: WARNING: " << note << "\n"; }
    }
    for (std::size_t t = 0; t < m_names.size(); ++t) {
        const std::size_t nm = m_designs[t].size();
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(frames[t] != nullptr && T_air[t].size() == nm && E[t].size() == nm && frames[t]->reduction().size() == nm,
                                         "ConcreteHeat::advance: a concrete pole's frame, an air temperature and an irradiance per member are needed");
        bool spalled = false;
        for (std::size_t m = 0; m < nm; ++m) {
            const std::string where = "conductors.thermal.towers: concrete pole " + m_names[t] + ", member " + std::to_string(m_designs[t][m].member);
            if (!std::isfinite(T_air[t][m]) || !std::isfinite(E[t][m])) { Abort(where + ": the air temperature or the fire's irradiance is not finite"); }
            if (fresh) {
                m_Ts[t][m] = m_arm[t][m] = T_air[t][m];
                if (is_concrete(t, m)) { m_wall[t][m].start(T_air[t][m]); }
            } else {
                m_Ts[t][m] = follow_ambient(m_Ts[t][m], T_air[t][m], m_steel.surroundings_rate, dt);
            }
            if (!is_concrete(t, m)) {
                const erf_towers::MemberDesign& d = m_designs[t][m];
                const MemberSection sec = tube_section(d);
                m_arm[t][m] = member_implicit_step(sec, m_steel, m_arm[t][m], dt, T_air[t][m], m_Ts[t][m], E[t][m], where);
                if (!(m_arm[t][m] < steel_limit_C)) { Abort(where + " reached " + std::to_string(m_arm[t][m]) + " C; EN 1993-1-2's steel keeps no strength at 1200 C"); }
                continue;
            }
            ConcreteWall& w = m_wall[t][m];
            const bool whole = !w.spalled();
            for (int i = 0; i < parts; ++i) { wall_step(w, m_s[t], m_steel.convection, dt / parts, T_air[t][m], m_Ts[t][m], E[t][m], where); }
            spalled = spalled || (whole && w.spalled());
            find_capacity(t, m);
        }
        m_E[t] = E[t];
        if (spalled) {
            std::vector<double> depth(nm, 0.0);
            for (std::size_t m = 0; m < nm; ++m) { if (is_concrete(t, m) && m_wall[t][m].spalled()) { depth[m] = m_s[t].spall_depth; } }
            const std::string err = frames[t]->set_reduction(depth);
            if (!err.empty()) { Abort("conductors.thermal.towers: " + err); }
            ++m_rebuilds[t];
        }
    }
    set_checks(frames);
    m_started = true;
    if (fresh || write_row) { write_logs(time + dt, fresh && !m_restored); }
}

void ConcreteHeat::set_checks (const std::vector<erf_towers::FrameTower*>& frames) const
{
    for (std::size_t t = 0; t < m_names.size(); ++t) {
        frames[t]->set_check_concrete(m_cap[t]);
        std::vector<double> theta = frames[t]->temperature();
        for (std::size_t m = 0; m < theta.size(); ++m) { if (!is_concrete(t, m)) { theta[m] = m_arm[t][m]; } }
        frames[t]->set_check_temperature(theta);
    }
}

std::string ConcreteHeat::mismatch (const std::vector<erf_towers::FrameTower*>& frames) const
{
    for (std::size_t t = 0; t < m_names.size(); ++t) {
        const std::vector<double>& lost = frames[t]->reduction();
        for (std::size_t m = 0; m < m_designs[t].size(); ++m) {
            const bool wall_spalled = is_concrete(t, m) && m_wall[t][m].spalled();
            const bool frame_spalled = m < lost.size() && lost[m] > 0.0;
            if (wall_spalled != frame_spalled) {
                return "member " + std::to_string(m_designs[t][m].member) + " of concrete pole " + m_names[t] + " has spalled in its " +
                       (wall_spalled ? "wall but not in its frame" : "frame but not in its wall");
            }
        }
    }
    return "";
}

std::vector<std::string> ConcreteHeat::log_files () const
{
    std::vector<std::string> f{m_dir + "/concrete_heat.dat"};
    for (const auto& n : m_names) { f.push_back(m_dir + "/tower_" + n + "_member_concrete.dat"); }
    return f;
}

void ConcreteHeat::write_logs (double t, bool truncate) const
{
    if (!ParallelDescriptor::IOProcessor()) { return; }
    const std::vector<std::string> files = log_files();
    std::ofstream out;
    if (erf_actuator::open_log(out, files[0], truncate)) {
        out << "# time tower T_face_max_C T_strand_peak_max_C member_of_max E_fire_max_W_m2 spalled_members moment_left_min T_arm_max_C rebuilds\n";
    }
    out << std::setprecision(10);
    for (std::size_t p = 0; p < m_names.size(); ++p) {
        double face = -std::numeric_limits<double>::infinity(), strand = face, arm = face, Emax = 0.0, left = 1.0;
        int at = 0, gone = 0;
        std::ofstream mo;
        if (erf_actuator::open_log(mo, files[p + 1], truncate)) {
            mo << "# time, then per shaft member the strands' peak temperature (C) and the fraction of the ultimate moment it has now; members";
            for (std::size_t m = 0; m < m_designs[p].size(); ++m) { if (is_concrete(p, m)) { mo << " " << m_designs[p][m].member; } }
            mo << "\n";
        }
        mo << std::setprecision(10) << t;
        for (std::size_t m = 0; m < m_designs[p].size(); ++m) {
            Emax = std::max(Emax, m_E[p][m]);
            if (!is_concrete(p, m)) { arm = std::max(arm, m_arm[p][m]); continue; }
            const ConcreteWall& w = m_wall[p][m];
            const erf_towers::MemberDesign& d = m_designs[p][m];
            face = std::max(face, w.surface);
            if (w.strand_peak > strand) { strand = w.strand_peak; at = d.member; }
            gone += w.spalled() ? 1 : 0;
            const double f = std::min(m_cap[p][m].moment / d.concrete_moment, m_cap[p][m].moment_top / d.concrete_moment_top);
            left = std::min(left, f);
            mo << " " << w.strand_peak << " " << f;
        }
        mo << "\n";
        out << t << " " << m_names[p] << " " << face << " " << strand << " " << at << " " << Emax << " " << gone << " " << left << " "
            << arm << " " << m_rebuilds[p] << "\n";
    }
}

void ConcreteHeat::write_checkpoint (const std::string& dir) const
{
    if (!m_started || !ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream out(dir + "/concrete_heat", std::ios::trunc);
    if (!out) { Abort("cannot write the conductor checkpoint '" + dir + "/concrete_heat'"); }
    out << std::setprecision(std::numeric_limits<double>::max_digits10) << "concrete_heat " << m_names.size() << "\n";
    for (std::size_t t = 0; t < m_names.size(); ++t) {
        out << m_names[t] << " " << m_designs[t].size() << " " << m_s[t].cells << " " << m_s[t].spall_depth << " " << m_s[t].material.strand_depth << " "
            << m_rebuilds[t] << "\n";
        for (std::size_t m = 0; m < m_designs[t].size(); ++m) {
            out << m_Ts[t][m] << " " << m_arm[t][m];
            if (is_concrete(t, m)) {
                const ConcreteWall& w = m_wall[t][m];
                out << " " << w.kept << " " << w.surface << " " << w.strand_peak;
                for (const double x : w.T) { out << " " << x; }
                for (const double x : w.peak) { out << " " << x; }
            }
            out << "\n";
        }
    }
    out << "end\n";
    out.close();
    if (!out) { Abort("cannot write the conductor checkpoint '" + dir + "/concrete_heat'"); }
}

void ConcreteHeat::restore (const std::string& dir)
{
    m_restored = true;
    if (!erf_actuator::file_exists_everywhere(dir + "/concrete_heat")) {
        Print() << "conductors: the checkpoint '" << dir << "' holds no concrete temperatures; they start at the restart, at the air's\n";
        return;
    }
    Vector<char> chars;
    ParallelDescriptor::ReadAndBcastFile(dir + "/concrete_heat", chars);
    std::istringstream in{std::string(chars.dataPtr())};
    const std::string file = "the conductor checkpoint '" + dir + "/concrete_heat'";
    std::string tag;
    std::size_t nt = 0;
    if (!(in >> tag >> nt) || tag != "concrete_heat") { Abort("malformed " + file); }
    if (nt != m_names.size()) {
        Abort(file + " holds " + std::to_string(nt) + " concrete pole(s), this run has " + std::to_string(m_names.size()) +
              "; the towers must match the run being restarted");
    }
    for (std::size_t t = 0; t < nt; ++t) {
        std::string name;
        std::size_t nm = 0;
        int cells = 0;
        double spall = 0.0, strands = 0.0;
        if (!(in >> name >> nm >> cells >> spall >> strands >> m_rebuilds[t]) || m_rebuilds[t] < 0) { Abort("malformed " + file); }
        if (name != m_names[t] || nm != m_designs[t].size()) {
            Abort(file + ": concrete pole " + name + " does not match concrete pole " + m_names[t] + " of this run (its name or members)");
        }
        const auto other = [] (double a, double b) { return std::abs(a - b) > 1.0e-6 * (a + b); };
        if (cells != m_s[t].cells || other(spall, m_s[t].spall_depth) || other(strands, m_s[t].material.strand_depth)) {
            Abort(file + ": concrete pole " + name + " has concrete_cells = " + std::to_string(cells) + ", spall_depth = " + std::to_string(spall) +
                  " and strand_depth = " + std::to_string(strands) + " there, and " + std::to_string(m_s[t].cells) + ", " +
                  std::to_string(m_s[t].spall_depth) + " and " + std::to_string(m_s[t].material.strand_depth) + " in the inputs; a restart keeps them");
        }
        for (std::size_t m = 0; m < nm; ++m) {
            if (!(in >> m_Ts[t][m] >> m_arm[t][m]) || !std::isfinite(m_Ts[t][m]) || !std::isfinite(m_arm[t][m])) { Abort("malformed " + file); }
            if (!is_concrete(t, m)) { continue; }
            ConcreteWall& w = m_wall[t][m];
            if (!(in >> w.kept >> w.surface >> w.strand_peak) || !std::isfinite(w.surface) || !std::isfinite(w.strand_peak)) { Abort("malformed " + file); }
            if (w.kept != w.T.size() && w.kept != rings_under_spall(w, m_s[t].spall_depth)) {
                Abort(file + ": member " + std::to_string(m_designs[t][m].member) + " of concrete pole " + name + " has " + std::to_string(w.kept) +
                      " of " + std::to_string(w.T.size()) + " rings left, which is neither the whole wall nor the wall under spall_depth");
            }
            for (auto* v : {&w.T, &w.peak}) { for (double& x : *v) { if (!(in >> x) || !std::isfinite(x)) { Abort("malformed " + file); } } }
            find_capacity(t, m);
        }
    }
    if (!(in >> tag) || tag != "end") { Abort("malformed " + file + " (it is cut short)"); }
    m_started = true;
}

} // namespace erf_conductors
