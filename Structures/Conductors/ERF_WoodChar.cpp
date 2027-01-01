/**
 * @file ERF_WoodChar.cpp
 * @brief The charring of the wood poles' members under a fire and the sections it leaves
 */
#include "ERF_WoodChar.H"

#include "ERF_FrameInputs.H"
#include "ERF_FrameTower.H"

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

namespace erf_conductors {

std::string check (const WoodCharSettings& s, const std::string& what)
{
    // 3 mm/min, 0.05 m and 7200 s: the ranges of conductors.<type>.char_rate, zero_strength_layer and zero_strength_time
    if (!(std::isfinite(s.rate) && s.rate > 0.0 && s.rate <= 3.0e-3 / 60.0 * (1.0 + 1.0e-12))) {
        return what + "char_rate must be in (0, 3] (mm/min)";
    }
    if (!(std::isfinite(s.onset_flux) && s.onset_flux >= 1000.0 && s.onset_flux <= 2.0e5)) {
        return what + "char_onset_flux must be given, in [1000, 200000] (W/m^2), with conductors.thermal.towers = true: the fire "
                      "irradiance from which the wood chars";
    }
    if (!(std::isfinite(s.layer) && s.layer >= 0.0 && s.layer <= 0.05 * (1.0 + 1.0e-6))) { return what + "zero_strength_layer must be in [0, 0.05] (m)"; }
    if (!(std::isfinite(s.build_time) && s.build_time >= 0.0 && s.build_time <= 7200.0)) {
        return what + "zero_strength_time must be in [0, 7200] (s)";
    }
    return std::string();
}

void char_step (const WoodCharSettings& s, double E, double dt, double& depth, double& exposed)
{
    if (E >= s.onset_flux) {
        depth += s.rate * dt;
        exposed += dt;
    }
}

double wood_stiffness_change (const erf_towers::WoodSection& s, double frame, double now, double floor)
{
    // the fourth power of each dimension left: a round member's bending stiffness, and a bound on a rectangle's
    double change = 0.0;
    for (const double x : {s.round() ? s.diameter : s.width, s.round() ? s.diameter : s.depth}) {
        const double a = std::max(x - 2.0 * frame, floor * x), b = std::max(x - 2.0 * now, floor * x);
        change = std::max(change, std::abs(1.0 - std::pow(b / a, 4)));
    }
    return change;
}

WoodChar::WoodChar (const std::vector<std::string>& names, const std::vector<WoodCharSettings>& settings,
                    const std::vector<std::vector<erf_towers::MemberDesign>>& designs, double tolerance, const std::string& diagnostics_dir)
    : m_names(names), m_s(settings), m_designs(designs), m_tol(tolerance), m_dir(diagnostics_dir), m_rebuilds(names.size(), 0)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_names.size() == m_s.size() && m_names.size() == m_designs.size(),
                                     "WoodChar: one set of settings and of member designs per pole");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(std::isfinite(m_tol) && m_tol > 0.0, "WoodChar: the rebuild tolerance must be positive");
    std::size_t members = 0;
    for (std::size_t t = 0; t < m_names.size(); ++t) {
        const std::string err = check(m_s[t], "wood pole " + m_names[t] + ": ");
        if (!err.empty()) { Abort(err); }
        for (const auto& d : m_designs[t]) {
            // an H-frame's bolts stand among its wood members: they do not char
            if (d.role != erf_towers::MemberRole::Wood && d.role != erf_towers::MemberRole::Bolt) {
                Abort("wood pole " + m_names[t] + ": member " + std::to_string(d.member) + " is not wood");
            }
        }
        members += static_cast<std::size_t>(std::count_if(m_designs[t].begin(), m_designs[t].end(), [] (const erf_towers::MemberDesign& d) {
            return d.role == erf_towers::MemberRole::Wood; }));
        m_depth.emplace_back(m_designs[t].size(), 0.0);
        m_exposed.emplace_back(m_designs[t].size(), 0.0);
        m_E.emplace_back(m_designs[t].size(), 0.0);
    }
    Print() << "conductors: wood charring (reduced cross-section method) on " << m_names.size() << " wood structure(s), " << members
            << " member(s); frames rebuilt when a member's bending stiffness moves by " << m_tol << "\n";
}

bool WoodChar::is_wood (std::size_t t, std::size_t m) const
{
    return m_designs[t][m].role == erf_towers::MemberRole::Wood;
}

erf_towers::WoodSection WoodChar::section (std::size_t t, std::size_t m) const
{
    const erf_towers::MemberDesign& d = m_designs[t][m];
    return erf_towers::WoodSection{d.pole_diameter, d.wood_width, d.wood_depth};
}

erf_towers::MemberChar WoodChar::charred (std::size_t t, std::size_t m) const
{
    erf_towers::MemberChar c;
    c.char_depth = m_depth[t][m];
    c.depth = erf_towers::wood_effective_depth(section(t, m).round(), m_depth[t][m], m_exposed[t][m], m_s[t].layer, m_s[t].build_time);
    return c;
}

std::vector<erf_towers::MemberChar> WoodChar::charred (std::size_t t) const
{
    std::vector<erf_towers::MemberChar> c(m_depth[t].size());
    for (std::size_t m = 0; m < c.size(); ++m) { c[m] = charred(t, m); }
    return c;
}

void WoodChar::advance (double time, double dt, const std::vector<erf_towers::FrameTower*>& frames,
                        const std::vector<std::vector<double>>& E, bool write_row)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(frames.size() == m_names.size() && E.size() == m_names.size(), "WoodChar::advance: one set of data per pole");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dt > 0.0 && std::isfinite(dt), "WoodChar::advance: dt must be positive and finite");
    const bool fresh = !m_started;
    for (std::size_t t = 0; t < m_names.size(); ++t) {
        const std::size_t nm = m_designs[t].size();
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(frames[t] != nullptr && E[t].size() == nm && frames[t]->reduction().size() == nm,
                                         "WoodChar::advance: a frame of wood members and an irradiance per member are needed");
        for (std::size_t m = 0; m < nm; ++m) {
            if (!std::isfinite(E[t][m])) {
                Abort("conductors.thermal.towers: wood pole " + m_names[t] + ", member " + std::to_string(m_designs[t][m].member) +
                      ": the fire's irradiance is not finite");
            }
            if (!is_wood(t, m)) { continue; }
            char_step(m_s[t], E[t][m], dt, m_depth[t][m], m_exposed[t][m]);
        }
        m_E[t] = E[t];
        // the members' checks on what is left of them, every step
        const std::vector<erf_towers::MemberChar> c = charred(t);
        frames[t]->set_check_char(c);
        // the frame on its reduced sections once a member's stiffness has moved past the tolerance
        const auto& built = frames[t]->reduction();
        bool moved = false;
        for (std::size_t m = 0; m < nm && !moved; ++m) {
            if (!is_wood(t, m)) { continue; }
            moved = wood_stiffness_change(section(t, m), built[m], c[m].depth, erf_towers::FrameTower::reduction_floor) > m_tol;
        }
        if (moved) {
            std::vector<double> depth(nm);
            for (std::size_t m = 0; m < nm; ++m) { depth[m] = c[m].depth; }
            const std::string err = frames[t]->set_reduction(depth);
            if (!err.empty()) { Abort("conductors.thermal.towers: " + err); }
            ++m_rebuilds[t];
        }
    }
    m_started = true;
    if (fresh || write_row) { write_logs(time + dt, frames, fresh && !m_restored); }
}

std::vector<std::string> WoodChar::log_files () const
{
    std::vector<std::string> f{m_dir + "/wood_char.dat"};
    for (const auto& n : m_names) { f.push_back(m_dir + "/tower_" + n + "_member_char.dat"); }
    return f;
}

void WoodChar::write_logs (double t, const std::vector<erf_towers::FrameTower*>& frames, bool truncate) const
{
    amrex::ignore_unused(frames);
    if (!ParallelDescriptor::IOProcessor()) { return; }
    const std::vector<std::string> files = log_files();
    std::ofstream out;
    if (erf_actuator::open_log(out, files[0], truncate)) {
        out << "# time tower char_max_m member_of_max exposed_max_s E_fire_max_W_m2 section_left_min rebuilds charred_through thin\n";
    }
    out << std::setprecision(10);
    for (std::size_t tw = 0; tw < m_names.size(); ++tw) {
        double dmax = 0.0, xmax = 0.0, Emax = 0.0, left = 1.0;
        std::size_t at = 0;
        int through = 0, thin = 0;
        for (std::size_t m = 0; m < m_depth[tw].size(); ++m) {
            if (!is_wood(tw, m)) { continue; }
            if (m_depth[tw][m] > dmax) { dmax = m_depth[tw][m]; at = m; }
            xmax = std::max(xmax, m_exposed[tw][m]);
            Emax = std::max(Emax, m_E[tw][m]);
            const erf_towers::WoodSection s = section(tw, m);
            bool gone = false;
            const erf_towers::WoodSection r = erf_towers::wood_reduced_section(s, charred(tw, m).depth, erf_towers::wood_check_floor, gone);
            left = std::min(left, s.round() ? r.diameter / s.diameter : std::min(r.width / s.width, r.depth / s.depth));
            // a tapered segment is through where its upper end is (check_wood_member())
            const double top = m_designs[tw][m].pole_diameter_top;
            if (s.round() && top > 0.0) {
                bool end_gone = false;
                erf_towers::wood_reduced_section(erf_towers::WoodSection{top, 0.0, 0.0}, charred(tw, m).depth, erf_towers::wood_check_floor, end_gone);
                gone = gone || end_gone;
            }
            through += gone ? 1 : 0;
            thin += erf_towers::wood_thin(s, charred(tw, m).char_depth) ? 1 : 0;
        }
        out << t << " " << m_names[tw] << " " << dmax << " " << m_designs[tw][at].member << " " << xmax << " " << Emax << " " << left
            << " " << m_rebuilds[tw] << " " << through << " " << thin << "\n";
    }
    for (std::size_t tw = 0; tw < m_names.size(); ++tw) {
        std::ofstream mo;
        if (erf_actuator::open_log(mo, files[tw + 1], truncate)) {
            mo << "# time, then the char depth (m) of members";
            for (const auto& d : m_designs[tw]) { mo << " " << d.member; }
            mo << "\n";
        }
        mo << std::setprecision(10) << t;
        for (const double x : m_depth[tw]) { mo << " " << x; }
        mo << "\n";
    }
}

void WoodChar::write_checkpoint (const std::string& dir) const
{
    if (!m_started || !ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream out(dir + "/wood_char", std::ios::trunc);
    if (!out) { Abort("cannot write the conductor checkpoint '" + dir + "/wood_char'"); }
    out << std::setprecision(std::numeric_limits<double>::max_digits10) << "wood_char " << m_depth.size() << "\n";
    for (std::size_t t = 0; t < m_depth.size(); ++t) {
        out << m_names[t] << " " << m_depth[t].size() << " " << m_rebuilds[t] << "\n";
        for (const auto* v : {&m_depth[t], &m_exposed[t]}) {
            for (const double x : *v) { out << x << " "; }
            out << "\n";
        }
    }
    out.close();
    if (!out) { Abort("cannot write the conductor checkpoint '" + dir + "/wood_char'"); }
}

void WoodChar::restore (const std::string& dir)
{
    m_restored = true;
    if (!erf_actuator::file_exists_everywhere(dir + "/wood_char")) {
        Print() << "conductors: the checkpoint '" << dir << "' holds no wood char depths; they start at the restart, at zero\n";
        return;
    }
    Vector<char> chars;
    ParallelDescriptor::ReadAndBcastFile(dir + "/wood_char", chars);
    std::istringstream in{std::string(chars.dataPtr())};
    const std::string file = "the conductor checkpoint '" + dir + "/wood_char'";
    std::string tag;
    std::size_t nt = 0;
    if (!(in >> tag >> nt) || tag != "wood_char") { Abort("malformed " + file); }
    if (nt != m_names.size()) {
        Abort(file + " holds " + std::to_string(nt) + " wood pole(s), this run has " + std::to_string(m_names.size()) +
              "; the towers must match the run being restarted");
    }
    for (std::size_t t = 0; t < nt; ++t) {
        std::string name;
        std::size_t nm = 0;
        long nb = 0;
        if (!(in >> name >> nm >> nb) || nb < 0) { Abort("malformed " + file); }
        if (name != m_names[t] || nm != m_designs[t].size()) {
            Abort(file + ": wood pole " + name + " does not match wood pole " + m_names[t] + " of this run (its name or members)");
        }
        for (auto* v : {&m_depth[t], &m_exposed[t]}) {
            v->resize(nm);
            for (auto& x : *v) { if (!(in >> x) || !std::isfinite(x) || x < 0.0) { Abort("malformed " + file); } }
        }
        m_E[t].assign(nm, 0.0);
        m_rebuilds[t] = nb;
    }
    m_started = true;
}

} // namespace erf_conductors
