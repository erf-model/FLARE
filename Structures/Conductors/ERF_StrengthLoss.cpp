/**
 * @file ERF_StrengthLoss.cpp
 * @brief The strength a conductor's aluminium strands lose by annealing (Morgan 1979; Harvey 1972)
 */
#include "ERF_StrengthLoss.H"
#include "ERF_ConductorLine.H"
#include "ERF_LineThermal.H"

#include <ERF_DiagnosticsLog.H>

#include <AMReX.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_Utility.H>
#include <AMReX_Vector.H>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>

using namespace amrex;

namespace erf_conductors {

namespace {

// Morgan (1979), Table I: the loss of the fully annealed wire W_a [%] and A_3, B_3 [1/C], n_1, K_13 of eqs (20b), (21)
struct MorganConstants { double Wa, A3, B3, n1, K13; };
constexpr MorganConstants morgan_1350{56.0, -8.3, 0.035, 0.285, 9.0};
constexpr MorganConstants morgan_6201{60.0, -14.5, 0.060, 0.79, 18.0};
// Harvey (1972), models 1 and 2: RS = min(100, a T + b) t^(-(c T - e) (0.1 in / d))
struct HarveyConstants { double a, b, c, e; };
constexpr HarveyConstants harvey_1350{-0.24, 134.0, 0.001, 0.095};
constexpr HarveyConstants harvey_6201{-0.52, 176.0, 0.0012, 0.118};
constexpr double harvey_steel_factor = 1.09;       // Harvey's model 4 (ACSR)
constexpr double tenth_inch = 2.54e-3;             // m
constexpr double seconds_per_hour = 3600.0;
// the ends of the sources' data [C]: Harvey's tests, Morgan's Fig. 1
constexpr double harvey_data_T = 175.0, morgan_data_T = 250.0;
// the temperature from which a steel core loses strength [C] (Morgan: unaffected up to 200 C; IEEE Std 1283-2013: about 250 C)
constexpr double steel_T = 200.0;
// k(T) is held at exp(60) per hour and Z at 1e30: the loss is W_a to the last bit long before either
constexpr double morgan_log_rate_max = 60.0, morgan_Z_max = 1.0e30;
// an equivalent time beyond exp(50) h does not change when a step is added to it
constexpr double harvey_log_time_max = 50.0;

const MorganConstants& morgan (StrandAlloy alloy) { return alloy == StrandAlloy::A6201 ? morgan_6201 : morgan_1350; }
const HarveyConstants& harvey (StrandAlloy alloy) { return alloy == StrandAlloy::A6201 ? harvey_6201 : harvey_1350; }

bool in_range (double v, double lo, double hi) { return std::isfinite(v) && v >= lo && v <= hi; }

const char* alloy_name (StrandAlloy alloy) { return alloy == StrandAlloy::A6201 ? "6201" : "1350"; }

} // namespace

const char* strength_loss_name (StrengthLossModel model)
{
    switch (model) {
        case StrengthLossModel::None:   return "none";
        case StrengthLossModel::Morgan: return "morgan";
        case StrengthLossModel::Harvey: return "harvey";
    }
    return "unknown";
}

double StrengthLossProps::reduction_in_area () const
{
    const double ratio = strand_diameter / draw_rod_diameter;
    return 100.0 * (1.0 - ratio * ratio);
}

double morgan_rate (double T, StrandAlloy alloy, double reduction_in_area)
{
    const MorganConstants& c = morgan(alloy);
    const double log_rate = (c.A3 + c.B3 * T + c.K13 * std::log(reduction_in_area / 80.0)) / c.n1;
    return std::exp(std::min(log_rate, morgan_log_rate_max));
}

double morgan_loss (double Z, StrandAlloy alloy)
{
    const MorganConstants& c = morgan(alloy);
    if (!(Z > 0.0)) { return 0.0; }
    return 0.01 * c.Wa * (-std::expm1(-std::pow(Z, c.n1)));
}

double morgan_loss_after (double T, double hours, StrandAlloy alloy, double reduction_in_area)
{
    return morgan_loss(std::min(morgan_rate(T, alloy, reduction_in_area) * hours, morgan_Z_max), alloy);
}

double harvey_no_strength_temperature (StrandAlloy alloy)
{
    const HarveyConstants& c = harvey(alloy);
    return -c.b / c.a;
}

double harvey_remaining (double T, double hours, StrandAlloy alloy, double strand_diameter)
{
    const HarveyConstants& c = harvey(alloy);
    const double n = (c.c * T - c.e) * (tenth_inch / strand_diameter);
    if (!(n > 0.0) || !(hours > 0.0)) { return 1.0; }
    const double m = std::min(1.0, 0.01 * (c.a * T + c.b));
    if (!(m > 0.0)) { return 0.0; }
    return std::min(1.0, m * std::exp(-n * std::log(hours)));
}

double harvey_floor (StrandAlloy alloy) { return 1.0 - 0.01 * morgan(alloy).Wa; }

double harvey_step (double remaining, double T, double hours, StrandAlloy alloy, double strand_diameter)
{
    const HarveyConstants& c = harvey(alloy);
    const double n = (c.c * T - c.e) * (tenth_inch / strand_diameter);
    // below the temperature where his exponent is positive (95 C for 1350, 98 C for 6201) the formula has no loss
    if (!(n > 0.0) || !(hours > 0.0)) { return remaining; }
    // the formula has no lower bound, and no strength at all where a T + b <= 0: the strands keep the fully annealed strength
    const double lowest = std::min(remaining, harvey_floor(alloy));
    const double m = std::min(1.0, 0.01 * (c.a * T + c.b));
    if (!(m > 0.0)) { return lowest; }
    // the time at T that gives the strength so far: ln t = -ln(remaining / m) / n; at most 1 h where remaining >= m
    const double log_time = -std::log(remaining / m) / n;
    if (log_time > harvey_log_time_max) { return remaining; }
    return std::max(lowest, std::min(remaining, m * std::exp(-n * std::log(std::exp(log_time) + hours))));
}

double conductor_remaining (StrengthLossModel model, double aluminium_remaining, double f)
{
    if (model == StrengthLossModel::Harvey) { return std::min(1.0, f * aluminium_remaining + harvey_steel_factor * (1.0 - f)); }
    return f * aluminium_remaining + (1.0 - f);
}

StrengthLossModel StrengthLoss::selected ()
{
    std::string model = "none";
    ParmParse("conductors.thermal").query("strength_loss", model);
    model = amrex::toLower(model);
    if (model != "none" && model != "morgan" && model != "harvey") {
        Abort("conductors.thermal.strength_loss must be none, morgan or harvey, got '" + model + "'");
    }
    return (model == "morgan") ? StrengthLossModel::Morgan : (model == "harvey") ? StrengthLossModel::Harvey : StrengthLossModel::None;
}

std::string StrengthLoss::check (StrengthLossModel model, const std::string& line, const StrengthLossProps& p)
{
    if (!p.on) { return std::string(); }
    const std::string k = "conductors." + line + ".";
    if (!in_range(p.strand_diameter, 1.0e-3, 6.0e-3)) {
        return k + "strand_diameter must be in [0.001, 0.006] m (one aluminium strand's diameter; needed with conductors.thermal.strength_loss)";
    }
    if (!(std::isfinite(p.aluminum_strength_fraction) && p.aluminum_strength_fraction > 0.0 && p.aluminum_strength_fraction <= 1.0)) {
        // (0 is taken where the inputs are read: that line is not followed, and a followed line has a share above 0)
        return k + "aluminum_strength_fraction must be in [0, 1] (the aluminium strands' share of the rated breaking strength, 1 without a "
                   "steel core, 0 for a conductor the model does not follow; needed with conductors.thermal.strength_loss)";
    }
    if (model == StrengthLossModel::Morgan) {
        if (!in_range(p.draw_rod_diameter, 5.0e-3, 2.0e-2)) { return k + "draw_rod_diameter must be in [0.005, 0.02] m (the rod the strands were drawn from)"; }
        if (!in_range(p.reduction_in_area(), 70.0, 99.0)) {
            return k + "strand_diameter and draw_rod_diameter must give a reduction in area, 100 [1 - (strand / rod)^2], in [70, 99] % "
                       "(the range of Morgan's data; a strand above 5.2 mm needs a draw_rod_diameter above the default 9.5 mm)";
        }
    }
    return std::string();
}

namespace {

std::vector<StrengthLossProps> read_props (StrengthLossModel model, const std::vector<std::string>& names, const std::vector<bool>& has_strength)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(names.size() == has_strength.size(), "StrengthLoss: one flag per line");
    std::vector<StrengthLossProps> v(names.size());
    const char* keys[] = {"strand_diameter", "aluminum_strength_fraction", "strand_alloy", "draw_rod_diameter"};
    for (std::size_t i = 0; i < names.size(); ++i) {
        ParmParse pl("conductors." + names[i]);
        const std::string k = "conductors." + names[i] + ".";
        StrengthLossProps& p = v[i];
        p.on = has_strength[i];
        if (!p.on) {
            for (const char* key : keys) {
                if (pl.contains(key)) {
                    Print() << "conductors: WARNING " << k << key << " is not used: the line has no rated_breaking_strength to lower\n";
                }
            }
            continue;
        }
        if (pl.query("aluminum_strength_fraction", p.aluminum_strength_fraction) == 0) {
            Abort(k + "aluminum_strength_fraction is needed with conductors.thermal.strength_loss (the aluminium strands' share of the "
                      "rated breaking strength; 1 for a conductor without a steel core; 0 for a conductor whose strength the model "
                      "does not follow, such as a steel wire or ACSS)");
        }
        if (p.aluminum_strength_fraction == 0.0) {
            // the line keeps its rated strength: none of its other keys is needed or read
            p.on = false;
            p.exempt = true;
            for (const char* key : {"strand_diameter", "strand_alloy", "draw_rod_diameter"}) {
                if (pl.contains(key)) {
                    Print() << "conductors: WARNING " << k << key << " is not used: " << k << "aluminum_strength_fraction = 0, so the "
                            << "line's strength is not followed\n";
                }
            }
            continue;
        }
        if (pl.query("strand_diameter", p.strand_diameter) == 0) {
            Abort(k + "strand_diameter is needed with conductors.thermal.strength_loss (m, one aluminium strand's diameter)");
        }
        std::string alloy = "1350";
        pl.query("strand_alloy", alloy);
        if (alloy != "1350" && alloy != "6201") { Abort(k + "strand_alloy must be 1350 or 6201, got '" + alloy + "'"); }
        p.alloy = (alloy == "6201") ? StrandAlloy::A6201 : StrandAlloy::EC1350;
        if (model == StrengthLossModel::Morgan) {
            if (pl.query("draw_rod_diameter", p.draw_rod_diameter) == 0 && p.strand_diameter > 3.5e-3) {
                Print() << "conductors: " << k << "draw_rod_diameter is not given: the strands of " << 1.0e3 * p.strand_diameter
                        << " mm are taken as drawn from 9.5 mm rod. Morgan (1979) notes that 12.7 mm rod is often used above 3.5 mm, "
                        << "and a strand from the thicker rod loses strength faster\n";
            }
        } else if (pl.contains("draw_rod_diameter")) {
            Print() << "conductors: WARNING " << k << "draw_rod_diameter is not used with conductors.thermal.strength_loss = harvey\n";
        }
    }
    return v;
}

} // namespace

StrengthLoss::StrengthLoss (StrengthLossModel model, const std::vector<std::string>& line_names, const std::vector<StrengthLossProps>& props,
                            const std::string& diagnostics_dir)
    : m_model(model), m_names(line_names), m_p(props), m_dir(diagnostics_dir)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_model != StrengthLossModel::None, "StrengthLoss: created without a model");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_names.size() == m_p.size(), "StrengthLoss: one set of data per line");
    if (std::none_of(m_p.begin(), m_p.end(), [] (const StrengthLossProps& p) { return p.on; })) {
        if (std::any_of(m_p.begin(), m_p.end(), [] (const StrengthLossProps& p) { return p.exempt; })) {
            Abort(std::string("conductors.thermal.strength_loss = ") + strength_loss_name(m_model) + ": every line with a "
                  "rated_breaking_strength has aluminum_strength_fraction = 0, so the model has nothing to follow; give a line its "
                  "aluminium's share, or set conductors.thermal.strength_loss = none");
        }
        Abort(std::string("conductors.thermal.strength_loss = ") + strength_loss_name(m_model) + " needs a line with a "
              "rated_breaking_strength: the strength it lowers");
    }
    std::string err;
    for (std::size_t i = 0; err.empty() && i < m_p.size(); ++i) { err = check(m_model, m_names[i], m_p[i]); }
    if (!err.empty()) { Abort(err); }
}

StrengthLoss::StrengthLoss (StrengthLossModel model, const std::vector<std::string>& line_names, const std::vector<bool>& has_strength,
                            const std::string& diagnostics_dir)
    : StrengthLoss(model, line_names, read_props(model, line_names, has_strength), diagnostics_dir)
{
    Print() << "conductors: strength lost to heating by " << (m_model == StrengthLossModel::Morgan ? "Morgan (1979)" : "Harvey (1972)") << " on";
    for (std::size_t i = 0; i < m_p.size(); ++i) {
        if (!m_p[i].on) { continue; }
        Print() << " " << m_names[i] << " (" << alloy_name(m_p[i].alloy) << " strands of " << 1.0e3 * m_p[i].strand_diameter << " mm, "
                << 100.0 * m_p[i].aluminum_strength_fraction << " % of the rated strength";
        if (m_model == StrengthLossModel::Morgan) { Print() << ", reduction in area " << m_p[i].reduction_in_area() << " %"; }
        Print() << ")";
    }
    if (std::any_of(m_p.begin(), m_p.end(), [] (const StrengthLossProps& p) { return p.exempt; })) {
        Print() << "; not followed (aluminum_strength_fraction = 0, rated strength kept):";
        for (std::size_t i = 0; i < m_p.size(); ++i) {
            if (m_p[i].exempt) { Print() << " " << m_names[i]; }
        }
    }
    Print() << "; each span's capacity is its rated_breaking_strength times the fraction its weakest node has left ("
            << m_dir << "/conductor_strength.dat)\n";
}

void StrengthLoss::start (const std::vector<std::unique_ptr<ConductorLine>>& lines)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(lines.size() == m_p.size(), "StrengthLoss: one line per set of data");
    m_x.assign(lines.size(), {});
    for (std::size_t i = 0; i < lines.size(); ++i) {
        if (m_p[i].on) { m_x[i].assign(lines[i]->num_nodes(), m_model == StrengthLossModel::Harvey ? 1.0 : 0.0); }
    }
    m_started = true;
}

void StrengthLoss::advance (double time, double dt, const std::vector<std::unique_ptr<ConductorLine>>& lines, const LineThermal& thermal,
                            bool write_row)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(thermal.started(), "StrengthLoss::advance: before the conductors' temperatures");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(lines.size() == m_p.size(), "StrengthLoss::advance: one line per set of data");
    std::vector<std::vector<double>> T(lines.size());
    for (std::size_t i = 0; i < lines.size(); ++i) {
        if (!m_p.at(i).on) { continue; }
        T[i].resize(lines[i]->num_nodes());
        for (unsigned m = 0; m < lines[i]->num_nodes(); ++m) { T[i][m] = thermal.temperature(i, m); }
    }
    advance(time, dt, lines, T, write_row);
}

void StrengthLoss::advance (double time, double dt, const std::vector<std::unique_ptr<ConductorLine>>& lines,
                            const std::vector<std::vector<double>>& node_T, bool write_row)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(std::isfinite(dt) && dt >= 0.0, "StrengthLoss::advance: the step is negative or not finite");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(node_T.size() == lines.size() && lines.size() == m_p.size(), "StrengthLoss::advance: one set of temperatures per line");
    const bool fresh = !m_started;
    if (fresh) { start(lines); }
    const double hours = dt / seconds_per_hour;
    const double data_T = (m_model == StrengthLossModel::Harvey) ? harvey_data_T : morgan_data_T;
    for (std::size_t i = 0; i < lines.size(); ++i) {
        if (!m_p[i].on) { continue; }
        const StrengthLossProps& p = m_p[i];
        const double R = p.reduction_in_area();
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(node_T[i].size() == m_x[i].size(), "StrengthLoss::advance: one temperature per node");
        // the spans' nodes (the insulator strings' nodes follow them and are not conductor)
        for (int k = 0; k < lines[i]->num_spans(); ++k) {
            // a span that has let go at an end has failed already: its conductor, on the ground or near the fire, is not followed further
            if (!(lines[i]->span_end_attached(k, 0) && lines[i]->span_end_attached(k, 1))) { continue; }
            const unsigned n0 = lines[i]->span_first_node(k), ns = lines[i]->span_num_nodes(k);
            for (unsigned m = n0; m < n0 + ns; ++m) {
                const double T = node_T[i][m];
                if (!std::isfinite(T)) { Abort("conductors." + m_names[i] + ": the temperature of node " + std::to_string(m) + " is not finite"); }
                if (T > data_T && !m_warned_range) {
                    m_warned_range = true;
                    Print() << "conductors: WARNING node " << m << " of line " << m_names[i] << " is at " << T << " C at time " << time + dt
                            << " s, above the " << data_T << " C that the data of conductors.thermal.strength_loss = " << strength_loss_name(m_model)
                            << " reach: the aluminium's loss is the formula's beyond its data (printed once)\n";
                }
                if (T > steel_T && p.aluminum_strength_fraction < 1.0 && !m_warned_steel) {
                    m_warned_steel = true;
                    Print() << "conductors: WARNING node " << m << " of line " << m_names[i] << " is at " << T << " C at time " << time + dt
                            << " s: a steel core loses strength from about " << steel_T << " C, which conductors.thermal.strength_loss does "
                            << "not follow; the strength left is the aluminium's loss alone (printed once)\n";
                }
                double& x = m_x[i][m];
                if (m_model == StrengthLossModel::Morgan) {
                    x = std::min(x + morgan_rate(T, p.alloy, R) * hours, morgan_Z_max);
                } else {
                    x = harvey_step(x, T, hours, p.alloy, p.strand_diameter);
                    if (x <= harvey_floor(p.alloy) && !m_warned_floor) {
                        m_warned_floor = true;
                        Print() << "conductors: WARNING node " << m << " of line " << m_names[i] << " is at " << T << " C at time " << time + dt
                                << " s: Harvey's formula gives less than the fully annealed strand's strength (" << 100.0 * harvey_floor(p.alloy)
                                << " % of the new strand's, Morgan 1979), which the strands keep; conductors.thermal.strength_loss = morgan "
                                << "covers a conductor this hot (printed once)\n";
                    }
                }
            }
        }
    }
    if (fresh || write_row) { write_log(time + dt, lines, node_T, fresh && !m_restored); }
}

double StrengthLoss::aluminium_remaining (std::size_t i, unsigned m) const
{
    if (!m_started || !m_p.at(i).on) { return 1.0; }
    const double x = m_x[i].at(m);
    return (m_model == StrengthLossModel::Morgan) ? 1.0 - morgan_loss(x, m_p[i].alloy) : x;
}

double StrengthLoss::span_remaining (std::size_t i, int k, const std::vector<std::unique_ptr<ConductorLine>>& lines, unsigned* node) const
{
    const unsigned n0 = lines.at(i)->span_first_node(k), ns = lines[i]->span_num_nodes(k);
    double least = 1.0;
    unsigned at = n0;
    for (unsigned m = n0; m < n0 + ns; ++m) {
        const double r = aluminium_remaining(i, m);
        if (r < least) { least = r; at = m; }
    }
    if (node != nullptr) { *node = at; }
    return m_p.at(i).on ? conductor_remaining(m_model, least, m_p[i].aluminum_strength_fraction) : 1.0;
}

void StrengthLoss::write_log (double t, const std::vector<std::unique_ptr<ConductorLine>>& lines, const std::vector<std::vector<double>>& node_T,
                              bool truncate) const
{
    if (!ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream out;
    // the header after truncating, or when a restart appends to a missing or empty file
    if (erf_actuator::open_log(out, log_file(), truncate)) {
        out << "# time line span strength_fraction aluminium_loss_percent weakest_node T_weakest_node_C\n";
    }
    out << std::setprecision(10);
    for (std::size_t i = 0; i < lines.size(); ++i) {
        if (!m_p[i].on) { continue; }
        for (int k = 0; k < lines[i]->num_spans(); ++k) {
            unsigned at = 0;
            const double left = span_remaining(i, k, lines, &at);
            out << t << " " << m_names[i] << " " << k << " " << left << " " << 100.0 * (1.0 - aluminium_remaining(i, at)) << " " << at << " "
                << node_T[i][at] << "\n";
        }
    }
}

void StrengthLoss::write_checkpoint (const std::string& dir) const
{
    if (!m_started || !ParallelDescriptor::IOProcessor()) { return; }
    const std::string fname = dir + "/strength_loss";
    std::ofstream out(fname, std::ios::trunc);
    if (!out) { Abort("cannot write the conductor checkpoint '" + fname + "'"); }
    out << std::setprecision(std::numeric_limits<double>::max_digits10) << "strength_loss " << strength_loss_name(m_model) << " " << m_x.size() << "\n";
    for (std::size_t i = 0; i < m_x.size(); ++i) {
        out << m_names[i] << " " << m_x[i].size() << " " << alloy_name(m_p[i].alloy) << "\n";
        for (const double x : m_x[i]) { out << x << " "; }
        out << "\n";
    }
    out.close();   // a small file is still in the stream's buffer: a full disk shows only once it is written out
    if (!out) { Abort("cannot write the conductor checkpoint '" + fname + "'"); }
}

void StrengthLoss::restore (const std::string& dir, const std::vector<std::unique_ptr<ConductorLine>>& lines)
{
    m_restored = true;
    const std::string fname = dir + "/strength_loss";
    if (!erf_actuator::file_exists_everywhere(fname)) {
        Print() << "conductors: WARNING the checkpoint '" << dir << "' holds no conductor strength; every span starts the restart at its "
                << "rated_breaking_strength, also a conductor that is already hot\n";
        return;
    }
    Vector<char> chars;
    ParallelDescriptor::ReadAndBcastFile(fname, chars);
    // ReadAndBcastFile ends the buffer with a NUL
    std::istringstream in{std::string(chars.dataPtr())};
    std::string tag, model;
    std::size_t nl = 0;
    if (!(in >> tag >> model >> nl) || tag != "strength_loss") { Abort("malformed conductor checkpoint '" + fname + "'"); }
    if (model != strength_loss_name(m_model)) {
        Abort("conductors.thermal.strength_loss = " + std::string(strength_loss_name(m_model)) + ", but the checkpoint '" + fname +
              "' was written with " + model + ": the two models do not share their state; give the model of the run being restarted");
    }
    if (nl != lines.size()) {
        Abort("the conductor checkpoint '" + fname + "' holds " + std::to_string(nl) + " line(s), this run has " +
              std::to_string(lines.size()) + "; conductors.lines must match the run being restarted");
    }
    start(lines);
    for (std::size_t i = 0; i < nl; ++i) {
        std::string name, alloy;
        std::size_t nn = 0;
        if (!(in >> name >> nn >> alloy)) { Abort("malformed conductor checkpoint '" + fname + "'"); }
        if (name != m_names[i]) {
            Abort("the conductor checkpoint '" + fname + "': line " + name + " does not match line " + m_names[i] + " of this run");
        }
        // before the values are read: a count that is neither 0 (a line that was not followed) nor this run's
        if (nn != 0 && nn != lines[i]->num_nodes()) {
            Abort("the conductor checkpoint '" + fname + "': line " + name + " has " + std::to_string(nn) + " node(s), this run's has " +
                  std::to_string(lines[i]->num_nodes()));
        }
        std::vector<double> x(nn);
        // Morgan's Z is 0 or more; Harvey's fraction left is in (0, 1]
        const bool harvey_state = (m_model == StrengthLossModel::Harvey);
        for (double& v : x) {
            if (!(in >> v) || !std::isfinite(v) || v < 0.0 || (harvey_state && !(v > 0.0 && v <= 1.0))) {
                Abort("malformed conductor checkpoint '" + fname + "'");
            }
        }
        if (nn == 0 && m_p[i].on) {
            // the line got its rated_breaking_strength on the restart: it starts without loss
            Print() << "conductors: the checkpoint holds no strength for line " << name << "; its spans start the restart at their "
                    << "rated_breaking_strength\n";
            continue;
        }
        if (!m_p[i].on) { continue; }   // (its rated_breaking_strength was taken away: nothing to follow)
        if (alloy != alloy_name(m_p[i].alloy)) {
            Abort("conductors." + name + ".strand_alloy = " + alloy_name(m_p[i].alloy) + ", but the checkpoint '" + fname + "' holds " + alloy +
                  " strands: a restart keeps the alloy");
        }
        m_x[i] = x;
    }
}

} // namespace erf_conductors
