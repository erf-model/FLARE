/**
 * @file ERF_LineHeatBalance.cpp
 * @brief The IEEE Std 738-2023 heat balance of a conductor
 */
#include "ERF_LineHeatBalance.H"
#include "ERF_WireCover.H"

#include <AMReX.H>
#include <AMReX_BLassert.H>

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>

using namespace amrex;

namespace erf_conductors {

namespace {

double sign_of (double x) { return (x > 0.0) ? 1.0 : ((x < 0.0) ? -1.0 : 0.0); }

/**
 * The root of the increasing function g on [lo, hi] (g(lo) <= 0 <= g(hi)): bisection until the bracket is
 * 1e-12 of the temperature (at most 200 halvings; about 60 from a bracket of 1000 K).
 */
template <class G>
double bracketed_root (const G& g, double lo, double hi)
{
    for (int it = 0; it < 200; ++it) {
        const double m = 0.5 * (lo + hi);
        if (hi - lo <= 1.0e-12 * std::max(1.0, std::abs(m))) { return m; }
        const double gm = g(m);
        if (gm == 0.0) { return m; }
        if (gm < 0.0) { lo = m; } else { hi = m; }
    }
    return 0.5 * (lo + hi);
}

/**
 * The root of g (increasing in practice) near T0: bracket it by doubling steps away from T0, then solve.
 * what names the solve in the abort when no root lies in [solver_T_floor, solver_T_ceiling].
 */
template <class G>
double solve_temperature (const G& g, double T0, const std::string& what)
{
    const double g0 = g(T0);
    if (g0 == 0.0) { return T0; }
    double step = 1.0;
    if (g0 < 0.0) {
        double lo = T0;
        while (true) {
            const double hi = std::min(T0 + step, solver_T_ceiling);
            const double ghi = g(hi);
            if (!std::isfinite(ghi)) { Abort(what + ": the heat balance is not finite at " + std::to_string(hi) + " C"); }
            if (ghi >= 0.0) { return bracketed_root(g, lo, hi); }
            if (hi >= solver_T_ceiling) {
                Abort(what + ": the conductor would pass " + std::to_string(solver_T_ceiling) + " C; the heat balance has no "
                      "solution below it (check heat_capacity, the current and the fire's radiative_fraction)");
            }
            lo = hi; step *= 2.0;
        }
    }
    double hi = T0;
    while (true) {
        const double lo = std::max(T0 - step, solver_T_floor);
        const double glo = g(lo);
        if (!std::isfinite(glo)) { Abort(what + ": the heat balance is not finite at " + std::to_string(lo) + " C"); }
        if (glo <= 0.0) { return bracketed_root(g, lo, hi); }
        if (lo <= solver_T_floor) { Abort(what + ": no solution of the heat balance above " + std::to_string(solver_T_floor) + " C"); }
        hi = lo; step *= 2.0;
    }
}

} // namespace

double solve_heat_balance (const std::function<double(double)>& g, double T0, const std::string& what)
{
    return solve_temperature(g, T0, what);
}

AirFilm ieee738_air (double T_film, double elevation)
{
    AirFilm a;
    a.mu  = 1.458e-6 * std::pow(T_film + 273.0, 1.5) / (T_film + 383.4);                                  // eq 13
    a.rho = (1.293 - 1.525e-4 * elevation + 6.379e-9 * elevation * elevation) / (1.0 + 0.00367 * T_film); // eq 15
    a.k   = 2.424e-2 + 7.477e-5 * T_film - 4.407e-9 * T_film * T_film;                                    // eq 17
    return a;
}

double ieee738_wind_angle_factor (double phi)
{
    return 1.194 - std::cos(phi) + 0.194 * std::cos(2.0 * phi) + 0.368 * std::sin(2.0 * phi);           // eq 19
}

double ieee738_forced_convection (double D, double V, double phi, double T, double T_a, double elevation)
{
    const AirFilm a = ieee738_air(0.5 * (T + T_a), elevation);
    const double Re = D * a.rho * V / a.mu;                                                                   // eq 11
    const double K = ieee738_wind_angle_factor(phi);
    const double q1 = K * (1.01 + 1.35 * std::pow(Re, 0.52)) * a.k * (T - T_a);                               // eq 9
    const double q2 = K * 0.754 * std::pow(Re, 0.6) * a.k * (T - T_a);                                        // eq 10
    return (std::abs(q1) >= std::abs(q2)) ? q1 : q2;
}

double ieee738_natural_convection (double D, double T, double T_a, double elevation)
{
    const AirFilm a = ieee738_air(0.5 * (T + T_a), elevation);
    return sign_of(T - T_a) * 3.645 * std::sqrt(a.rho) * std::pow(D, 0.75) * std::pow(std::abs(T - T_a), 1.25); // eq 7
}

double ieee738_convection (double D, double V, double phi, double T, double T_a, double elevation)
{
    const double qf = ieee738_forced_convection(D, V, phi, T, T_a, elevation);
    const double qn = ieee738_natural_convection(D, T, T_a, elevation);
    return (std::abs(qf) >= std::abs(qn)) ? qf : qn;
}

double ieee738_radiation (double D, double emissivity, double T, double T_s)
{
    const double a = (T + 273.0) / 100.0, b = (T_s + 273.0) / 100.0;
    return 17.8 * D * emissivity * (a * a * a * a - b * b * b * b);                                            // eq 21
}

double LineThermalProps::resistance_at (double T) const
{
    const double t0 = resistance_temperatures[0], t1 = resistance_temperatures[1];
    return resistance[0] + (resistance[1] - resistance[0]) / (t1 - t0) * (T - t0);                            // eq 33
}

double heat_gain (const LineThermalProps& p, const ThermalSettings& s, double T, double T_a, double T_s, double V, double phi,
                  double E_fire)
{
    const double qJ = (p.current > 0.0) ? p.current * p.current * p.resistance_at(T) : 0.0;
    const double qs = p.absorptivity * p.diameter * s.solar_flux;
    const double qf = p.absorptivity * p.diameter * E_fire;
    return qJ + qs + qf - ieee738_convection(p.diameter, V, phi, T, T_a, s.elevation)
           - ieee738_radiation(p.diameter, p.emissivity, T, T_s);
}

double steady_temperature (const LineThermalProps& p, const ThermalSettings& s, double T_a, double V, double phi, double E_fire,
                           const std::string& where)
{
    if (p.cover.on) {
        CoverState c;
        return cover_steady_temperature(p, s, T_a, V, phi, E_fire, c, where);
    }
    // g = -heat_gain has one sign change: the losses grow faster than the Joule heating above T_a
    return solve_temperature([&] (double T) { return -heat_gain(p, s, T, T_a, T_a, V, phi, E_fire); }, T_a,
                             "conductors.thermal_model" + (where.empty() ? std::string() : " (" + where + ")") +
                             ": the steady temperature");
}

double steady_rating (const LineThermalProps& p, const ThermalSettings& s, double T_max, double T_a, double T_s, double V,
                      double phi, double E_fire)
{
    if (p.cover.on) { return cover_steady_rating(p, s, T_max, T_a, T_s, V, phi, E_fire); }
    LineThermalProps idle = p;
    idle.current = 0.0;
    const double q_net = -heat_gain(idle, s, T_max, T_a, T_s, V, phi, E_fire);   // q_c + q_r - q_s - q_f
    return (q_net > 0.0) ? std::sqrt(q_net / p.resistance_at(T_max)) : 0.0;
}

double implicit_step (const LineThermalProps& p, const ThermalSettings& s, double T_old, double dt,
                      double T_a, double T_s, double V, double phi, double E_fire, const std::string& where)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!p.cover.on, "implicit_step: a covered conductor steps with cover_step()");
    return solve_temperature([&] (double T) { return p.heat_capacity * (T - T_old) - dt * heat_gain(p, s, T, T_a, T_s, V, phi, E_fire); },
                             T_old, "conductors.thermal_model" + (where.empty() ? std::string() : " (" + where + ")") +
                             ": a temperature step");
}

std::string first_step_air_note (const std::vector<std::vector<double>>& T_air, const std::vector<std::string>& names,
                                 const std::string& what, const std::vector<std::vector<int>>& ids, const std::string& where)
{
    double lo = std::numeric_limits<double>::infinity(), hi = -std::numeric_limits<double>::infinity();
    std::size_t g_hi = 0, n_hi = 0;
    for (std::size_t g = 0; g < T_air.size(); ++g) {
        for (std::size_t n = 0; n < T_air[g].size(); ++n) {
            if (!std::isfinite(T_air[g][n])) { continue; }            // refused by the caller, with its own message
            lo = std::min(lo, T_air[g][n]);
            if (T_air[g][n] > hi) { hi = T_air[g][n]; g_hi = g; n_hi = n; }
        }
    }
    if (!(hi - lo > first_step_air_spread)) { return std::string(); }
    std::ostringstream os;
    // the number the logs and the other messages use: the entry's id where the caller gave one, else its index
    const long long label = (g_hi < ids.size() && n_hi < ids[g_hi].size()) ? static_cast<long long>(ids[g_hi][n_hi])
                                                                           : static_cast<long long>(n_hi);
    os << "the first step's air is " << hi << " C at " << what << " " << label << " of " << (g_hi < names.size() ? names[g_hi] : std::string("?"))
       << " and " << lo << " C at the coldest " << what << ": the surroundings start at each " << what << "'s own air temperature, so a "
       << what << " that starts in a fire's plume keeps radiating to it, and its surroundings return to the ambient air only at "
       << "conductors.thermal.surroundings_rate (not at all with 0); begin the run, or the restart that starts the temperatures, "
       << "before the fire reaches the " << where;
    return os.str();
}

double follow_ambient (double T_s, double T_a, double rate, double dt)
{
    const double reach = rate * dt / 3600.0;
    const double d = T_a - T_s;
    if (!(reach > 0.0)) { return T_s; }
    if (std::abs(d) <= reach) { return T_a; }
    return T_s + ((d > 0.0) ? reach : -reach);
}

double wind_angle (const std::array<double,3>& wind, const std::array<double,3>& axis)
{
    const double V = std::sqrt(wind[0] * wind[0] + wind[1] * wind[1] + wind[2] * wind[2]);
    // a calm takes the wind across the conductor
    if (!(V > 0.0)) { return 0.5 * 3.14159265358979323846; }
    const double c = std::abs(wind[0] * axis[0] + wind[1] * axis[1] + wind[2] * axis[2]) / V;
    return std::acos(std::min(1.0, c));
}

std::vector<double> span_tangents (const std::vector<double>& nodes)
{
    const std::size_t n = nodes.size() / 3;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(n >= 2, "span_tangents: a span has at least two nodes");
    std::vector<double> t(3 * n);
    for (std::size_t m = 0; m < n; ++m) {
        const std::size_t a = (m == 0) ? 0 : m - 1, b = (m + 1 == n) ? n - 1 : m + 1;
        double d[3], len2 = 0.0;
        for (int c = 0; c < 3; ++c) { d[c] = nodes[3*b+static_cast<std::size_t>(c)] - nodes[3*a+static_cast<std::size_t>(c)]; len2 += d[c] * d[c]; }
        const double len = std::sqrt(len2);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(len > 0.0, "span_tangents: two neighbouring nodes coincide");
        for (int c = 0; c < 3; ++c) { t[3*m+static_cast<std::size_t>(c)] = d[c] / len; }
    }
    return t;
}

double span_mean (const std::vector<double>& v)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(v.size() >= 2, "span_mean: a span has at least two nodes");
    double s = 0.5 * (v.front() + v.back());
    for (std::size_t m = 1; m + 1 < v.size(); ++m) { s += v[m]; }
    return s / static_cast<double>(v.size() - 1);
}

} // namespace erf_conductors
