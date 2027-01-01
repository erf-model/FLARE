/**
 * @file ERF_WireCover.cpp
 * @brief The heat in a covered conductor: radial conduction through the cover over a metal at one temperature
 */
#include "ERF_WireCover.H"

#include <AMReX.H>
#include <AMReX_BLassert.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <array>
#include <cmath>
#include <initializer_list>

using namespace amrex;

namespace erf_conductors {

namespace {

constexpr double pi = 3.14159265358979323846;

/** The cover's rings per unit length: n heat capacities [J/(m K)] and n + 1 conductances [W/(m K)], metal to surface. */
struct Rings
{
    std::vector<double> C, G;
};

Rings make_rings (const LineThermalProps& p)
{
    const int n = p.cover.cells;
    const double r1 = 0.5 * p.diameter, r0 = r1 - p.cover.thickness, dr = p.cover.thickness / n;
    Rings g;
    g.C.resize(static_cast<std::size_t>(n));
    g.G.resize(static_cast<std::size_t>(n) + 1);
    double inner = r0;   // the last radius a temperature sits at: the metal's surface, then the rings' middles
    for (int i = 0; i < n; ++i) {
        const double a = r0 + i * dr, b = a + dr, mid = 0.5 * (a + b);
        g.C[static_cast<std::size_t>(i)] = p.cover.heat_capacity * pi * (b * b - a * a);
        g.G[static_cast<std::size_t>(i)] = 2.0 * pi * p.cover.conductivity / std::log(mid / inner);
        inner = mid;
    }
    g.G[static_cast<std::size_t>(n)] = 2.0 * pi * p.cover.conductivity / std::log(r1 / inner);
    return g;
}

/** The conductor without its current: heat_gain() of it is what the outer surface takes in. */
LineThermalProps without_current (LineThermalProps p)
{
    p.current = 0.0;
    return p;
}

/** I^2 R(T) = joule[0] + joule[1] T [W/m]. */
std::array<double,2> joule_line (const LineThermalProps& p)
{
    if (!(p.current > 0.0)) { return {{0.0, 0.0}}; }
    const double I2 = p.current * p.current, R0 = p.resistance_at(0.0);
    return {{I2 * R0, I2 * (p.resistance_at(1.0) - R0)}};
}

std::string named (const std::string& where, const std::string& what)
{
    return "conductors.thermal_model" + (where.empty() ? std::string() : " (" + where + ")") + ": " + what;
}

/** The metal's temperature, held to the limit the surface's solver has: a run past it has a mistyped current or resistance. */
double metal_within_range (double Tc, const std::string& what)
{
    if (!(Tc <= solver_T_ceiling)) { Abort(what + ": no heat balance with the covered metal below 3000 C; check the current, the resistance and the cover"); }
    return Tc;
}

/**
 * Advance the rings T over dt with T[i] = a[i] + b[i] T[i+1] built up from a[0], b[0] = the metal's relation to the
 * first ring, and the surface from gain(T_surface) = the heat the outer surface takes in [W/m]. Returns the surface's temperature.
 */
template <class Gain>
double step_rings (const Rings& g, std::vector<double>& T, double dt, double a_metal, double b_metal, double surface_old,
                   const Gain& gain, const std::string& what)
{
    const std::size_t n = T.size();
    std::vector<double> a(n), b(n);
    double al = a_metal, bl = b_metal;
    for (std::size_t i = 0; i < n; ++i) {
        // (C/dt + G_i (1 - b_{i-1}) + G_{i+1}) T_i - G_{i+1} T_{i+1} = C/dt T_old + G_i a_{i-1}
        const double d = g.C[i] / dt + g.G[i] * (1.0 - bl) + g.G[i+1];
        if (!(d > 0.0)) { Abort(what + ": the step is too long for the current's heating of the covered metal; use a shorter step"); }
        a[i] = (g.C[i] / dt * T[i] + g.G[i] * al) / d;
        b[i] = g.G[i+1] / d;
        al = a[i]; bl = b[i];
    }
    const double Ts = solve_heat_balance([&] (double x) { return g.G[n] * (x - al - bl * x) - gain(x); }, surface_old, what);
    double next = Ts;
    for (std::size_t i = n; i-- > 0; ) { T[i] = a[i] + b[i] * next; next = T[i]; }
    return Ts;
}

} // namespace

double cover_resistance (const LineThermalProps& p)
{
    return std::log(p.diameter / (p.diameter - 2.0 * p.cover.thickness)) / (2.0 * pi * p.cover.conductivity);
}

double cover_steady_temperature (const LineThermalProps& p, const ThermalSettings& s, double T_a, double V, double phi, double E_fire,
                                 CoverState& c, const std::string& where)
{
    const LineThermalProps outer = without_current(p);
    const std::array<double,2> J = joule_line(p);
    const double S = cover_resistance(p);
    // T_c = T_s + S (J0 + J1 T_c)
    const double d = 1.0 - S * J[1];
    if (!(d > 0.0)) { Abort(named(where, "the current heats the covered metal without limit: its resistance grows faster than the cover lets the heat out")); }
    auto metal = [&] (double Ts) { return (Ts + S * J[0]) / d; };
    const double Ts = solve_heat_balance([&] (double x) { return -heat_gain(outer, s, x, T_a, T_a, V, phi, E_fire) - (J[0] + J[1] * metal(x)); },
                                         T_a, named(where, "the steady temperature of the cover"));
    const double Tc = metal_within_range(metal(Ts), named(where, "the steady temperature of the covered metal"));
    const double q = J[0] + J[1] * Tc;
    const Rings g = make_rings(p);
    c.round.resize(g.C.size());
    double T = Tc;
    for (std::size_t i = 0; i < g.C.size(); ++i) { T -= q / g.G[i]; c.round[i] = T; }
    c.facing = c.round;
    c.round_surface = c.facing_surface = Ts;
    return Tc;
}

double cover_steady_rating (const LineThermalProps& p, const ThermalSettings& s, double T_max, double T_a, double T_s, double V,
                            double phi, double E_fire)
{
    const LineThermalProps outer = without_current(p);
    const double S = cover_resistance(p);
    // weather and fire that alone heat the metal to T_max leave no current
    if (heat_gain(outer, s, T_max, T_a, T_s, V, phi, E_fire) >= 0.0) { return 0.0; }
    // the surface temperature at which the heat through the cover is what the surface gives off
    const double Ts = solve_heat_balance([&] (double x) { return -heat_gain(outer, s, x, T_a, T_s, V, phi, E_fire) - (T_max - x) / S; },
                                         T_max, "conductors.thermal_model: the rating of a covered conductor");
    const double q = (T_max - Ts) / S;
    return (q > 0.0) ? std::sqrt(q / p.resistance_at(T_max)) : 0.0;
}

double cover_step (const LineThermalProps& p, const ThermalSettings& s, double T_metal, CoverState& c, double dt,
                   double T_a, double T_s, double V, double phi, double E_fire, const std::string& where)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(c.round.size() == static_cast<std::size_t>(p.cover.cells) && c.facing.size() == c.round.size(),
                                     "cover_step: the cover's state does not have cover_cells rings");
    const LineThermalProps outer = without_current(p);
    const std::array<double,2> J = joule_line(p);
    const Rings g = make_rings(p);
    const std::string what = named(where, "a temperature step of the cover");
    // (C/dt + G_0 - J1) T_c - G_0 T_0 = C/dt T_old + J0
    const double d = p.heat_capacity / dt + g.G[0] - J[1];
    if (!(d > 0.0)) { Abort(what + ": the step is too long for the current's heating of the covered metal; use a shorter step"); }
    const double a0 = (p.heat_capacity / dt * T_metal + J[0]) / d, b0 = g.G[0] / d;
    c.round_surface = step_rings(g, c.round, dt, a0, b0, c.round_surface,
                                 [&] (double x) { return heat_gain(outer, s, x, T_a, T_s, V, phi, E_fire); }, what);
    const double Tc = metal_within_range(a0 + b0 * c.round[0], what);
    // the facing side: the metal is at Tc, and the surface takes alpha E over its whole area, pi times the intercepted alpha D E
    c.facing_surface = step_rings(g, c.facing, dt, Tc, 0.0, c.facing_surface,
                                  [&] (double x) { return heat_gain(outer, s, x, T_a, T_s, V, phi, pi * E_fire); }, what);
    return Tc;
}

CoverProps read_cover (const std::string& prefix, bool steady_only)
{
    CoverProps c;
    ParmParse pp(prefix.substr(0, prefix.size() - 1));
    c.on = pp.query("cover_thickness", c.thickness) != 0;
    auto not_used = [&] (std::initializer_list<const char*> keys, const std::string& why) {
        for (const char* key : keys) { if (pp.contains(key)) { Print() << (prefix.rfind("line_ratings.", 0) == 0 ? "line_ratings" : "conductors") << ": WARNING " << prefix << key << " is not used: " << why << "\n"; } }
    };
    if (!c.on) {
        not_used({"cover_conductivity", "cover_heat_capacity", "cover_damage_temperature", "cover_cells"},
                 prefix + "cover_thickness is not set, so the wire is bare");
        return c;
    }
    if (pp.query("cover_conductivity", c.conductivity) == 0) { Abort(prefix + "cover_conductivity is needed with cover_thickness (W/(m K))"); }
    if (steady_only) {
        not_used({"cover_heat_capacity", "cover_damage_temperature", "cover_cells"}, "a rating is a steady state");
        return c;
    }
    if (pp.query("cover_heat_capacity", c.heat_capacity) == 0) { Abort(prefix + "cover_heat_capacity is needed with cover_thickness (J/(m^3 K))"); }
    c.damage_temperature_given = pp.query("cover_damage_temperature", c.damage_temperature) != 0;
    pp.query("cover_cells", c.cells);
    return c;
}

std::string check_cover (const std::string& prefix, const CoverProps& c, double diameter, bool steady_only)
{
    if (!c.on) { return std::string(); }
    auto in = [] (double v, double lo, double hi) { return std::isfinite(v) && v >= lo && v <= hi; };
    if (!(std::isfinite(c.thickness) && c.thickness >= 1.0e-5 && 2.0 * c.thickness < diameter)) {
        return prefix + "cover_thickness must be at least 1e-5 m and below half the diameter (m; the diameter is over the cover)";
    }
    if (!in(c.conductivity, 0.01, 10.0)) { return prefix + "cover_conductivity must be in [0.01, 10] W/(m K)"; }
    if (steady_only) { return std::string(); }
    if (!in(c.heat_capacity, 1.0e5, 1.0e7)) { return prefix + "cover_heat_capacity must be in [1e5, 1e7] J/(m^3 K) (density times specific heat)"; }
    if (c.damage_temperature_given && !in(c.damage_temperature, 50.0, 1000.0)) { return prefix + "cover_damage_temperature must be in [50, 1000] C"; }
    if (c.cells < 4 || c.cells > 200) { return prefix + "cover_cells must be in [4, 200]"; }
    return std::string();
}

} // namespace erf_conductors
