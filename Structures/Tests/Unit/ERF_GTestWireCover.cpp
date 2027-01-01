// Unit tests of a covered conductor's heat (ERF_WireCover.H) and of LineThermal with a cover.
//
// The pinned values come from separate Python solutions that share no code with FLARE.
//
// TheSteadyStateMatchesTheIndependentCalculation: the metal's and the surface's temperature of a covered 336.4 kcmil wire
//     with a current and the sun, with the sun alone, and with a current and a fire, to 1e-6 K, for 4 and 50 rings.
// TheDropAcrossTheCoverIsGirshins: 7.196 C across the insulation of a 240 mm^2 wire at 625 A (Girshin et al. 2016, section 4.2).
// TheRatingIsTheManufacturersAmpacity: the ratings that Hendrix prints for its black 18/1 ACSR tree wires (4 sizes, 15 and 25 kV,
//     75, 90, 100 and 110 C; 25 C air, 2 ft/s wind, sun) within 1.1 %, with the bare wire's AC resistances from Prysmian's
//     ACSR catalog, Prysmian's nominal cover thicknesses, and a conductivity of 0.29 W/(m K), an absorptivity and an emissivity of
//     0.9 and 1033 W/m^2 of sun, which Hendrix does not state. One entry, Pelican at 25 kV and 75 C, is left out: it repeats the
//     next smaller size's 517 A. The rating as the line's current gives the limit back.
// TheFireFacingSurfaceIsNearOneTemperatureWhenTheCoverIgnites: at the autoignition times Exponent (2022, Table 22) measured on five covered
//     wires under 25 to 80 kW/m^2 (22 tests), the facing surface is at 463 C on average with a standard deviation of 30 K;
//     each value agrees with the independent calculation within 3 K.
// WithoutAFireTheTwoSidesAreTheSame: changing air, wind and sun keep the facing profile on the round one.
// AThinConductingCoverIsTheBareWire: a cover of high conductivity steps as a bare conductor with the sum of the heat capacities.
// AStepKeepsTheHeat: the heat stored in the metal and the cover over a step is what the current and the surface gave.
// EveryKeyIsRangeChecked: each out-of-range value is refused, naming its key.
// TheCoverIsDamagedOnceAndSurvivesARestart: a span over a fire: the nodes near it pass cover_damage_temperature, keep the time they did
//     after they cool, the log holds their number, and a restart continues to the bit; other covers, a bare line and a cut file are refused.

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "ERF_ConductorInputs.H"
#include "ERF_ConductorLine.H"
#include "ERF_GTestTempDir.H"
#include "ERF_GTestThrowOnAbort.H"
#include "ERF_LineThermal.H"

using namespace erf_conductors;

namespace {

constexpr double pi = 3.14159265358979323846;
constexpr double inch = 0.0254, kft = 304.8, two_feet_per_second = 0.6096;

/** A covered ACSR wire: bare diameter and cover thickness [in], AC resistance at 25 and 75 C [ohm per 1000 ft]. */
LineThermalProps tree_wire (double bare_in, double cover_in, double R25, double R75)
{
    LineThermalProps p;
    p.diameter = (bare_in + 2.0 * cover_in) * inch;
    p.absorptivity = p.emissivity = 0.9;
    p.heat_capacity = 480.0;
    p.thermal_expansion = 2.0e-5;
    p.resistance = {{R25 / kft, R75 / kft}};
    p.cover.on = true;
    p.cover.thickness = cover_in * inch;
    p.cover.conductivity = 0.29;
    p.cover.heat_capacity = 920.0 * 2300.0;
    return p;
}

LineThermalProps merlin () { return tree_wire(0.684, 0.165, 0.0521, 0.0623); }

const std::filesystem::path& cover_scratch ()
{
    struct Root {
        std::filesystem::path p;
        ~Root () { std::error_code ec; std::filesystem::remove_all(p, ec); }
    };
    static const Root root{[] {
        const std::filesystem::path p = erf_gtest_temp_path("erf_gtest_wirecover");
        std::filesystem::create_directories(p);
        return p;
    }()};
    return root.p;
}

} // namespace

TEST(WireCover, TheSteadyStateMatchesTheIndependentCalculation)
{
    struct Case { double I, sun, E, T_surface, T_metal; };
    for (const Case& c : {Case{485.0, 1033.0, 0.0, 64.0762684088, 74.4457117002},
                          Case{0.0, 1033.0, 0.0, 38.4517576663, 38.4517576663},
                          Case{300.0, 0.0, 5000.0, 95.5025219484, 99.7999863908}}) {
        for (const int cells : {4, 50}) {
            LineThermalProps p = merlin();
            p.current = c.I;
            p.cover.cells = cells;
            ThermalSettings s;
            s.solar_flux = c.sun;
            CoverState v;
            EXPECT_NEAR(cover_steady_temperature(p, s, 25.0, two_feet_per_second, 0.5 * pi, c.E, v), c.T_metal, 1.0e-6) << c.I << " " << cells;
            EXPECT_NEAR(v.round_surface, c.T_surface, 1.0e-6) << c.I << " " << cells;
            EXPECT_NEAR(steady_temperature(p, s, 25.0, two_feet_per_second, 0.5 * pi, c.E), c.T_metal, 1.0e-6);
            ASSERT_EQ(v.round.size(), static_cast<std::size_t>(cells));
            EXPECT_TRUE(std::is_sorted(v.round.rbegin(), v.round.rend())) << "the cover cools outward";
        }
    }
}

TEST(WireCover, TheDropAcrossTheCoverIsGirshins)
{
    // Table 1: radii 8.74 and 12 mm, 0.4 W/(m K), 2.8e-8 ohm m at 300 K over 240 mm^2, 0.004 per K, the wire at 90 C
    LineThermalProps p = merlin();
    p.diameter = 0.024;
    p.cover.thickness = 0.012 - 0.00874;
    p.cover.conductivity = 0.4;
    const double R300 = 2.8e-8 / 240.0e-6;
    p.resistance_temperatures = {{27.0, 90.0}};
    p.resistance = {{R300, R300 * (1.0 + 0.004 * 63.0)}};
    p.current = 625.0;
    EXPECT_NEAR(625.0 * 625.0 * p.resistance_at(90.0) * cover_resistance(p), 7.196, 0.005);
    const ThermalSettings s;
    CoverState v;
    const double Tc = cover_steady_temperature(p, s, 27.0, 1.0, 0.5 * pi, 0.0, v);
    EXPECT_NEAR(Tc - v.round_surface, 7.196 * p.resistance_at(Tc) / p.resistance_at(90.0), 0.005);
}

TEST(WireCover, TheRatingIsTheManufacturersAmpacity)
{
    struct Size { const char* name; double bare_in, R25, R75; double A15[4], A25[4]; };
    const Size sizes[] = {
        {"Waxwing",   0.608, 0.0656, 0.0785, {421, 528, 490, 563}, {405, 510, 472, 543}},
        {"Merlin",    0.684, 0.0521, 0.0623, {485, 611, 566, 651}, {467, 589, 545, 628}},
        {"Chickadee", 0.743, 0.0441, 0.0528, {538, 678, 627, 723}, {517, 653, 604, 696}},
        {"Pelican",   0.814, 0.0368, 0.0440, {602, 760, 703, 811}, {517, 730, 677, 781}}};
    const double T[4] = {75.0, 100.0, 90.0, 110.0};
    ThermalSettings s;
    s.solar_flux = 1033.0;
    int n = 0;
    for (const Size& z : sizes) {
        for (const bool kv25 : {false, true}) {
            LineThermalProps p = tree_wire(z.bare_in, kv25 ? 0.265 : 0.165, z.R25, z.R75);
            for (int j = 0; j < 4; ++j) {
                const double I = steady_rating(p, s, T[j], 25.0, 25.0, two_feet_per_second, 0.5 * pi, 0.0);
                const double printed = kv25 ? z.A25[j] : z.A15[j];
                if (!(kv25 && j == 0 && std::string(z.name) == "Pelican")) {
                    EXPECT_NEAR(I, printed, 0.011 * printed) << z.name << (kv25 ? " 25 kV " : " 15 kV ") << T[j] << " C";
                    ++n;
                }
                p.current = I;
                EXPECT_NEAR(steady_temperature(p, s, 25.0, two_feet_per_second, 0.5 * pi, 0.0), T[j], 1.0e-6);
            }
        }
    }
    EXPECT_EQ(n, 31);
    // weather that alone heats the metal past the limit leaves no current
    EXPECT_EQ(steady_rating(merlin(), s, 75.0, 25.0, 25.0, two_feet_per_second, 0.5 * pi, 2.0e4), 0.0);
    EXPECT_EQ(steady_rating(merlin(), s, 75.0, 25.0, 25.0, two_feet_per_second, 0.5 * pi, 1.0e8), 0.0);
}

TEST(WireCover, TheFireFacingSurfaceIsNearOneTemperatureWhenTheCoverIgnites)
{
    // bare and outer diameter [m] (Exponent 2022 Tables 2 and 3; the bare diameter is the outer one less the specified layers,
    // or the catalog's; the copper wire, which the tables leave out, takes the 17 kV ACSR wire's 19.0 mm), the metal's m c_p [J/(m K)]
    struct Wire { double D0, D1, mcp; };
    const Wire Cu17{0.0106, 0.0190, 230.89487}, A17{0.0101, 0.0190, 173.63702}, A35{0.0101, 0.0266, 173.63702},
               A15{0.0101, 0.0185, 173.63702}, AAC22{0.0184, 0.0273, 529.25084};
    // the flux [kW/m^2], the measured time to autoignition [s] (Table 22), and the independent facing surface temperature then [C]
    struct Row { Wire w; double q, t, T; };
    const std::vector<Row> rows = {
        {Cu17, 28, 1616, 437.0}, {Cu17, 30, 677, 436.0}, {Cu17, 35, 239, 420.8}, {Cu17, 50, 128, 490.6},
        {A17, 30, 975, 453.8}, {A17, 35, 376, 457.1}, {A17, 50, 118, 493.9},
        {A35, 25, 1594, 449.6}, {A35, 30, 831, 479.6}, {A35, 35, 444, 497.2}, {A35, 50, 84, 472.3},
        {A15, 25, 776, 398.4}, {A15, 30, 635, 437.7}, {A15, 35, 383, 454.5}, {A15, 50, 101, 478.2}, {A15, 65, 63, 524.8}, {A15, 80, 27, 486.5},
        {AAC22, 30, 667, 424.5}, {AAC22, 35, 481, 448.3}, {AAC22, 50, 178, 498.6}, {AAC22, 65, 44, 472.7}, {AAC22, 80, 28, 483.5}};
    double sum = 0.0, sum2 = 0.0;
    for (const Row& r : rows) {
        LineThermalProps p = merlin();
        p.diameter = r.w.D1;
        p.heat_capacity = r.w.mcp;
        p.cover.thickness = 0.5 * (r.w.D1 - r.w.D0);
        const ThermalSettings s;
        CoverState v;
        double Tc = cover_steady_temperature(p, s, 20.0, 0.0, 0.5 * pi, 0.0, v);
        const int steps = 400;
        for (int n = 0; n < steps; ++n) { Tc = cover_step(p, s, Tc, v, r.t / steps, 20.0, 20.0, 0.0, 0.5 * pi, 1.0e3 * r.q); }
        EXPECT_NEAR(v.facing_surface, r.T, 3.0) << r.q << " kW/m2, " << r.t << " s";
        EXPECT_LT(v.round_surface, v.facing_surface);
        sum += v.facing_surface; sum2 += v.facing_surface * v.facing_surface;
    }
    const double mean = sum / static_cast<double>(rows.size());
    EXPECT_NEAR(mean, 463.4, 2.0);
    EXPECT_NEAR(std::sqrt(sum2 / static_cast<double>(rows.size()) - mean * mean), 29.9, 2.0);
}

TEST(WireCover, WithoutAFireTheTwoSidesAreTheSame)
{
    LineThermalProps p = merlin();
    p.current = 400.0;
    ThermalSettings s;
    CoverState v;
    double Tc = cover_steady_temperature(p, s, 25.0, 1.0, 0.5 * pi, 0.0, v);
    for (int n = 0; n < 50; ++n) {
        s.solar_flux = 1000.0 * (n % 2);
        Tc = cover_step(p, s, Tc, v, 20.0, 25.0 + n, 25.0, 1.0 + 0.1 * n, 0.5 * pi, 0.0);
        EXPECT_NEAR(v.facing_surface, v.round_surface, 1.0e-8) << n;
        for (std::size_t i = 0; i < v.round.size(); ++i) { EXPECT_NEAR(v.facing[i], v.round[i], 1.0e-8) << n << " " << i; }
    }
}

TEST(WireCover, AThinConductingCoverIsTheBareWire)
{
    LineThermalProps p = merlin();
    p.current = 400.0;
    p.cover.thickness = 2.0e-4;
    p.cover.conductivity = 10.0;
    LineThermalProps bare = p;
    bare.cover = CoverProps{};
    const double r1 = 0.5 * p.diameter, r0 = r1 - p.cover.thickness;
    bare.heat_capacity += p.cover.heat_capacity * pi * (r1 * r1 - r0 * r0);
    const ThermalSettings s;
    CoverState v;
    double Tc = cover_steady_temperature(p, s, 25.0, 1.0, 0.5 * pi, 0.0, v), Tb = Tc;
    for (int n = 0; n < 60; ++n) {
        Tc = cover_step(p, s, Tc, v, 5.0, 25.0, 25.0, 1.0, 0.5 * pi, 2.0e4);
        Tb = implicit_step(bare, s, Tb, 5.0, 25.0, 25.0, 1.0, 0.5 * pi, 2.0e4);
    }
    EXPECT_GT(Tb, 150.0);
    EXPECT_NEAR(Tc, Tb, 0.2);
    EXPECT_NE(erf_gtest::abort_message([&] { implicit_step(p, s, 25.0, 1.0, 25.0, 25.0, 1.0, 0.5 * pi, 0.0); }).find("cover_step"), std::string::npos);
}

TEST(WireCover, AStepKeepsTheHeat)
{
    LineThermalProps p = merlin();
    p.current = 485.0;
    const ThermalSettings s;
    CoverState v;
    double Tc = cover_steady_temperature(p, s, 25.0, 1.0, 0.5 * pi, 0.0, v);
    LineThermalProps outer = p;
    outer.current = 0.0;
    const double r1 = 0.5 * p.diameter, r0 = r1 - p.cover.thickness, dr = p.cover.thickness / p.cover.cells;
    for (const double dt : {0.5, 10.0, 300.0}) {
        const double T0 = Tc;
        const std::vector<double> old = v.round;
        Tc = cover_step(p, s, Tc, v, dt, 25.0, 25.0, 1.0, 0.5 * pi, 8.0e3);
        double stored = p.heat_capacity * (Tc - T0);
        for (std::size_t i = 0; i < old.size(); ++i) {
            const double a = r0 + static_cast<double>(i) * dr, b = a + dr;
            stored += p.cover.heat_capacity * pi * (b * b - a * a) * (v.round[i] - old[i]);
        }
        const double given = dt * (p.current * p.current * p.resistance_at(Tc) + heat_gain(outer, s, v.round_surface, 25.0, 25.0, 1.0, 0.5 * pi, 8.0e3));
        EXPECT_GT(given, 0.0);
        EXPECT_NEAR(stored, given, 1.0e-7 * given) << dt;
    }
}

TEST(WireCover, EveryKeyIsRangeChecked)
{
    const ThermalSettings s;
    EXPECT_EQ(LineThermal::check(s, "S1", merlin()), "");
    auto with = [&] (const char* key, auto change) {
        LineThermalProps p = merlin();
        change(p.cover);
        const std::string e = LineThermal::check(s, "S1", p);
        EXPECT_NE(e.find(std::string("conductors.S1.") + key + " must be"), std::string::npos) << key << ": " << e;
    };
    with("cover_thickness", [] (CoverProps& c) { c.thickness = 0.0; });
    with("cover_thickness", [] (CoverProps& c) { c.thickness = 9.0e-6; });
    with("cover_thickness", [] (CoverProps& c) { c.thickness = 0.5 * 1.014 * 0.0254; });   // half the diameter: no metal
    with("cover_conductivity", [] (CoverProps& c) { c.conductivity = 0.0; });
    with("cover_conductivity", [] (CoverProps& c) { c.conductivity = 11.0; });
    with("cover_heat_capacity", [] (CoverProps& c) { c.heat_capacity = 2300.0; });          // the specific heat alone
    with("cover_damage_temperature", [] (CoverProps& c) { c.damage_temperature_given = true; c.damage_temperature = 0.0; });
    with("cover_damage_temperature", [] (CoverProps& c) { c.damage_temperature_given = true; c.damage_temperature = 1001.0; });
    with("cover_cells", [] (CoverProps& c) { c.cells = 3; });
    with("cover_cells", [] (CoverProps& c) { c.cells = 201; });
    // a current whose heating outgrows what the cover lets out
    LineThermalProps p = merlin();
    p.current = 2.0e4;
    CoverState v;
    EXPECT_NE(erf_gtest::abort_message([&] { cover_steady_temperature(p, s, 25.0, 1.0, 0.5 * pi, 0.0, v); }).find("without limit"), std::string::npos);
    // and one that is balanced only with the metal past 3000 C, in the steady state and in a step
    p.current = 2200.0;
    EXPECT_NE(erf_gtest::abort_message([&] { cover_steady_temperature(p, s, 25.0, two_feet_per_second, 0.5 * pi, 0.0, v); }).find("below 3000 C"), std::string::npos);
    p.current = 0.0;
    const double Tc = cover_steady_temperature(p, s, 25.0, two_feet_per_second, 0.5 * pi, 0.0, v);
    p.current = 2200.0;
    EXPECT_NE(erf_gtest::abort_message([&] { cover_step(p, s, Tc, v, 1.0e5, 25.0, 25.0, two_feet_per_second, 0.5 * pi, 0.0); }).find("below 3000 C"), std::string::npos);
}

TEST(WireCover, TheCoverIsDamagedOnceAndSurvivesARestart)
{
    ConductorInputs in;
    in.air_density = 1.2;
    in.diagnostics_dir = (cover_scratch() / "span").string();
    std::filesystem::create_directories(in.diagnostics_dir);
    std::vector<std::unique_ptr<ConductorLine>> lines;
    for (const char* name : {"C1", "B1"}) {
        LineInputs l;
        l.name = name;
        l.end_a = {{100.0, 500.0, 12.0}};
        l.end_b = {{200.0, 500.0, 12.0}};
        l.lengths = {100.5}; l.diameter = 0.0258; l.mass_per_length = 1.0; l.axial_stiffness = 1.0e7;
        l.output_root = in.diagnostics_dir + "/" + name;
        lines.push_back(std::make_unique<ConductorLine>(l, in, 9.81, in.diagnostics_dir + "/" + name + ".moordyn.txt"));
    }
    const unsigned nn = lines[0]->num_nodes();
    const std::vector<std::vector<amrex::Real>> calm(2, std::vector<amrex::Real>(3 * lines[0]->num_kinematics_points(), 0.0));
    const std::vector<std::vector<double>> air(2, std::vector<double>(nn, 30.0));
    const std::vector<FireSource> fire{FireSource{150.0, 500.0, 2.0, 1.0e8}};
    ThermalSettings ts;
    ts.radiative_fraction = 0.3;
    ts.radiative_fraction_given = true;
    LineThermalProps covered = merlin(), bare = merlin();
    bare.cover = CoverProps{};
    covered.cover.damage_temperature_given = true;
    covered.cover.damage_temperature = 300.0;
    const std::vector<std::string> names{"C1", "B1"};
    LineThermal th(ts, names, {covered, bare}, in.diagnostics_dir);
    EXPECT_TRUE(th.covered());
    auto burn = [&] (LineThermal& m, int a, int b) {
        for (int n = a; n < b; ++n) {
            m.advance(2.0 * n, 2.0, lines, calm, air, (n < 40) ? fire : std::vector<FireSource>{}, 0.0, {{0.0, 0.0}}, true);
        }
    };
    burn(th, 0, 30);
    const std::string chk = (cover_scratch() / "chk").string();
    std::filesystem::create_directories(chk);
    th.write_checkpoint(chk);
    burn(th, 30, 120);
    const unsigned mid = nn / 2;
    const double t_mid = th.cover_damage_time(0, mid);
    EXPECT_GT(t_mid, 2.0);
    EXPECT_LE(t_mid, 80.0);
    EXPECT_EQ(th.cover_damage_time(0, 0), -1.0) << "the ends are 50 m away";
    EXPECT_LT(th.cover_state(0, mid).facing_surface, 300.0) << "it has cooled and stays damaged";

    // the log's last row against the state
    unsigned damaged = 0;
    double first = 1.0e30;
    for (unsigned m = 0; m < nn; ++m) { if (th.cover_damage_time(0, m) >= 0.0) { ++damaged; first = std::min(first, th.cover_damage_time(0, m)); } }
    EXPECT_GT(damaged, 0u);
    EXPECT_LT(damaged, nn);
    std::ifstream log(th.cover_log_file());
    std::string row, last;
    int rows = 0;
    while (std::getline(log, row)) { if (row[0] != '#') { last = row; ++rows; EXPECT_EQ(row.find(" B1 "), std::string::npos) << "a bare line has no cover"; } }
    EXPECT_EQ(rows, 120);
    std::istringstream is(last);
    double t, Tmax, Tround, Tmetal, E, tfirst;
    std::string name;
    unsigned span, node, nd, nt;
    is >> t >> name >> span >> Tmax >> node >> Tround >> Tmetal >> E >> nd >> nt >> tfirst;
    EXPECT_FALSE(is.fail()) << last;
    EXPECT_EQ(t, 240.0); EXPECT_EQ(nd, damaged); EXPECT_EQ(nt, nn); EXPECT_EQ(tfirst, first);
    EXPECT_NEAR(Tmax, th.cover_state(0, node).facing_surface, 1.0e-6);

    // a restart continues to the bit
    LineThermal back(ts, names, {covered, bare}, in.diagnostics_dir);
    back.restore(chk, lines);
    burn(back, 30, 120);
    for (unsigned m = 0; m < nn; ++m) {
        EXPECT_EQ(back.temperature(0, m), th.temperature(0, m)) << m;
        EXPECT_EQ(back.cover_state(0, m).facing_surface, th.cover_state(0, m).facing_surface) << m;
        EXPECT_EQ(back.cover_damage_time(0, m), th.cover_damage_time(0, m)) << m;
    }

    // another wire, and a cut file
    auto refusal = [&] (const LineThermalProps& p, const std::string& from) {
        LineThermal other(ts, names, {p, bare}, in.diagnostics_dir);
        return erf_gtest::abort_message([&] { other.restore(from, lines); });
    };
    EXPECT_EQ(refusal(covered, chk), "");
    LineThermalProps thick = covered;
    thick.cover.thickness *= 1.2;
    EXPECT_NE(refusal(thick, chk).find("keeps the wires of the run being restarted"), std::string::npos);
    EXPECT_NE(refusal(bare, chk).find("keeps the wires of the run being restarted"), std::string::npos);
    std::string text;
    { std::ifstream f(chk + "/wire_cover"); std::stringstream b; b << f.rdbuf(); text = b.str(); }
    { std::ofstream f(chk + "/wire_cover", std::ios::trunc); f << text.substr(0, text.size() / 2); }
    EXPECT_NE(refusal(covered, chk).find("malformed conductor checkpoint"), std::string::npos);
    { std::ofstream f(chk + "/wire_cover", std::ios::trunc); f << text.substr(0, text.size() - 4); }   // the end mark alone
    EXPECT_NE(refusal(covered, chk).find("malformed conductor checkpoint"), std::string::npos);
    std::filesystem::remove(chk + "/wire_cover");
    EXPECT_NE(refusal(covered, chk).find("holds bare wires only"), std::string::npos);
    EXPECT_EQ(refusal(bare, chk), "");
}
