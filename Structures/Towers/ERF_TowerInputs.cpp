// TowerType::force_coefficient() and the range checks of a tower type's inputs.

#include "ERF_TowerInputs.H"

#include <algorithm>
#include <cmath>
#include <utility>

#include "ERF_MemberDrag.H"
#include "ERF_PoleChecks.H"

using amrex::Real;

namespace erf_towers {

namespace {
// finite and > 0; finite and >= 0 (NaN and infinity fail both)
bool positive (Real x) { return std::isfinite(x) && x > 0.0; }
bool non_negative (Real x) { return std::isfinite(x) && x >= 0.0; }
}

Real TowerType::force_coefficient () const
{
    if (drag_coefficient > 0.0) { return drag_coefficient; }
    return is_pole() ? static_cast<Real>(pole_shape_factor(pole_sides)) : lattice_force_coefficient(solidity);
}

std::string TowerType::validate_pole () const
{
    const std::string key = "conductors." + name + ".";
    const std::string pole = " with " + key + "structure = pole";
    if (!positive(base_width)) { return key + "base_width must be finite and positive (m; a pole's outside diameter at the ground)"; }
    if (!(positive(top_width) && top_width <= base_width)) {
        return key + "top_width must be finite, positive and at most base_width (m; a pole's outside diameter at the cross-arm)";
    }
    // the keys of a lattice tower, of a tower on four footings and of a tower that moves in one mode
    const std::pair<const char*, bool> refused[] = {
        {"solidity", solidity != 0.0}, {"arm_depth", arm_depth != 0.0}, {"weight", weight != 0.0}, {"leg_spacing", leg_spacing != 0.0},
        {"allowable_uplift", allowable_uplift != 0.0}, {"allowable_compression", allowable_compression != 0.0},
        {"frequency", frequency_given || frequency != 0.0}, {"foundation_rotational_stiffness", foundation_rotational_stiffness != 0.0},
        {"foundation_lateral_stiffness", foundation_lateral_stiffness != 0.0}, {"frame_file", !frame_file.empty()},
        {"member_file", !member_file.empty()}, {"frame_panels", frame_panels != 0}, {"leg_angle", !leg_angle.empty()},
        {"brace_angle", !brace_angle.empty()}, {"bracing", !bracing.empty()}, {"angle_principal_axes", angle_axes_given},
        {"diagonal_wind_factor", diagonal_given}};
    for (const auto& kv : refused) {
        if (kv.second) {
            return key + kv.first + " is not given" + pole + ": the pole's frame is generated from base_width, top_width, "
                   "pole_wall, pole_sides and arm_tube, and it stands on one foundation (allowable_overturning)";
        }
    }
    if (!arm_outside_shaft) { return key + "arm_outside_shaft = false is not given" + pole + ": a pole's cross-arm is a tube outside its shaft"; }
    if (!positive(pole_wall)) { return key + "pole_wall must be finite and positive" + pole + " (m; the shaft's wall thickness)"; }
    if (!non_negative(pole_bend_radius)) { return key + "pole_bend_radius must be finite and >= 0 (m)"; }
    for (const Real d : {top_width, base_width}) {
        const PoleSection s{static_cast<double>(d), static_cast<double>(pole_wall), pole_sides, static_cast<double>(pole_bend_radius)};
        const std::string err = s.validate(key + "pole_sides, pole_wall and pole_bend_radius: the shaft at a diameter of " + std::to_string(d) + " m");
        if (!err.empty()) { return err; }
        if (!pole_within_equations(s, static_cast<double>(yield()), pole_steel_modulus)) {
            return key + "pole_wall is too thin for the shaft's diameter of " + std::to_string(d) + " m: ASCE/SEI 48-19's equations cover " +
                   (pole_sides == 0 ? "a round tube up to D/t = 0.414 E/Fy" : "a polygon up to (w/t) sqrt(Fy/E) = 2.06 (8 sides), 2.20 (12) or 2.42 (16)");
        }
    }
    if (arm_tube.size() != 2) { return key + "arm_tube needs two values" + pole + ", the round cross-arm's outside diameter and wall thickness (m)"; }
    {
        const PoleSection s{static_cast<double>(arm_tube[0]), static_cast<double>(arm_tube[1]), 0, 0.0};
        const std::string err = s.validate(key + "arm_tube");
        if (!err.empty()) { return err; }
        if (!pole_within_equations(s, static_cast<double>(yield()), pole_steel_modulus)) {
            return key + "arm_tube's wall is too thin for its diameter: ASCE/SEI 48-19's equations cover a round tube up to D/t = 0.414 E/Fy";
        }
    }
    if (!(arm_tube[0] <= top_width)) { return key + "arm_tube's diameter must be at most top_width, the shaft it is fixed to (m)"; }
    if (!(positive(arm_length) && arm_length > top_width)) {
        return key + "arm_length must be finite and exceed top_width (m; the cross-arm from tip to tip, through the shaft)";
    }
    if (!non_negative(peak)) { return key + "peak must be finite and >= 0 (m)"; }
    if (!non_negative(drag_coefficient)) { return key + "drag_coefficient must be finite and >= 0 (0: the shape factor of pole_sides)"; }
    if (drag_coefficient == 0.0 && !(pole_shape_factor(pole_sides) > 0.0)) {
        return key + "drag_coefficient is needed with " + key + "pole_sides = " + std::to_string(pole_sides) +
               ": RUS Bulletin 1724E-204 gives a shape factor for round, 8-sided and 12-sided poles only";
    }
    if (segments < 1 || segments > 200) { return key + "segments must be in [1, 200]" + pole + " (the shaft's beam elements up to the cross-arm)"; }
    // each beam has one section: a step of the diameter above 30 % of the top's leaves the stiffness some 2 % out
    // and more (a single beam: the tip deflection 50 % out on a pole tapering to under half its base)
    if (static_cast<double>(base_width - top_width) > 0.3 * static_cast<double>(top_width) * segments) {
        return key + "segments = " + std::to_string(segments) + " is too few for the shaft's taper" + pole + ": the shaft is stepped, "
               "one section per segment, and (base_width - top_width) / segments must be at most 0.3 top_width; give at least " +
               std::to_string(static_cast<int>(std::ceil(static_cast<double>(base_width - top_width) / (0.3 * static_cast<double>(top_width)) - 1.0e-9))) +
               " segments";
    }
    if (!std::isfinite(epsilon)) { return key + "epsilon must be finite"; }
    if (epsilon_given && !(epsilon > 0.0)) {
        return key + "epsilon must be positive (in units of the anchor level's dx; not given: conductors.epsilon)";
    }
    if (!non_negative(yield_strength)) { return key + "yield_strength must be finite and >= 0 (Pa; 0: 3.45e8)"; }
    if (!(std::isfinite(steel_temperature) && steel_temperature > -273.15 && steel_temperature < 1200.0)) {
        return key + "steel_temperature must be above -273.15 and below 1200 (C): the steel keeps no stiffness at 1200 C";
    }
    if (!(damping_ratio > 0.0 && damping_ratio < 1.0)) {
        return key + "damping_ratio must be in (0, 1) for a frame (fraction of critical): without structural damping the "
                     "members' drag makes its higher modes grow";
    }
    if (!non_negative(allowable_overturning)) { return key + "allowable_overturning must be finite and >= 0 (N m; 0: not checked)"; }
    return std::string();
}

std::string TowerType::concrete_key_given () const
{
    const std::pair<const char*, bool> keys[] = {
        {"concrete_strength", concrete_strength != 0.0}, {"concrete_modulus", concrete_modulus != 0.0}, {"concrete_density", concrete_density_given},
        {"concrete_wall", !concrete_wall.empty()}, {"strand_count", strand_count != 0}, {"strand_area", strand_area != 0.0},
        {"strand_strength", strand_strength != 0.0}, {"strand_prestress", strand_prestress != 0.0}, {"strand_depth", strand_depth != 0.0},
        {"concrete_emissivity", concrete_emissivity_given}, {"concrete_cells", concrete_cells_given}, {"spall_depth", spall_depth != 0.0},
        {"spall_temperature", spall_temperature != 0.0}};
    for (const auto& kv : keys) { if (kv.second) { return kv.first; } }
    return std::string();
}

std::string TowerType::validate_concrete () const
{
    const std::string key = "conductors." + name + ".";
    const std::string with = " with " + key + "structure = concrete_pole";
    if (!positive(base_width)) { return key + "base_width must be finite and positive (m; a concrete pole's outside diameter at the ground)"; }
    if (!(positive(top_width) && top_width <= base_width)) {
        return key + "top_width must be finite, positive and at most base_width (m; a concrete pole's outside diameter at the cross-arm)";
    }
    // the keys of a lattice tower, of a tower on four footings, of a tower that moves in one mode and of the other poles
    const std::pair<const char*, bool> refused[] = {
        {"solidity", solidity != 0.0}, {"arm_depth", arm_depth != 0.0}, {"weight", weight != 0.0}, {"leg_spacing", leg_spacing != 0.0},
        {"allowable_uplift", allowable_uplift != 0.0}, {"allowable_compression", allowable_compression != 0.0},
        {"frequency", frequency_given || frequency != 0.0}, {"foundation_rotational_stiffness", foundation_rotational_stiffness != 0.0},
        {"foundation_lateral_stiffness", foundation_lateral_stiffness != 0.0}, {"frame_file", !frame_file.empty()},
        {"member_file", !member_file.empty()}, {"frame_panels", frame_panels != 0}, {"leg_angle", !leg_angle.empty()},
        {"brace_angle", !brace_angle.empty()}, {"bracing", !bracing.empty()}, {"angle_principal_axes", angle_axes_given},
        {"diagonal_wind_factor", diagonal_given}, {"pole_wall", pole_wall != 0.0}, {"pole_sides", pole_sides != 0},
        {"pole_bend_radius", pole_bend_radius != 0.0}, {"steel_temperature", steel_temperature != Real(20.0)}};
    for (const auto& kv : refused) {
        if (kv.second) {
            return key + kv.first + " is not given" + with + ": the frame is generated from base_width, top_width, concrete_wall, "
                   "arm_tube, the concrete_* and the strand_* keys, and it stands on one foundation (allowable_overturning)";
        }
    }
    if (!arm_outside_shaft) { return key + "arm_outside_shaft = false is not given" + with + ": a pole's cross-arm lies outside its shaft"; }
    auto within = [] (Real v, double lo, double hi) { return std::isfinite(v) && static_cast<double>(v) >= lo * (1.0 - 1.0e-6) && static_cast<double>(v) <= hi * (1.0 + 1.0e-6); };
    if (!within(concrete_strength, 2.0e7, 1.5e8)) { return key + "concrete_strength must be in [2e7, 1.5e8]" + with + " (Pa; f'c)"; }
    if (!within(concrete_modulus, 1.0e10, 1.0e11)) { return key + "concrete_modulus must be in [1e10, 1e11]" + with + " (Pa)"; }
    if (!within(concrete_density, 1500.0, 3500.0)) { return key + "concrete_density must be in [1500, 3500] (kg/m^3)"; }
    if (concrete_wall.empty() || concrete_wall.size() > 2) {
        return key + "concrete_wall needs one value, or two" + with + ": the shaft's wall at the ground and at the cross-arm (m)";
    }
    if (!(positive(wall_base()) && positive(wall_top()) && Real(2.0) * wall_base() < base_width && Real(2.0) * wall_top() < top_width)) {
        return key + "concrete_wall must be finite, positive and under half the shaft's diameter (m; the shaft is hollow)";
    }
    const Real thinnest = std::min(wall_base(), wall_top());
    if (strand_count < 4 || strand_count > 200) { return key + "strand_count must be in [4, 200]" + with; }
    if (!within(strand_area, 1.0e-6, 1.0e-3)) { return key + "strand_area must be in [1e-6, 1e-3]" + with + " (m^2; one strand's steel)"; }
    if (!within(strand_strength, 1.0e9, 2.5e9)) { return key + "strand_strength must be in [1e9, 2.5e9]" + with + " (Pa; the strands' breaking stress)"; }
    if (!(positive(strand_prestress) && strand_prestress <= Real(0.8) * strand_strength)) {
        return key + "strand_prestress must be positive and at most 0.8 strand_strength" + with + " (Pa; the effective stress after losses)";
    }
    if (!(positive(strand_depth) && strand_depth < thinnest)) {
        return key + "strand_depth must be positive and under the wall's thickness" + with + " (m; from the outer face to the strands' centres)";
    }
    if (!(std::isfinite(concrete_emissivity) && concrete_emissivity > 0.0 && concrete_emissivity <= 1.0)) { return key + "concrete_emissivity must be in (0, 1]"; }
    if (concrete_cells < 10 || concrete_cells > 200) { return key + "concrete_cells must be in [10, 200] (rings through the wall)"; }
    if (!(std::isfinite(spall_depth) && spall_depth >= 0.0 && spall_depth <= Real(0.8) * thinnest)) {
        return key + "spall_depth must be in [0, 0.8 times the thinnest wall] (m; 0: no spalling)";
    }
    if (spall_depth > 0.0 && spall_temperature == 0.0) {
        return key + "spall_temperature must be given with " + key + "spall_depth (C; the outer face's temperature at which it falls off)";
    }
    if (spall_depth == 0.0 && spall_temperature != 0.0) { return key + "spall_temperature needs " + key + "spall_depth (m; the depth that falls off)"; }
    if (spall_depth > 0.0 && !within(spall_temperature, 100.0, 1000.0)) { return key + "spall_temperature must be in [100, 1000] (C)"; }
    if (arm_tube.size() != 2) { return key + "arm_tube needs two values" + with + ", the round steel cross-arm's outside diameter and wall thickness (m)"; }
    if (!non_negative(yield_strength)) { return key + "yield_strength must be finite and >= 0 (Pa; the cross-arm's steel; 0: 3.45e8)"; }
    {
        const PoleSection s{static_cast<double>(arm_tube[0]), static_cast<double>(arm_tube[1]), 0, 0.0};
        const std::string err = s.validate(key + "arm_tube");
        if (!err.empty()) { return err; }
        if (!pole_within_equations(s, static_cast<double>(yield()), pole_steel_modulus)) {
            return key + "arm_tube's wall is too thin for its diameter: ASCE/SEI 48-19's equations cover a round tube up to D/t = 0.414 E/Fy";
        }
    }
    if (!(arm_tube[0] <= top_width)) { return key + "arm_tube's diameter must be at most top_width, the shaft it is fixed to (m)"; }
    if (!(positive(arm_length) && arm_length > top_width)) {
        return key + "arm_length must be finite and exceed top_width (m; the cross-arm from tip to tip, through the shaft)";
    }
    if (!non_negative(peak)) { return key + "peak must be finite and >= 0 (m)"; }
    if (!non_negative(drag_coefficient)) { return key + "drag_coefficient must be finite and >= 0 (0: 1, a round shaft)"; }
    if (segments < 1 || segments > 200) { return key + "segments must be in [1, 200]" + with + " (the shaft's beam elements up to the cross-arm)"; }
    if (static_cast<double>(base_width - top_width) > 0.3 * static_cast<double>(top_width) * segments) {
        return key + "segments = " + std::to_string(segments) + " is too few for the shaft's taper" + with + ": the shaft is stepped, "
               "one section per segment, and (base_width - top_width) / segments must be at most 0.3 top_width";
    }
    if (!std::isfinite(epsilon)) { return key + "epsilon must be finite"; }
    if (epsilon_given && !(epsilon > 0.0)) {
        return key + "epsilon must be positive (in units of the anchor level's dx; not given: conductors.epsilon)";
    }
    if (!(damping_ratio > 0.0 && damping_ratio < 1.0)) {
        return key + "damping_ratio must be in (0, 1) for a frame (fraction of critical): without structural damping the "
                     "members' drag makes its higher modes grow";
    }
    if (!non_negative(allowable_overturning)) { return key + "allowable_overturning must be finite and >= 0 (N m; 0: not checked)"; }
    return std::string();
}

std::string TowerType::wood_key_given () const
{
    const std::pair<const char*, bool> keys[] = {
        {"wood_strength", wood_strength != 0.0}, {"wood_modulus", wood_modulus != 0.0}, {"wood_shear_modulus", wood_shear_modulus != 0.0},
        {"wood_density", wood_density != 0.0}, {"arm_timber", !arm_timber.empty()}, {"arm_strength", arm_strength != 0.0},
        {"char_rate", char_rate_given}, {"char_onset_flux", char_onset_flux != 0.0},
        {"zero_strength_layer", zero_strength_layer_given}, {"zero_strength_time", zero_strength_time_given}};
    for (const auto& kv : keys) { if (kv.second) { return kv.first; } }
    return std::string();
}

std::string TowerType::h_frame_key_given () const
{
    const std::pair<const char*, bool> keys[] = {
        {"pole_spacing", pole_spacing_given || pole_spacing != 0.0}, {"x_brace", !x_brace.empty()}, {"brace_timber", !brace_timber.empty()},
        {"brace_capacity", brace_capacity_given}};
    for (const auto& kv : keys) { if (kv.second) { return kv.first; } }
    return std::string();
}

std::string TowerType::validate_wood () const
{
    const std::string key = "conductors." + name + ".";
    const std::string wood = " with " + key + "structure = " + structure;
    const bool hf = is_h_frame();
    if (!positive(base_width)) { return key + "base_width must be finite and positive (m; a wood pole's diameter at the ground)"; }
    if (!(positive(top_width) && top_width <= base_width)) {
        return key + "top_width must be finite, positive and at most base_width (m; a wood pole's diameter at the cross-arm)";
    }
    // the keys of a lattice tower, of a tower on four footings, of a tower that moves in one mode and of a steel pole
    const std::pair<const char*, bool> refused[] = {
        {"solidity", solidity != 0.0}, {"arm_depth", arm_depth != 0.0}, {"weight", weight != 0.0}, {"leg_spacing", leg_spacing != 0.0},
        {"allowable_uplift", !hf && allowable_uplift != 0.0}, {"allowable_compression", !hf && allowable_compression != 0.0},
        {"frequency", frequency_given || frequency != 0.0}, {"foundation_rotational_stiffness", foundation_rotational_stiffness != 0.0},
        {"foundation_lateral_stiffness", foundation_lateral_stiffness != 0.0}, {"frame_file", !frame_file.empty()},
        {"member_file", !member_file.empty()}, {"frame_panels", frame_panels != 0}, {"leg_angle", !leg_angle.empty()},
        {"brace_angle", !brace_angle.empty()}, {"bracing", !bracing.empty()}, {"angle_principal_axes", angle_axes_given},
        {"diagonal_wind_factor", diagonal_given}, {"pole_wall", pole_wall != 0.0}, {"pole_sides", pole_sides != 0},
        {"pole_bend_radius", pole_bend_radius != 0.0}, {"arm_tube", !arm_tube.empty()}, {"yield_strength", yield_strength != 0.0},
        {"steel_temperature", steel_temperature != Real(20.0)}};
    for (const auto& kv : refused) {
        if (kv.second) {
            return key + kv.first + " is not given" + wood + ": the frame is generated from base_width, top_width, "
                   "arm_timber and the wood_* keys, and " +
                   (hf ? "each pole stands on its own foundation (allowable_uplift, allowable_compression, allowable_overturning)"
                       : "it stands on one foundation (allowable_overturning)");
        }
    }
    if (!arm_outside_shaft) { return key + "arm_outside_shaft = false is not given" + wood + ": a pole's cross-arm lies outside its shaft"; }
    if (!positive(wood_strength)) { return key + "wood_strength must be finite and positive" + wood + " (Pa; the shaft's modulus of rupture)"; }
    if (!positive(wood_modulus)) { return key + "wood_modulus must be finite and positive" + wood + " (Pa; the wood's modulus of elasticity)"; }
    if (!positive(wood_density)) { return key + "wood_density must be finite and positive" + wood + " (kg/m^3)"; }
    if (!non_negative(wood_shear_modulus)) { return key + "wood_shear_modulus must be finite and >= 0 (Pa; 0: wood_modulus / 16)"; }
    if (!non_negative(arm_strength)) { return key + "arm_strength must be finite and >= 0 (Pa; 0: wood_strength)"; }
    if (arm_timber.size() != 2) {
        return key + "arm_timber needs two values" + wood + ", the cross-arm's horizontal width and vertical depth (m)";
    }
    if (!(positive(arm_timber[0]) && positive(arm_timber[1]))) { return key + "arm_timber's width and depth must be finite and positive (m)"; }
    if (!(positive(arm_length) && arm_length > top_width)) {
        return key + "arm_length must be finite and exceed top_width (m; the cross-arm from tip to tip, through the shaft)";
    }
    if (hf) {
        if (!(positive(pole_spacing) && pole_spacing > base_width)) {
            return key + "pole_spacing must be finite and exceed base_width" + wood + " (m; the poles' axes apart)";
        }
        if (!(arm_length > pole_spacing + top_width)) {
            return key + "arm_length must exceed pole_spacing + top_width" + wood + " (m; the cross-arm runs past both poles)";
        }
        if (!non_negative(allowable_uplift)) { return key + "allowable_uplift must be finite and >= 0 (N; 0: not checked)"; }
        if (!non_negative(allowable_compression)) { return key + "allowable_compression must be finite and >= 0 (N; 0: not checked)"; }
        if (!(std::isfinite(brace_capacity) && brace_capacity >= Real(0.0) && brace_capacity <= Real(1.0e7))) {
            return key + "brace_capacity must be in [0, 1e7] (N; the load a brace's hardware holds; 0: not checked)";
        }
        if (x_brace.empty()) {
            if (!brace_timber.empty()) { return key + "brace_timber needs " + key + "x_brace (the heights where the X-brace meets the poles)"; }
            if (brace_capacity_given) { return key + "brace_capacity needs " + key + "x_brace (the heights where the X-brace meets the poles)"; }
        } else {
            if (x_brace.size() != 2) { return key + "x_brace needs two values" + wood + ", the heights of the X-brace's foot and head above the base (m)"; }
            if (!(positive(x_brace[0]) && std::isfinite(x_brace[1]) && x_brace[1] - x_brace[0] >= Real(0.05))) {
                return key + "x_brace's heights must be positive, the head at least 0.05 m above the foot (m above the base)";
            }
            if (brace_timber.size() != 2) {
                return key + "brace_timber needs two values with " + key + "x_brace, a timber's width along the line and its depth in the poles' plane (m)";
            }
            if (!(positive(brace_timber[0]) && positive(brace_timber[1]))) { return key + "brace_timber's width and depth must be finite and positive (m)"; }
        }
    } else {
        const std::string given = h_frame_key_given();
        if (!given.empty()) { return key + given + " needs " + key + "structure = wood_h_frame (two wood poles under one cross-arm)"; }
    }
    if (!non_negative(peak)) { return key + "peak must be finite and >= 0 (m)"; }
    if (!non_negative(drag_coefficient)) { return key + "drag_coefficient must be finite and >= 0 (0: 1, a round shaft)"; }
    if (segments < 1 || segments > 200) { return key + "segments must be in [1, 200]" + wood + " (the shaft's beam elements up to the cross-arm)"; }
    // each beam has one section, as a steel pole's: the same limit on the step of the diameter
    if (static_cast<double>(base_width - top_width) > 0.3 * static_cast<double>(top_width) * segments) {
        return key + "segments = " + std::to_string(segments) + " is too few for the shaft's taper" + wood + ": the shaft is stepped, "
               "one section per segment, and (base_width - top_width) / segments must be at most 0.3 top_width; give at least " +
               std::to_string(static_cast<int>(std::ceil(static_cast<double>(base_width - top_width) / (0.3 * static_cast<double>(top_width)) - 1.0e-9))) +
               " segments";
    }
    if (!std::isfinite(epsilon)) { return key + "epsilon must be finite"; }
    if (epsilon_given && !(epsilon > 0.0)) {
        return key + "epsilon must be positive (in units of the anchor level's dx; not given: conductors.epsilon)";
    }
    if (!(damping_ratio > 0.0 && damping_ratio < 1.0)) {
        return key + "damping_ratio must be in (0, 1) for a frame (fraction of critical): without structural damping the "
                     "members' drag makes its higher modes grow";
    }
    if (!non_negative(allowable_overturning)) { return key + "allowable_overturning must be finite and >= 0 (N m; 0: not checked)"; }
    if (!(std::isfinite(char_rate) && char_rate > 0.0 && char_rate <= 3.0)) {
        return key + "char_rate must be in (0, 3] (mm/min; the one-dimensional char rate, 0.65 for softwood under the standard fire)";
    }
    if (!(char_onset_flux == 0.0 || (std::isfinite(char_onset_flux) && char_onset_flux >= 1000.0 && char_onset_flux <= 2.0e5))) {
        return key + "char_onset_flux must be in [1000, 200000] (W/m^2, not kW/m^2; the fire irradiance from which the wood chars)";
    }
    if (!(std::isfinite(zero_strength_layer) && zero_strength_layer >= Real(0.0) && zero_strength_layer <= Real(0.05))) {
        return key + "zero_strength_layer must be in [0, 0.05] (m; 0.007, or 0.010 with zero_strength_time = 0)";
    }
    if (!(std::isfinite(zero_strength_time) && zero_strength_time >= 0.0 && zero_strength_time <= 7200.0)) {
        return key + "zero_strength_time must be in [0, 7200] (s; 0: the whole zero_strength_layer once a face has charred)";
    }
    return std::string();
}

std::string TowerType::validate () const
{
    const std::string key = "conductors." + name + ".";
    if (!structure.empty() && structure != "lattice" && structure != "pole" && structure != "concrete_pole" && structure != "wood_pole" && structure != "wood_h_frame") {
        return key + "structure must be lattice, pole, concrete_pole, wood_pole or wood_h_frame, not '" + structure + "'";
    }
    if (!is_concrete()) {
        const std::string given = concrete_key_given();
        if (!given.empty()) { return key + given + " needs " + key + "structure = concrete_pole (a prestressed concrete pole)"; }
    }
    if (is_wood()) { return validate_wood(); }
    {
        const std::string given = wood_key_given();
        if (!given.empty()) { return key + given + " needs " + key + "structure = wood_pole or wood_h_frame (solid wood poles)"; }
        const std::string hgiven = h_frame_key_given();
        if (!hgiven.empty()) { return key + hgiven + " needs " + key + "structure = wood_h_frame (two wood poles under one cross-arm)"; }
    }
    if (is_concrete()) { return validate_concrete(); }
    if (is_pole()) { return validate_pole(); }
    {
        // a pole's keys on a lattice tower
        const std::pair<const char*, bool> pole_keys[] = {
            {"pole_wall", pole_wall != 0.0}, {"pole_sides", pole_sides != 0}, {"pole_bend_radius", pole_bend_radius != 0.0},
            {"arm_tube", !arm_tube.empty()}, {"allowable_overturning", allowable_overturning != 0.0}};
        for (const auto& kv : pole_keys) {
            if (kv.second) { return key + kv.first + " needs " + key + "structure = pole (a tubular pole on one foundation)"; }
        }
    }
    if (!positive(base_width)) { return key + "base_width must be finite and positive (m)"; }
    if (!(positive(top_width) && top_width <= base_width)) { return key + "top_width must be finite, positive and at most base_width (m)"; }
    if (!(solidity > 0.0 && solidity < 1.0)) { return key + "solidity must be in (0, 1): the members' area over a face's outline"; }
    if (!positive(arm_length)) { return key + "arm_length must be finite and positive (m)"; }
    if (arm_outside_shaft && !(arm_length > top_width)) {
        // the least it can be: each tower also needs it longer than the shaft is wide at the middle of the arm's face
        return key + "arm_length must exceed top_width for " + key + "arm_outside_shaft (the cross-arm's drag outside the "
                     "shaft); set " + key + "arm_outside_shaft = false for a cross-arm within the shaft's width";
    }
    if (!non_negative(arm_depth)) { return key + "arm_depth must be finite and >= 0 (m; 0: top_width)"; }
    if (!non_negative(peak)) { return key + "peak must be finite and >= 0 (m)"; }
    if (!non_negative(drag_coefficient)) { return key + "drag_coefficient must be finite and >= 0 (0: from the solidity)"; }
    if (segments < 1) { return key + "segments must be >= 1"; }
    if (!std::isfinite(epsilon)) { return key + "epsilon must be finite"; }
    if (epsilon_given && !(epsilon > 0.0)) {
        return key + "epsilon must be positive (in units of the anchor level's dx; not given: conductors.epsilon)";
    }
    if (!non_negative(weight)) { return key + "weight must be finite and >= 0 (N)"; }
    if (!non_negative(leg_spacing)) { return key + "leg_spacing must be finite and >= 0 (m; 0: base_width)"; }
    if (!non_negative(allowable_uplift)) { return key + "allowable_uplift must be finite and >= 0 (N; 0: not checked)"; }
    if (!non_negative(allowable_compression)) { return key + "allowable_compression must be finite and >= 0 (N; 0: not checked)"; }
    if (!non_negative(frequency)) { return key + "frequency must be finite and >= 0 (Hz; 0: the tower stands still)"; }
    if (frame_panels < 0 || frame_panels > 200) { return key + "frame_panels must be in [0, 200] (0: no generated frame)"; }
    if (!frame_file.empty() && frame_panels > 0) {
        return key + "frame_file and " + key + "frame_panels both give the tower's frame; give one";
    }
    if (has_frame()) {
        // the frame model gives the stiffness, the mass and the footings
        const std::string source = key + (frame_file.empty() ? "frame_panels" : "frame_file");
        const std::pair<const char*, Real> from_frame[] = {
            {"frequency", frequency}, {"weight", weight}, {"foundation_rotational_stiffness", foundation_rotational_stiffness},
            {"foundation_lateral_stiffness", foundation_lateral_stiffness}};
        for (const auto& kv : from_frame) {
            if (kv.second != 0.0) {
                return key + kv.first + " is not given with " + source + ": the frame model sets the tower's stiffness, "
                       "mass and footings";
            }
        }
    }
    if (!member_file.empty() && frame_file.empty()) {
        return key + "member_file needs " + key + "frame_file, whose members it describes (a generated frame has its own)";
    }
    const std::pair<const char*, const std::vector<Real>*> angles[] = {{"leg_angle", &leg_angle}, {"brace_angle", &brace_angle}};
    for (const auto& kv : angles) {
        const std::vector<Real>& a = *kv.second;
        if (frame_panels == 0) {
            if (!a.empty()) { return key + kv.first + " needs " + key + "frame_panels, the frame it sizes"; }
            continue;
        }
        if (a.size() != 2 || !positive(a[0]) || !positive(a[1]) || !(a[1] < a[0])) {
            return key + kv.first + " needs two values, the equal-leg angle's leg width and thickness (m), with 0 < thickness < width";
        }
    }
    if (frame_panels == 0 && !bracing.empty()) { return key + "bracing needs " + key + "frame_panels, the frame it braces"; }
    if (!bracing.empty() && bracing != "crossed" && bracing != "single") {
        return key + "bracing must be crossed or single, not '" + bracing + "'";
    }
    if (!non_negative(yield_strength)) { return key + "yield_strength must be finite and >= 0 (Pa; 0: 3.45e8)"; }
    if (frame_panels == 0 && yield_strength != 0.0) {
        return key + "yield_strength needs " + key + "frame_panels (the members of frame_file take theirs from member_file)";
    }
    if (!(std::isfinite(steel_temperature) && steel_temperature > -273.15 && steel_temperature < 1200.0)) {
        return key + "steel_temperature must be above -273.15 and below 1200 (C): the steel keeps no stiffness at 1200 C";
    }
    if (steel_temperature != 20.0 && !has_frame()) {
        return key + "steel_temperature needs a frame model (" + key + "frame_file or " + key + "frame_panels), whose steel it heats";
    }
    if (frequency > 0.0 && !(weight > 0.0)) { return key + "frequency needs the tower's weight (N), which sets its mass"; }
    if (!(damping_ratio >= 0.0 && damping_ratio < 1.0)) { return key + "damping_ratio must be in [0, 1) (fraction of critical)"; }
    if (!non_negative(foundation_rotational_stiffness)) {
        return key + "foundation_rotational_stiffness must be finite and >= 0 (N m/rad; 0: rigid)";
    }
    if (!non_negative(foundation_lateral_stiffness)) { return key + "foundation_lateral_stiffness must be finite and >= 0 (N/m; 0: rigid)"; }
    if (!moves() && !frequency_given) {
        // a tower that stands still has no motion for these to act on (with frequency = 0 given, a warning:
        // unused_on_a_still_tower)
        if (damping_given) { return key + "damping_ratio needs a tower that moves: " + key + "frequency, frame_file or frame_panels"; }
        const std::pair<const char*, bool> footing[] = {
            {"foundation_rotational_stiffness", foundation_rotational_stiffness != 0.0},
            {"foundation_lateral_stiffness", foundation_lateral_stiffness != 0.0}};
        for (const auto& kv : footing) {
            // a frame's supports are its footings: only a one-mode tower takes these
            if (kv.second) { return key + kv.first + " needs a tower that moves in one mode: " + key + "frequency"; }
        }
    }
    if (has_frame() && !(damping_ratio > 0.0)) {
        // the members' drag is held from the start of each coupling step and handed to Newmark's method at its
        // end: a damping force one step late, which an undamped frame's higher modes (from 6.4 times the first
        // natural frequency at 20 coupling steps a period) grow under
        return key + "damping_ratio must be positive for a frame (frame_file or frame_panels): without structural "
                     "damping the members' drag makes its higher modes grow";
    }
    if (has_frame() && leg_spacing != 0.0) {
        return key + "leg_spacing is not given with a frame: the frame's supports are its footings";
    }
    if (angle_axes_given && frame_panels == 0) {
        return key + "angle_principal_axes needs " + key + "frame_panels (a generated frame; a frame_file sets each member's MSpin)";
    }
    return std::string();
}

std::string TowerType::unused_on_a_still_tower () const
{
    if (moves() || !frequency_given) { return std::string(); }
    std::string keys;
    auto add = [&] (const char* k) { keys += (keys.empty() ? "" : ", ") + std::string(k); };
    if (damping_given) { add("damping_ratio"); }
    if (foundation_rotational_stiffness != 0.0) { add("foundation_rotational_stiffness"); }
    if (foundation_lateral_stiffness != 0.0) { add("foundation_lateral_stiffness"); }
    if (keys.empty()) { return keys; }
    return "conductors." + name + ": " + keys + " not used: frequency = 0 and no frame, so the tower stands still";
}

} // namespace erf_towers
