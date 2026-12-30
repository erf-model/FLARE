// Fire behavior diagnostics: Byram fireline intensity and flame length.
//
// Byram (1959) fireline intensity:
//   I_B [kW/m] = h_fuel [kJ/kg] * w_a [kg/m²] * ros [m/s]
//   with w_a the fuel available to the flaming front, the cell's initial
//   load, on every burning cell (phi < 0 with fuel left). Until 2026-10 the
//   code used the fuel consumed so far, w0 - w(t), which is zero on the cell
//   the front has just reached and largest on burned-out cells, so the crown
//   criterion could only trigger behind the front and the exposure peak
//   recorded the burnout; that form is kept as the heat-release diagnostic
//   fire_heat_release (compute_heat_release_kW_per_m).
//   A crowned cell adds the canopy term h_crown w_canopy R_crown while its canopy
//   burns (compute_crown_fireline_intensity_kW_per_m).
//
// Byram (1959) flame length:
//   L [m] = 0.0775 * I_B^0.46    (I_B in kW/m), the SI form of
//   L [ft] = 0.45 * I_B^0.46 with I_B in BTU/ft/s
//
// References:
//   Byram, G.M. (1959). Combustion of forest fuels. In: Forest Fire:
//     Control and Use, pp. 61-89.

#ifndef ERF_FIRE_DIAGNOSTICS_H
#define ERF_FIRE_DIAGNOSTICS_H

#include <AMReX_MultiFab.H>
#include <ERF_FuelModels.H>
#include <cmath>
#include <string>

/// Share of the initial load below which a burned cell counts as out (no front there)
inline constexpr amrex::Real FIRE_BURNED_OUT_FRACTION = 0.01;

/**
 * @brief Compute Byram (1959) fireline intensity [kW/m].
 *
 * I_B = h_fuel_kJ_per_kg * w_avail * ros
 *
 * with w_avail the load the front consumes, the cell's initial load, on every
 * burning cell: phi < 0 with more than FIRE_BURNED_OUT_FRACTION of that load
 * left. Returns 0 for unburned cells (phi >= 0), burned-out cells and a zero
 * rate. This is the intensity the crown criterion, the exposure peak, the
 * structure ignition rule, the flame diagnostics and the Albini launch all read.
 *
 * @param[in] phi                  Level-set field value (burned if < 0)
 * @param[in] ros                  Rate of spread [m/s]
 * @param[in] fuel_load_initial    Initial fuel load [kg/m²] (w_avail)
 * @param[in] fuel_load_remain     Remaining fuel load [kg/m²]
 * @param[in] h_fuel_kJ_per_kg     Heat content [kJ/kg]
 * @return Byram fireline intensity [kW/m], non-negative
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real compute_fireline_intensity_kW_per_m(
    amrex::Real phi,
    amrex::Real ros,
    amrex::Real fuel_load_initial,
    amrex::Real fuel_load_remain,
    amrex::Real h_fuel_kJ_per_kg) noexcept
{
    // Only burning cells carry a fireline: burned, with fuel left, spreading
    if (phi >= 0.0) return 0.0;
    if (fuel_load_initial <= 0.0 || ros <= 0.0) return 0.0;
    if (fuel_load_remain <= FIRE_BURNED_OUT_FRACTION * fuel_load_initial) return 0.0;

    // I_B = h * w_avail * ros
    const amrex::Real I_B = h_fuel_kJ_per_kg * fuel_load_initial * ros;
    return amrex::max(amrex::Real(0.0), I_B);
}

/**
 * @brief Canopy part of the Byram fireline intensity of a crowned cell [kW/m].
 *
 * I_canopy = h_crown * w_canopy * R_crown
 *
 * with R_crown the cell's active crown rate, the rate its canopy heat release
 * uses (it is also the cell's rate of spread, except under
 * erf.fire.crown.use_passive_blend in a crowned cell whose surface intensity
 * has fallen below the criterion), and w_canopy the canopy load the crown
 * fire consumes (the initial load,
 * canopy bulk density times canopy depth), on every burned cell that has
 * crowned and still has more than FIRE_BURNED_OUT_FRACTION of that load left:
 * the same rule as the surface term, and the same cells that release crown
 * heat. Byram's intensity is the heat of all fuel the front consumes per unit
 * length of front and time, so the fireline intensity of a crowned cell is the
 * surface term plus this one. Until December 2026 the canopy term was left
 * out, although the rate in it was the crown rate: flame length, flame
 * temperature and tilt, the exposure peak and the ember launch saw the
 * surface fuel only.
 *
 * @param[in] phi                 Level-set field value (burned if < 0)
 * @param[in] crown_ros           Active crown rate of spread [m/s]
 * @param[in] crown_active        Crown activation flag (>= 0.5 crowned)
 * @param[in] crown_load_initial  Initial canopy load [kg/m²]
 * @param[in] crown_load_remain   Remaining canopy load [kg/m²]
 * @param[in] h_crown_kJ_per_kg   Canopy heat content [kJ/kg]
 * @return Canopy fireline intensity [kW/m], non-negative
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real compute_crown_fireline_intensity_kW_per_m(
    amrex::Real phi,
    amrex::Real crown_ros,
    amrex::Real crown_active,
    amrex::Real crown_load_initial,
    amrex::Real crown_load_remain,
    amrex::Real h_crown_kJ_per_kg) noexcept
{
    if (phi >= amrex::Real(0.0) || crown_active < amrex::Real(0.5)) return amrex::Real(0.0);
    if (crown_load_initial <= amrex::Real(0.0) || crown_ros <= amrex::Real(0.0)) return amrex::Real(0.0);
    if (crown_load_remain <= FIRE_BURNED_OUT_FRACTION * crown_load_initial) return amrex::Real(0.0);
    return amrex::max(amrex::Real(0.0), h_crown_kJ_per_kg * crown_load_initial * crown_ros);
}

/**
 * @brief Heat-release diagnostic [kW/m]: h (w0 - w) R, the form the fireline
 *        intensity took until 2026-10
 *
 * Zero where the front has just arrived, h w0 R once the cell is burned out
 * wherever the wind still gives it a rate; kept as a plotfile diagnostic
 * (fire_heat_release) so earlier results can be read against it.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real compute_heat_release_kW_per_m(
    amrex::Real phi,
    amrex::Real ros,
    amrex::Real fuel_load_initial,
    amrex::Real fuel_load_remain,
    amrex::Real h_fuel_kJ_per_kg) noexcept
{
    if (phi >= 0.0) return 0.0;
    const amrex::Real w_consumed = fuel_load_initial - fuel_load_remain;
    if (w_consumed <= 0.0 || ros <= 0.0) return 0.0;
    return amrex::max(amrex::Real(0.0), h_fuel_kJ_per_kg * w_consumed * ros);
}

/**
 * @brief Compute Byram (1959) flame length [m].
 *
 * L = 0.0775 * I_B^0.46  (I_B in kW/m)
 *
 * Returns 0 for I_B <= 0.
 *
 * @param[in] I_B_kW_per_m    Byram fireline intensity [kW/m]
 * @return Flame length [m], non-negative
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real compute_flame_length_m(amrex::Real I_B_kW_per_m) noexcept
{
    if (I_B_kW_per_m <= 0.0) return 0.0;

    // Byram (1959): L = 0.0775 * I_B^0.46 (0.45 I_B^0.46 in ft and BTU/ft/s)
    amrex::Real L = 0.0775 * std::pow(I_B_kW_per_m, 0.46);
    return amrex::max(static_cast<amrex::Real>(0.0), static_cast<amrex::Real>(L));
}

/**
 * @brief Fill fireline_intensity [kW/m], flame_length [m] and, when given, the
 *        heat-release diagnostic [kW/m].
 *
 * Reads phi, ros, fuel_load_remain from fire layer fields.
 * Computes Byram fireline intensity and Byram flame length for each cell.
 *
 * fuel_load_initial is the initial total fuel load for the fuel model [kg/m²].
 * h_fuel_kJ_per_kg = fp.heat_content [BTU/lb] * 2.326  (1 BTU/lb = 2.326 kJ/kg)
 *
 * With a per-cell fuel map both of those come from the cell's own model rather
 * than from erf.fire.fuel_model_id: the heat content whenever the map exists,
 * and the initial load under erf.fire.fuel_map.load_from_map, which is what
 * started each cell off. The intensity is h w_initial R on every burning
 * cell, and the heat release h (w_initial - w_remain) R; with load_from_map
 * off every cell started at the uniform load, which is then the right
 * w_initial for both.
 *
 * This is a local operation: no MPI communication required.
 *
 * @param[out] fireline_intensity  Byram fireline intensity [kW/m]
 * @param[out] flame_length        Byram (1959) flame length [m]
 * @param[in] fire_phi             Level-set field
 * @param[in] fire_ros             Rate of spread [m/s]
 * @param[in] fire_fuel_load       Remaining fuel load [kg/m²]
 * @param[in] fuel_load_initial_kg_m2  Initial fuel load [kg/m²], used where the
 *                                 initial load is not per cell
 * @param[in] h_fuel_kJ_per_kg     Heat content [kJ/kg], used where the fuel is uniform
 * @param[in] fuel_model_mf        Optional per-cell fuel model codes (nullptr = uniform)
 * @param[in] fuel_set             Fuel model set of the map's codes (ERF_FuelModels.H)
 * @param[in] M_live               Live herbaceous moisture for the Scott-Burgan curing transfer
 * @param[in] fp_tbl               Device fuel properties by slot, so the deck-defined
 *                                 models of ERF_CustomFuel.H carry their own load and
 *                                 heat content; nullptr reads the published sets only
 * @param[in] fp_tbl_size          Entries in fp_tbl
 * @param[in] load_from_map        Each cell started with its own model's load
 *                                 (erf.fire.fuel_map.load_from_map), so take the
 *                                 initial load from the slot table rather than
 *                                 from fuel_load_initial_kg_m2
 * @param[in] sb40                 Whether the Scott-Burgan codes are active, so the
 *                                 non-burnable ones carry no initial load, exactly
 *                                 as fill_fuel_load_from_map() started them
 * @param[out] heat_release        Optional h (w_initial - w_remain) R diagnostic [kW/m]
 */
inline void fill_fire_diagnostics(
    amrex::MultiFab& fireline_intensity,
    amrex::MultiFab& flame_length,
    const amrex::MultiFab& fire_phi,
    const amrex::MultiFab& fire_ros,
    const amrex::MultiFab& fire_fuel_load,
    amrex::Real fuel_load_initial_kg_m2,
    amrex::Real h_fuel_kJ_per_kg,
    const amrex::MultiFab* fuel_model_mf = nullptr,
    int fuel_set = 0,
    amrex::Real M_live = -1.0,
    const FuelModelParams* fp_tbl = nullptr,
    int fp_tbl_size = 0,
    bool load_from_map = false,
    bool sb40 = false,
    amrex::MultiFab* heat_release = nullptr)
{
    using namespace amrex;

    // The initial load is only per cell where the map gave each cell one; with
    // load_from_map off every cell was started at the uniform load and that
    // scalar is the right one.
    const bool w0_per_cell = (fuel_model_mf != nullptr) && load_from_map;
    const bool has_hr = (heat_release != nullptr);

    for (MFIter mfi(fire_phi); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();

        auto const phi_arr = fire_phi.const_array(mfi);
        auto const ros_arr = fire_ros.const_array(mfi);
        auto const fuel_arr = fire_fuel_load.const_array(mfi);
        auto I_B_arr = fireline_intensity.array(mfi);
        auto L_arr = flame_length.array(mfi);
        // aliased to the intensity when no heat-release field is given; never written then
        auto HR_arr = has_hr ? heat_release->array(mfi) : fireline_intensity.array(mfi);

        if (fuel_model_mf != nullptr) {
            auto const fuel_code_arr = fuel_model_mf->const_array(mfi);

            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(const IntVect& iv) {
                int i = iv[0], j = iv[1], k = iv[2];

                Real phi_val = phi_arr(i, j, k);
                Real ros_val = ros_arr(i, j, k);
                Real w_remain = fuel_arr(i, j, k);

                const int fuel_code = static_cast<int>(fuel_code_arr(i, j, k) + 0.5_rt);
                const FuelModelParams fp_cell =
                    fuel_params_at_code(fuel_code, fuel_set, M_live, fp_tbl, fp_tbl_size);

                // The same expression fill_fuel_load_from_map() started the
                // field with, so w_initial - w_remain is a real consumption.
                Real w_initial = fuel_load_initial_kg_m2;
                if (w0_per_cell) {
                    w_initial = (sb40 && sb40_nonburnable(fuel_code))
                              ? Real(0.0) : fuel_total_load_kg_m2(fp_cell);
                }
                const Real h_cell = fp_cell.heat_content * 2.326_rt;

                Real I_B = compute_fireline_intensity_kW_per_m(
                    phi_val, ros_val, w_initial, w_remain, h_cell);
                I_B_arr(i, j, k) = I_B;
                if (has_hr) {
                    HR_arr(i, j, k) = compute_heat_release_kW_per_m(phi_val, ros_val, w_initial, w_remain, h_cell);
                }

                Real L = compute_flame_length_m(I_B);
                L_arr(i, j, k) = L;
            });
        } else {
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(const IntVect& iv) {
                int i = iv[0], j = iv[1], k = iv[2];

                Real phi_val = phi_arr(i, j, k);
                Real ros_val = ros_arr(i, j, k);
                Real w_remain = fuel_arr(i, j, k);

                // Compute Byram fireline intensity
                Real I_B = compute_fireline_intensity_kW_per_m(
                    phi_val, ros_val, fuel_load_initial_kg_m2, w_remain, h_fuel_kJ_per_kg);
                I_B_arr(i, j, k) = I_B;
                if (has_hr) {
                    HR_arr(i, j, k) = compute_heat_release_kW_per_m(phi_val, ros_val, fuel_load_initial_kg_m2,
                                                                    w_remain, h_fuel_kJ_per_kg);
                }

                // Byram (1959) flame length from the Byram intensity
                Real L = compute_flame_length_m(I_B);
                L_arr(i, j, k) = L;
            });
        }
    }
}

/**
 * @brief Add the canopy term to the fireline intensity of crowned cells and
 *        recompute their flame length from the total.
 *
 * Call after fill_fire_diagnostics() on the field every consumer reads; the
 * surface intensity the crown criterion is tested against is a separate field
 * and must not pass through here. A local operation: no ghost cell is read.
 * The crown flag is set before the front moves, so a cell the front entered
 * in this step gets its canopy term from the next step on, as it gets its
 * crown heat release. The initial canopy load must be the one the run started
 * with: a restart with another canopy depth or bulk density moves the 1 % rule.
 *
 * @param[in,out] fireline_intensity  Surface intensity on entry, surface plus canopy on return [kW/m]
 * @param[in,out] flame_length        Byram flame length of the total where the canopy adds [m]
 * @param[in]     fire_phi            Level-set field
 * @param[in]     crown_ros           Active crown rate of spread [m/s]
 * @param[in]     crown_active        Crown activation flag (>= 0.5 crowned)
 * @param[in]     crown_load          Remaining canopy load [kg/m²]
 * @param[in]     crown_load_initial_kg_m2  Initial canopy load [kg/m²]
 * @param[in]     h_crown_kJ_per_kg   Canopy heat content [kJ/kg]
 */
inline void add_crown_fireline_intensity(
    amrex::MultiFab& fireline_intensity,
    amrex::MultiFab& flame_length,
    const amrex::MultiFab& fire_phi,
    const amrex::MultiFab& crown_ros,
    const amrex::MultiFab& crown_active,
    const amrex::MultiFab& crown_load,
    amrex::Real crown_load_initial_kg_m2,
    amrex::Real h_crown_kJ_per_kg)
{
    using namespace amrex;

    for (MFIter mfi(fire_phi); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        auto const phi_arr = fire_phi.const_array(mfi);
        auto const ros_arr = crown_ros.const_array(mfi);
        auto const act_arr = crown_active.const_array(mfi);
        auto const cld_arr = crown_load.const_array(mfi);
        auto I_B_arr = fireline_intensity.array(mfi);
        auto L_arr   = flame_length.array(mfi);

        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const Real I_c = compute_crown_fireline_intensity_kW_per_m(
                phi_arr(i, j, k), ros_arr(i, j, k), act_arr(i, j, k),
                crown_load_initial_kg_m2, cld_arr(i, j, k), h_crown_kJ_per_kg);
            if (I_c > 0.0_rt) {
                I_B_arr(i, j, k) += I_c;
                L_arr(i, j, k) = compute_flame_length_m(I_B_arr(i, j, k));
            }
        });
    }
}

// Flame temperature estimation methods.
//
// Two methods are available, selected via fire_params.flame_temp_method:
//
// Method "byram_radiant":
//   Uses Byram's (1959) empirical relation between fireline intensity and
//   flame radiation temperature. Approximates the effective radiating
//   temperature of the flame column:
//     T_flame [K] = T_amb + 800.0 * (I_B / 1000.0)^0.25
//   where T_amb = 300 K (ambient), I_B is Byram fireline intensity [kW/m].
//   Reference: Byram, G.M. (1959). Combustion of forest fuels.
//     In Forest Fire: Control and Use, pp. 61-89.
//
// Method "mcalpine_heat":
//   Based on McAlpine & Xanthopoulos (1989) adiabatic flame temperature
//   from heat of combustion and stoichiometry:
//     T_flame [K] = T_amb + h_fuel [J/kg] * (1 - M_f) / (c_p_products * (1 + r_stoich))
//   where c_p_products = 1200 J/(kg·K) (specific heat of combustion products),
//   r_stoich = 6.0 (stoichiometric air-fuel ratio for cellulose), and
//   M_f is fuel moisture fraction. Clipped to T_amb + 100 < T_flame < 1500 K.
//   Reference: McAlpine, R.S. & Xanthopoulos, G. (1989). Predicted flame
//     temperature for laboratory fires burning under simulated slope and wind
//     conditions. *Int. J. Wildland Fire*, Proceedings.
//
// A third method, "nelson_emissivity", was removed in November 2026: it put the
// fireline intensity [W/m] into the Stefan-Boltzmann law as if it were a flux
// [W/m2], so every cell above 536 kW/m sat on its 1800 K clip.
//
// All methods return 0.0 at unburned cells (phi >= 0) and cells with I_B <= 0.

/**
 * @brief Byram (1959) radiant flame temperature
 *
 * T_flame [K] = T_amb + 800.0 * (I_B / 1000.0)^0.25
 *
 * @param[in] I_B_kWm    Byram fireline intensity [kW/m]
 * @param[in] T_amb      Ambient temperature [K]
 * @return Flame temperature [K], or 0 for I_B <= 0
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real compute_flame_temp_byram(amrex::Real I_B_kWm, amrex::Real T_amb) noexcept
{
    if (I_B_kWm <= 0.0) return 0.0;
    amrex::Real T_flame = T_amb + 800.0 * std::pow(I_B_kWm / 1000.0, 0.25);
    return amrex::max(static_cast<amrex::Real>(0.0), static_cast<amrex::Real>(T_flame));
}

/**
 * @brief McAlpine & Xanthopoulos (1989) adiabatic flame temperature
 *
 * T_flame [K] = T_amb + h_fuel [J/kg] * (1 - M_f) / (c_p_products * (1 + r_stoich))
 * where c_p_products = 1200 J/(kg·K), r_stoich = 6.0.
 *
 * @param[in] I_B_kWm       Byram fireline intensity [kW/m] (unused, for interface consistency)
 * @param[in] h_fuel_Jkg    Heat content of fuel [J/kg]
 * @param[in] M_f           Fuel moisture fraction
 * @param[in] T_amb         Ambient temperature [K]
 * @return Flame temperature [K], clipped to (T_amb+100, 1500)
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real compute_flame_temp_mcalpine(amrex::Real I_B_kWm, amrex::Real h_fuel_Jkg,
                                         amrex::Real M_f, amrex::Real T_amb) noexcept
{
    if (I_B_kWm <= 0.0) return 0.0;
    constexpr amrex::Real c_p_products = 1200.0;  // [J/(kg·K)]
    constexpr amrex::Real r_stoich = 6.0;         // stoichiometric air-fuel ratio
    amrex::Real rise = h_fuel_Jkg * (1.0 - M_f) / (c_p_products * (1.0 + r_stoich));
    amrex::Real T_flame = T_amb + rise;
    // Clip to physically reasonable range
    amrex::Real T_min = T_amb + 100.0;
    amrex::Real T_max = 1500.0;
    T_flame = amrex::max(T_min, amrex::min(T_flame, T_max));
    return T_flame;
}

/**
 * @brief Fill flame_temperature [K] MultiFab using the selected method
 *
 * Selects one of the two flame temperature methods and fills the output field.
 * Returns 0 at unburned cells.
 *
 * @param[out] fire_flame_temp     Flame temperature field [K]
 * @param[in]  fireline_intensity  Byram intensity [kW/m]
 * @param[in]  fire_phi            Level-set field
 * @param[in]  method              Method selection: "byram_radiant" or "mcalpine_heat"
 * @param[in]  h_fuel_Jkg          Heat content [J/kg] (for mcalpine_heat)
 * @param[in]  M_f                 Fuel moisture fraction (for mcalpine_heat)
 * @param[in]  T_amb               Ambient temperature [K]
 */
inline void fill_flame_temperature(amrex::MultiFab& fire_flame_temp,
                                    const amrex::MultiFab& fireline_intensity,
                                    const amrex::MultiFab& fire_phi,
                                    const std::string& method,
                                    amrex::Real h_fuel_Jkg,
                                    amrex::Real M_f,
                                    amrex::Real T_amb,
                                    bool fire_debug = false)
{
    using namespace amrex;

    const int method_id = (method == "mcalpine_heat") ? 1 : 0;

    for (MFIter mfi(fire_phi); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();

        auto const phi_arr = fire_phi.const_array(mfi);
        auto const I_B_arr = fireline_intensity.const_array(mfi);
        auto T_flame_arr = fire_flame_temp.array(mfi);

        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            if (phi_arr(i, j, k) >= 0.0) {
                T_flame_arr(i, j, k) = 0.0;
                return;
            }

            Real I_B = I_B_arr(i, j, k);
            Real T_flame = 0.0;

            if (method_id == 1) {
                T_flame = compute_flame_temp_mcalpine(I_B, h_fuel_Jkg, M_f, T_amb);
            } else {
                T_flame = compute_flame_temp_byram(I_B, T_amb);
            }

            T_flame_arr(i, j, k) = T_flame;
        });
    }

    if (fire_debug) {
        amrex::Real T_max = fire_flame_temp.max(0);
        //amrex::Real T_min_nonzero = 0.0;  // informational only
        amrex::Print() << "[FIRE FLAME TEMP] method=" << method
                       << "  T_flame_max=" << T_max << " K"
                       << "  T_amb=" << T_amb << " K\n";
    }
}

/**
 * @brief Compute a Balbi-style flame tilt angle diagnostic [degrees from vertical].
 *
 * Uses the local effective 2-D wind speed and the buoyancy velocity
 * v_b = (g I_B / (rho c_p T_amb))^(1/3) from the Byram fireline intensity.
 * Returns 0 for unburned or zero-intensity cells.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real compute_flame_tilt_angle_deg(
    amrex::Real I_B_kWm,
    amrex::Real wind_u,
    amrex::Real wind_v,
    amrex::Real rho_air,
    amrex::Real T_amb) noexcept
{
    if (I_B_kWm <= 0.0 || rho_air <= 0.0 || T_amb <= 0.0) {
        return 0.0;
    }

    constexpr amrex::Real g       = 9.81;
    constexpr amrex::Real pi      = 3.14159265358979323846;
    constexpr amrex::Real Cp_air  = 1005.0;

    amrex::Real wind_speed = std::sqrt(wind_u * wind_u + wind_v * wind_v);
    if (wind_speed <= 0.0) {
        return 0.0;
    }

    // Byram convective plume velocity scale
    amrex::Real I_B_Wm = I_B_kWm * 1000.0;
    amrex::Real buoyancy = std::cbrt(g * I_B_Wm / (rho_air * Cp_air * T_amb));
    // atan of the floored ratio before the early return: every unburned
    // cell has I_B = 0 and the unselected wind/0 would be speculated
    amrex::Real tilt_rad = std::atan(wind_speed / amrex::max(buoyancy, amrex::Real(1.0e-30)));
    if (buoyancy <= 0.0) {
        return 90.0;
    }

    return amrex::min(tilt_rad * 180.0 / pi, 90.0);
}

/**
 * @brief Fill flame tilt angle [degrees from vertical].
 *
 * Uses Byram fireline intensity and the local 2-component effective wind to
 * estimate a Balbi-style flame tilt angle diagnostic.
 */
inline void fill_flame_tilt_angle(
    amrex::MultiFab& fire_flame_tilt,
    const amrex::MultiFab& fireline_intensity,
    const amrex::MultiFab& fire_wind_eff,
    amrex::Real rho_air,
    amrex::Real T_amb,
    bool fire_debug = false)
{
    using namespace amrex;

    for (MFIter mfi(fire_flame_tilt); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();

        auto const I_B_arr = fireline_intensity.const_array(mfi);
        auto const wind_arr = fire_wind_eff.const_array(mfi);
        auto tilt_arr = fire_flame_tilt.array(mfi);

        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            tilt_arr(i, j, k) = compute_flame_tilt_angle_deg(
                I_B_arr(i, j, k),
                wind_arr(i, j, k, 0),
                wind_arr(i, j, k, 1),
                rho_air,
                T_amb);
        });
    }

    if (fire_debug) {
        amrex::Real tilt_max = fire_flame_tilt.max(0);
        amrex::Real tilt_mean = fire_flame_tilt.sum(0) / fire_flame_tilt.boxArray().numPts();
        amrex::Print() << "[FIRE FLAME TILT] tilt_max=" << tilt_max << " deg"
                      << "  tilt_mean=" << tilt_mean << " deg\n";
    }
}

#endif
