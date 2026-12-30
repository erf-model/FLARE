#ifndef ERF_ALBINI_SPOTTING_H
#define ERF_ALBINI_SPOTTING_H

#include <AMReX_MultiFab.H>
#include <AMReX_Geometry.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>
#include <AMReX_Gpu.H>
#include <AMReX_ccse-mpi.H>
#include <algorithm>
#include <cmath>
#include <ctime>
#include <limits>
#include <vector>
#include <random>
#include <string>
#include <memory>

#include <ERF_FireParams.H>
#include <ERF_FrozenWind.H>
#include <ERF_FireGrid.H>
#include <ERF_FuelModels.H>
#include <ERF_FireDiagnostics.H>
#include <ERF_ScottSpottingTable.H>
#include <ERF_HostFabView.H>


/**
 * @file ERF_AlbiniSpotting.H
 * @brief Albini (1983) stochastic firebrand spotting model.
 *
 * Implements the lofting height, stochastic launch, forward-Euler trajectory
 * integration, and phi-negative stamping for ember spotting.
 *
 * Key references:
 *   Albini, F.A. (1983). "Potential spotting distance from wind-driven surface fires."
 *   USDA Forest Service Research Paper INT-309.
 *
 * Ported from: wildfire_levelset/src/albini_spotting.H
 * Changes from source:
 *   - InputParameters::AlbiniSpottingParams → FireParams::SpottingParams
 *   - the launch intensity is the fire layer's own Byram intensity field
 *     (h w0 R with the cell's own fuel, ERF_FireDiagnostics.H), not a second
 *     formula on the uniform fuel; the Scott distance cap and the re-entry
 *     fraction are the landing cell's own as well (2026-10)
 *   - the brand drifts on the reference-height wind scaled with a neutral
 *     log profile to its height, as Albini's model has it, not on the
 *     WAF-reduced midflame wind (2026-10)
 *   - a landing stamps phi only; it no longer removes 95 % of the fuel of
 *     every cell of the spot disc (2026-10)
 *   - only the launch set is gathered over the ranks; the landing filters
 *     (non-burnable mask, re-entry fuel fraction) run on the device (2026-10)
 *   - weise_data/WeiseBigingParams removed
 *
 * Diagnostic MultiFab layout (4 components):
 *   comp 0: lofting height H_z [m] at source fire-front cells
 *   comp 1: firebrand count launched per source cell
 *   comp 2: maximum landing distance [m] from source cell
 *   comp 3: active flag (1.0) at cells that received a spot ignition
 */

// ─── Albini lofting height ──────────────────────────────────────────────────

namespace albini {
/// Wind range of the fits behind Table 4 [m/s at 10 m] (INT-309 Tables 1-3)
constexpr amrex::Real U10_FIT_MIN = 5.0;
constexpr amrex::Real U10_FIT_MAX = 30.0;
} // namespace albini

/// erf.fire.spotting.drift_wind = frozen_uvw: a brand steps on for up to this many
/// times the steps of its v_t fall to the lowest ground in the domain (steps of
/// H_z / n_traj_steps) before it is dropped as aloft
constexpr int albini_aloft_step_factor = 10;

/// Most steps a brand may take to fall to the lowest ground in the domain
/// (n_fall); a brand that needs more stops the run (a tiny lofting height over
/// high relief, or a very large n_traj_steps, would take hours of host steps,
/// and in single precision a step below the round-off of the height would not
/// move the brand down)
constexpr long albini_max_fall_steps = 1000000;

/**
 * @brief Albini (1983, INT-309) Table 4: E / I = A U^B, the strength of the
 *        line thermals per unit fire intensity, for an Anderson (1982) model.
 *
 * A is in seconds and U is the mean 10 m wind in m/s. Model 8 (closed timber
 * litter) is not in the table. The values are those printed in Table 4; the
 * paper's example 1 uses B = -1.465 for short grass where the table has
 * -1.456.
 *
 * @param[in]  anderson  Anderson fuel model 1-13
 * @param[out] A         Coefficient [s]
 * @param[out] B         Exponent [-]
 * @return false for model 8 and for codes outside 1-13
 */
inline bool
albini_thermal_fit(int anderson, amrex::Real& A, amrex::Real& B) noexcept
{
    switch (anderson) {
        case  1: A = 162.0; B = -1.456; return true;   // short grass
        case  2: A = 166.0; B = -1.282; return true;   // grassy understory
        case  3: A = 129.0; B = -1.238; return true;   // tall grass
        case  4: A =  83.9; B = -1.040; return true;   // mature chaparral
        case  5: A =  94.4; B = -0.881; return true;   // young chaparral
        case  6: A =  74.1; B = -0.906; return true;   // dormant brush
        case  7: A =  75.1; B = -0.884; return true;   // southern rough
        case  9: A = 154.0; B = -1.151; return true;   // hardwood litter
        case 10: A =  66.1; B = -0.810; return true;   // overgrown slash
        case 11: A =  63.6; B = -0.776; return true;   // light conifer slash
        case 12: A =  69.6; B = -0.818; return true;   // medium conifer slash
        case 13: A =  71.8; B = -0.835; return true;   // heavy conifer slash
        default: return false;
    }
}

/**
 * @brief Strength of a line thermal, E = I A U^B [kJ/m] (INT-309 eqs. 7-8).
 *
 * U is held to the 5-30 m/s range the power laws were fitted over (Tables
 * 1-3): B < 0, so the fit grows without bound as U goes to zero.
 *
 * @param[in] I_kW   Mean fireline intensity [kW/m]
 * @param[in] U10    Mean wind at 10 m [m/s]
 * @param[in] A, B   Table 4 coefficients (albini_thermal_fit)
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real albini_thermal_strength(amrex::Real I_kW, amrex::Real U10,
                                    amrex::Real A, amrex::Real B) noexcept
{
    const amrex::Real U = amrex::min(amrex::max(U10, amrex::Real(albini::U10_FIT_MIN)), amrex::Real(albini::U10_FIT_MAX));
    return I_kW * A * std::pow(U, B);
}

/**
 * @brief Maximum firebrand lofting height H = 0.173 E^(1/2) [m]
 *        (Albini 1983, INT-309, eq. 2; E in kJ/m).
 *
 * Returns 0 when I_B_kW is below I_B_min_kW. INT-309's examples: short grass,
 * 2000 kW/m, U10 = 5 m/s gives E = 30 660 kJ/m and H = 30 m; mature
 * chaparral, 50 000 kW/m, 20 m/s gives E = 186 000 kJ/m and H = 75 m.
 *
 * Until November 2026 this was 12.2 I_B^(1/3), cited as INT-309 eq. 1 but
 * not in the paper (its eq. 1 is the plume-separation intensity 17.5 U^3);
 * it gave 154 m at example 1.
 *
 * @param[in] I_B_kW      Byram fireline intensity [kW/m]
 * @param[in] U10         Mean wind at 10 m [m/s]
 * @param[in] A, B        Table 4 coefficients (albini_thermal_fit)
 * @param[in] I_B_min_kW  Minimum intensity threshold [kW/m]
 * @return Lofting height [m], or 0.0 below the threshold.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real albini_lofting_height(amrex::Real I_B_kW, amrex::Real U10,
                                  amrex::Real A, amrex::Real B,
                                  amrex::Real I_B_min_kW = 100.0) noexcept
{
    if (I_B_kW < I_B_min_kW) { return 0.0; }
    return amrex::Real(0.173) * std::sqrt(albini_thermal_strength(I_B_kW, U10, A, B));
}

/**
 * @brief True when Albini (1983) Table 4 has a thermal fit for Anderson model
 *        m (1-7 and 9-13); device-callable twin of albini_thermal_fit.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool albini_has_thermal_fit(int m) noexcept
{
    return m >= 1 && m <= 13 && m != 8;
}

/**
 * @brief The Anderson model whose Table 4 fit a launch cell uses: its own code
 *        under spotting.fuel_system = "13" when Table 4 has it, otherwise
 *        spotting.thermal_fuel_model; 0 when neither applies.
 */
inline int
albini_thermal_model(int code, const std::string& fuel_system, int thermal_fuel_model) noexcept
{
    amrex::Real A, B;
    if (fuel_system == "13" && albini_thermal_fit(code, A, B)) { return code; }
    return thermal_fuel_model;
}

/**
 * @brief Factor that brings the reference-height wind to the brand's height
 *        above ground with a neutral log profile: ln(z/z0) / ln(z_ref/z0),
 *        with z floored at z0 (the factor is then 0) and the brand height
 *        floored at the reference height's own factor of 1 only through the
 *        profile itself (a brand above z_ref sees a larger wind). Albini
 *        (1983) drifts the brand with the wind at its height; the midflame
 *        wind used until 2026-10 was 0.36x the 6.1 m wind for grass and
 *        carried the terrain factors, so a brand lofted to 120 m travelled a
 *        quarter of the distance the profile gives.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real albini_wind_profile_factor(amrex::Real z_agl, amrex::Real z_ref, amrex::Real z0) noexcept
{
    // a guard against z0 = 0 only, the same as the ERF sampler's
    // (ERF_FireWindExtract.cpp): every z0 the run accepts (> 0) is used as is
    const amrex::Real z0s = amrex::max(z0, amrex::Real(1.0e-30));
    const amrex::Real zr  = amrex::max(z_ref, z0s * amrex::Real(1.000001));
    const amrex::Real z   = amrex::max(z_agl, z0s);
    return std::log(z / z0s) / std::log(zr / z0s);
}

// ─── Launch chance and spot stamp ───────────────────────────────────────────

/**
 * @brief Length of fireline one front cell stands for [m]
 *        (erf.fire.spotting.launch_rate).
 *
 * The front cells are the burned cells with an unburned cell among their
 * eight neighbours. Along a straight front with unit normal (n_x, n_y) they
 * fill a strip of depth dx |n_x| + dy |n_y|, so there are
 * (dx |n_x| + dy |n_y|) / (dx dy) of them per metre of front and each stands
 * for dx dy / (dx |n_x| + dy |n_y|) metres: dy for a front along y, dx for
 * one along x, h / sqrt(2) on a diagonal of square cells. The sum over the
 * front cells is then the length of the fireline whatever its direction.
 *
 * @param[in] gx, gy  Gradient of the burned/unburned indicator at the cell
 *                    (any scale; only the direction is used)
 * @param[in] dx, dy  Cell sizes [m]
 * @return the share [m]; sqrt(dx dy) when the gradient is zero (a burned
 *         strip one cell wide, an isolated burned cell)
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real albini_front_length_share(amrex::Real gx, amrex::Real gy,
                                      amrex::Real dx, amrex::Real dy) noexcept
{
    const amrex::Real g = std::sqrt(gx * gx + gy * gy);
    if (!(g > amrex::Real(0.0))) { return std::sqrt(dx * dy); }
    return dx * dy * g / (dx * std::abs(gx) + dy * std::abs(gy));
}

/**
 * @brief Chance that a launch cell launches a brand in one spotting pass.
 *
 * launch_rate = 0 (default): P_base, for every cell at or above I_B_min, per
 * pass. The count of brands then follows the number of launch cells and of
 * passes, so it changes with the cell size and with the time step. (Until
 * December 2026 this was written P_base min(1, I_B / I_B_min), which is
 * P_base for every cell that launches, since those have I_B >= I_B_min.)
 *
 * launch_rate > 0: brands leave the fireline as a Poisson process of that
 * rate [brands per metre of fireline per second]. A cell that stands for
 * front_length metres launches at least one brand in a pass of pass_dt
 * seconds with chance 1 - exp(-launch_rate front_length pass_dt). Over a
 * time T the chance is 1 - exp(-launch_rate front_length T) whatever the
 * step, and the expected count per metre of fireline does not depend on the
 * cell size.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real albini_launch_probability(amrex::Real P_base, amrex::Real launch_rate,
                                      amrex::Real front_length, amrex::Real pass_dt) noexcept
{
    if (launch_rate > amrex::Real(0.0)) {
        return -std::expm1(-launch_rate * front_length * pass_dt);
    }
    return P_base;
}

/**
 * @brief Value stamped into phi at a cell centre a distance d from a landing,
 *        or a positive number when the cell is not stamped.
 *
 * Inside the disc (d <= spot_radius) it is the disc's signed distance, in
 * metres on the level-set path and divided by the radius in the [-1, 1]
 * convention. The cell the brand landed in is always stamped: when its centre
 * is outside the disc (spot_radius below the distance to the centre, at most
 * half the cell diagonal) it takes the value of a disc that reaches half the
 * shorter cell side past the centre. Until December 2026 such a landing
 * stamped nothing and was still counted as a spot fire.
 *
 * @param[in] d             Distance from the landing to the cell centre [m]
 * @param[in] spot_radius   erf.fire.spotting.spot_radius [m]
 * @param[in] landing_cell  The cell holds the landing point
 * @param[in] h_min         Shorter cell side [m]
 * @param[in] normalized    FARSITE [-1, 1] convention
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real albini_spot_stamp(amrex::Real d, amrex::Real spot_radius, bool landing_cell,
                              amrex::Real h_min, bool normalized) noexcept
{
    if (d <= spot_radius) {
        return normalized ? (d - spot_radius) / spot_radius : (d - spot_radius);
    }
    if (landing_cell) {
        const amrex::Real v = -amrex::Real(0.5) * h_min;
        return normalized ? amrex::max(v / spot_radius, amrex::Real(-1.0)) : v;
    }
    return amrex::Real(1.0);
}

/// What one spotting pass did, for the log and the tests
struct AlbiniSpotCounts {
    int         launch_cells = 0;   ///< cells of the launch set
    int         launched     = 0;   ///< brands launched
    int         lost         = 0;   ///< left the domain, or still aloft (drift_wind = frozen_uvw)
    int         capped       = 0;   ///< landings moved back to the fuel's largest distance
    int         not_caught   = 0;   ///< dropped by P_catch
    int         rejected     = 0;   ///< landed on a non-burnable cell or on consumed fuel
    int         accepted     = 0;   ///< landings accepted: the cell is burnable and holds at least
                                    ///< reentry_fuel_thresh of its load (it may already be burning)
    amrex::Real front_length = 0.0; ///< fireline length of the launch set, the front cells at or
                                    ///< above I_B_min [m] (launch_rate > 0)
};

// ─── Bilinear interpolation of host fields ──────────────────────────────────

/// Index of a stencil cell: wrapped across a periodic seam, else clamped to the edge
inline int albini_stencil_index(int i, int n, bool periodic) noexcept
{
    if (periodic) { return ((i % n) + n) % n; }
    return std::max(0, std::min(n - 1, i));
}

/// A position along one direction, wrapped into [lo, lo + n d) if that direction is periodic
inline amrex::Real albini_wrap(amrex::Real x, amrex::Real lo, int n, amrex::Real d, bool periodic) noexcept
{
    if (!periodic) { return x; }
    const amrex::Real L = static_cast<amrex::Real>(n) * d;
    amrex::Real r = x - L * std::floor((x - lo) / L);
    // round-off can leave r at lo + L or just below lo (single precision
    // above all); keep it in [lo, lo + L) so the landing cell is the right one
    if (r >= lo + L) { r -= L; }
    if (r < lo) { r += L; }
    return r;
}

/**
 * @brief Bilinear interpolation of a scalar field at continuous coordinates.
 *
 * Used for the terrain elevation (and z0) under a firebrand in flight. Between
 * the outermost cell centres and a non-periodic face the edge value is used
 * (the stencil is clamped); across a periodic seam the stencil wraps.
 *
 * @param[in] f          Flat host array, indexed j * nx + i
 * @param[in] nx, ny     Grid dimensions
 * @param[in] dx, dy     Cell sizes [m]
 * @param[in] prob_lo_x  Domain lower x [m]
 * @param[in] prob_lo_y  Domain lower y [m]
 * @param[in] x, y       Query position [m], wrapped into the domain in a periodic direction
 * @param[in] per_x, per_y  Whether x, y are periodic
 * @return interpolated value
 */
inline amrex::Real
albini_interp_scalar(const std::vector<amrex::Real>& f,
                     int nx, int ny,
                     amrex::Real dx, amrex::Real dy,
                     amrex::Real prob_lo_x, amrex::Real prob_lo_y,
                     amrex::Real x, amrex::Real y,
                     bool per_x = false, bool per_y = false)
{
    using amrex::Real;
    const Real gx = (x - prob_lo_x) / dx - Real(0.5);
    const Real gy = (y - prob_lo_y) / dy - Real(0.5);
    const int i0 = static_cast<int>(std::floor(gx));
    const int j0 = static_cast<int>(std::floor(gy));
    const Real wx = gx - static_cast<Real>(i0);
    const Real wy = gy - static_cast<Real>(j0);

    auto at = [&](int i, int j) -> Real {
        return f[static_cast<std::size_t>(albini_stencil_index(j, ny, per_y)) * nx
                 + albini_stencil_index(i, nx, per_x)];
    };

    return (Real(1.0) - wx) * (Real(1.0) - wy) * at(i0,     j0)
         +              wx  * (Real(1.0) - wy) * at(i0 + 1, j0)
         + (Real(1.0) - wx) *              wy  * at(i0,     j0 + 1)
         +              wx  *              wy  * at(i0 + 1, j0 + 1);
}

/**
 * @brief Bilinear interpolation of 2-component wind at continuous coordinates.
 *
 * A position inside the domain is kept up to its faces: between the outermost
 * cell centres and a non-periodic face the stencil is clamped to the edge, as
 * for the terrain, and across a periodic seam it wraps (until Nov 2026 a brand
 * past the outermost cell centre left the domain, half a cell early).
 *
 * @param[in]  wind_u     u-component array (comp 0 of wind MultiFab)
 * @param[in]  wind_v     v-component array (comp 1 of wind MultiFab)
 * @param[in]  nx         Number of cells in x
 * @param[in]  ny         Number of cells in y
 * @param[in]  dx         Cell size in x [m]
 * @param[in]  dy         Cell size in y [m]
 * @param[in]  prob_lo_x  Domain lower x [m]
 * @param[in]  prob_lo_y  Domain lower y [m]
 * @param[in]  x          Query x position [m], wrapped into the domain if x is periodic
 * @param[in]  y          Query y position [m], wrapped into the domain if y is periodic
 * @param[out] u_out      Interpolated u-wind [m/s]
 * @param[out] v_out      Interpolated v-wind [m/s]
 * @param[in]  per_x, per_y  Whether x, y are periodic
 * @return true if the position is inside the domain, false if it is past a
 *         non-periodic face (the brand leaves the domain).
 */
inline bool
albini_interp_wind(const std::vector<amrex::Real>& wind_u,
                   const std::vector<amrex::Real>& wind_v,
                   int nx, int ny,
                   amrex::Real dx, amrex::Real dy,
                   amrex::Real prob_lo_x, amrex::Real prob_lo_y,
                   amrex::Real x, amrex::Real y,
                   amrex::Real& u_out, amrex::Real& v_out,
                   bool per_x = false, bool per_y = false)
{
    using amrex::Real;
    const Real fx = (x - prob_lo_x) / dx;
    const Real fy = (y - prob_lo_y) / dy;
    if ((!per_x && !(fx >= Real(0.0) && fx < static_cast<Real>(nx))) ||
        (!per_y && !(fy >= Real(0.0) && fy < static_cast<Real>(ny)))) {
        u_out = Real(0.0);
        v_out = Real(0.0);
        return false;
    }
    u_out = albini_interp_scalar(wind_u, nx, ny, dx, dy, prob_lo_x, prob_lo_y, x, y, per_x, per_y);
    v_out = albini_interp_scalar(wind_v, nx, ny, dx, dy, prob_lo_x, prob_lo_y, x, y, per_x, per_y);
    return true;
}

namespace albini_detail {

/// Gather one component of a fire-grid field into a flat host array on every rank
inline void gather_field(std::vector<amrex::Real>& h, const amrex::MultiFab& mf, int comp, int nx)
{
    using namespace amrex;
    std::fill(h.begin(), h.end(), Real(0.0));
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        const ERFHostFabView v(mf[mfi]);
        auto a = v.array();
        LoopOnCpu(bx, [&](int i, int j, int /*k*/) { h[static_cast<std::size_t>(j) * nx + i] = a(i, j, 0, comp); });
    }
    ParallelDescriptor::ReduceRealSum(h.data(), static_cast<int>(h.size()));
}

/// Launch-cell record: cell, intensity, distance cap
struct LaunchCell {
    int  i, j;
    amrex::Real I_B;      ///< Byram intensity [kW/m]
    amrex::Real cap;      ///< maximum spotting distance of the cell's fuel [m]
    int  model;           ///< Anderson model of the cell's Table 4 fit (albini_thermal_model)
    amrex::Real ds;       ///< fireline length the cell stands for [m] (launch_rate > 0; else 0)
};

} // namespace albini_detail

// ─── Main spotting function ─────────────────────────────────────────────────

/**
 * @brief Apply Albini (1983) stochastic firebrand spotting to the fire level-set.
 *
 * Algorithm:
 *  1. Launch set on the device: burned cells (phi < 0) with a Byram intensity
 *     of at least I_B_min (with spotting.launch_from = front only those within
 *     front_band cells of an unburned cell), plus the extra launch sites of
 *     burning structures. Each rank's list is gathered to every rank and sorted
 *     by cell, so the random draws below do not depend on the decomposition.
 *  2. The lofting height H = 0.173 (I A U10^B)^(1/2) of each launch cell
 *     (INT-309 eqs. 2, 7, 8), with A and B from Table 4 for the cell's
 *     Anderson model (albini_thermal_model) and U10 the reference wind
 *     brought to 10 m on the same log profile as the drift.
 *  3. Stochastic launch: draw uniform random; launch if draw < P_launch
 *     (albini_launch_probability: P_base per cell per pass, or with
 *     spotting.launch_rate the Poisson chance of the cell's fireline length
 *     over pass_dt).
 *  4. Forward-Euler trajectory in steps of H_z / n_traj_steps of the fall
 *     (n_traj_steps steps from H_z to the source's ground; more over lower
 *     ground, up to the fall to the lowest ground in the domain), landing
 *     where the height above the ground, linear over the last step, is
 *     zero, and drifting on the
 *     reference-height wind scaled to the brand's height above ground with a
 *     neutral log profile of roughness z0 (albini_wind_profile_factor); the
 *     wind and terrain fields are gathered to every rank for it. With
 *     drift3d (erf.fire.spotting.drift_wind = frozen) the brand drifts
 *     instead on u, v of the frozen GUST field at its height above the
 *     ground (frozen_point_wind); a brand above the highest GUST cell centre
 *     takes that centre's wind, and such brands are counted and reported.
 *     The fall stays at the terminal velocity in both cases. With
 *     drift3d->vertical (drift_wind = frozen_uvw) the brand also moves with
 *     the field's vertical wind w, at w - v_t: it keeps the step size of the
 *     v_t fall and steps on until it lands, up to
 *     albini_aloft_step_factor times the steps of its fall to the lowest
 *     ground; a brand still aloft then
 *     (an updraft close to or above v_t: above 0.9 v_t in a uniform wind) is
 *     dropped, counted and reported. With w = 0 it lands where frozen does.
 *  5. The landing distance is capped at the Scott/Albini maximum distance of
 *     the source cell's fuel.
 *  6. Catching probability filter P_catch.
 *  7. On the device, per landing: a brand on a non-burnable cell is dropped
 *     (counted in ember_landings when given); one on a cell whose remaining
 *     fuel is below reentry_fuel_thresh of that cell's initial load is dropped.
 *  8. Stamp phi negative within spot_radius of every accepted landing, and
 *     in the landing cell itself whatever the radius (albini_spot_stamp).
 *  9. Record diagnostics in albini_data.
 *
 * @param[in,out] phi              Fire level-set MultiFab (modified at landing sites)
 * @param[in,out] albini_data      4-component diagnostic MultiFab (comp 0-3)
 * @param[in]     wind_ref         2-component reference-height wind on the fire grid [m/s]
 * @param[in]     intensity        Byram fireline intensity [kW/m] (fill_fire_diagnostics, with the canopy term of crowned cells)
 * @param[in]     geom             Fire grid geometry
 * @param[in]     sp               Spotting parameters (FireParams::SpottingParams)
 * @param[in]     step             Current simulation step (for deterministic seeding)
 * @param[in]     fuel_load        Remaining fuel [kg/m2] (the re-entry filter); nullptr skips it
 * @param[in]     fuel_w0          Initial fuel load per cell [kg/m2] (the re-entry fraction's
 *                                 denominator); nullptr takes fuel_load_initial_kg_m2
 * @param[in]     fuel_load_initial_kg_m2  Uniform initial load [kg/m2] when fuel_w0 is null
 * @param[in]     fuel_model       Per-cell fuel code for the distance cap; nullptr takes fuel_model_id
 * @param[in]     fuel_system      Fuel system string ("13" or "40") for distance table
 * @param[in]     fuel_model_id    Uniform fuel code for the distance cap
 * @param[in]     z_ref            Height of the reference wind above ground [m]
 * @param[in]     z0               Roughness length of the log profile [m]
 * @param[in]     fire_debug       Print the launch summary
 * @param[in]     terrain_z        Ground elevation per fire cell [m]; nullptr = flat
 * @param[in]     nonburnable      Non-burnable mask; a brand landing in it is dropped
 * @param[in]     ember_landings   Brands dropped on mask cells, counted per cell (exposure)
 * @param[in]     phi_normalized   FARSITE [-1, 1] stamp convention when true, metres when false
 * @param[in]     extra_launch_intensity  Optional equivalent fireline intensity [kW/m] of
 *                                 cells that launch brands although they are not burning fuel
 *                                 (the footprint cells of a burning structure); a cell with a
 *                                 positive value is a launch site with that intensity
 * @param[in]     drift3d          Frozen GUST columns the brands drift in (spotting.drift_wind =
 *                                 frozen); nullptr drifts on the log-scaled reference wind
 * @param[out]    n_above_top_out  If not nullptr: the brands of this step that flew above GUST's
 *                                 highest cell centre (0 without drift3d)
 * @param[out]    n_aloft_out      If not nullptr: the brands of this step dropped because they
 *                                 were still aloft after the last step (0 unless drift3d->vertical)
 * @param[in]     z0_cell          If not nullptr: the roughness per fire cell [m] the reference
 *                                 wind was brought down with (erf.fire.wind_sample_z0_source =
 *                                 surface_layer), used in place of z0: the source cell's for the
 *                                 10 m wind, the value interpolated at the brand for its drift
 * @param[in]     pass_dt          Time one spotting pass stands for [s] (the fire step times
 *                                 spotting_interval); read only with spotting.launch_rate > 0
 * @param[out]    counts_out       If not nullptr: what this pass did
 */
inline void
compute_albini_spotting(amrex::MultiFab&                  phi,
                        amrex::MultiFab&                  albini_data,
                        const amrex::MultiFab&            wind_ref,
                        const amrex::MultiFab&            intensity,
                        const amrex::Geometry&            geom,
                        const FireParams::SpottingParams& sp,
                        int                               step,
                        const amrex::MultiFab*            fuel_load,
                        const amrex::MultiFab*            fuel_w0,
                        amrex::Real                       fuel_load_initial_kg_m2,
                        const amrex::MultiFab*            fuel_model,
                        const std::string&                fuel_system,
                        int                               fuel_model_id,
                        amrex::Real                       z_ref,
                        amrex::Real                       z0,
                        bool                              fire_debug = false,
                        const amrex::MultiFab*            terrain_z = nullptr,
                        const amrex::MultiFab*            nonburnable = nullptr,
                        amrex::MultiFab*                  ember_landings = nullptr,
                        bool                              phi_normalized = true,
                        const amrex::MultiFab*            extra_launch_intensity = nullptr,
                        const FrozenDrift*                drift3d = nullptr,
                        int*                              n_above_top_out = nullptr,
                        int*                              n_aloft_out = nullptr,
                        const amrex::MultiFab*            z0_cell = nullptr,
                        amrex::Real                       pass_dt = 0.0,
                        AlbiniSpotCounts*                 counts_out = nullptr)
{
    using namespace amrex;
    if (n_above_top_out) { *n_above_top_out = 0; }
    if (n_aloft_out)     { *n_aloft_out = 0; }
    AlbiniSpotCounts counts;
    if (counts_out) { *counts_out = counts; }

    // GpuArray by value: CellSize()/ProbLo() hand back pointers into host
    // Geometry members, which the stamping kernel below cannot dereference.
    const auto dx      = geom.CellSizeArray();
    const auto prob_lo = geom.ProbLoArray();

    const Box domain = geom.Domain();
    const int nx = domain.length(0);
    const int ny = domain.length(1);
    // the fields are gathered to every rank as flat arrays with int counts
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(Long(nx) * Long(ny) <= Long(std::numeric_limits<int>::max()),
                                     "erf.fire.spotting: the fire grid has more cells than the spotting gather "
                                     "can copy to every rank (2^31 - 1)");
    const int ncells = nx * ny;

    // ---------------------------------------------------------------------
    // 1. Launch set, on the device: intensity (or the extra launch intensity)
    //    where a cell launches, 0 elsewhere, and the cell's fuel code.
    // ---------------------------------------------------------------------
    const bool front_only = (sp.launch_from == "front");
    const int  band       = sp.front_band;
    const Real I_min      = sp.I_B_min;
    const bool has_extra  = (extra_launch_intensity != nullptr);
    const bool has_codes  = (fuel_model != nullptr);

    // phi with enough ghost cells for the front-band test (its own three
    // suffice for the default band of 2; a wider band gets a copy)
    // spotting.launch_rate: the launch set is the front cells (FireParams::read
    // requires launch_from = front and front_band = 1), each with the length
    // of fireline it stands for; the indicator's gradient reads one ghost
    // cell, filled here whatever the caller's fill
    const Real launch_rate = sp.launch_rate;
    const bool by_rate     = (launch_rate > Real(0.0));
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!by_rate || (front_only && band == 1),
        "erf.fire.spotting.launch_rate needs erf.fire.spotting.launch_from = front and erf.fire.spotting.front_band = 1");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!by_rate || pass_dt > Real(0.0),
        "erf.fire.spotting.launch_rate: the spotting pass was given no time step");
    const MultiFab* phi_g = &phi;
    std::unique_ptr<MultiFab> phi_copy;
    if (front_only && (by_rate || band > phi.nGrow(0))) {
        phi_copy = std::make_unique<MultiFab>(phi.boxArray(), phi.DistributionMap(), 1, IntVect(band, band, 0));
        MultiFab::Copy(*phi_copy, phi, 0, 0, 1, 0);
        fire_fill_boundary(*phi_copy, geom);
        phi_g = phi_copy.get();
    }
    const IntVect dlo = domain.smallEnd();
    const IntVect dhi = domain.bigEnd();

    // comp 0: launch intensity, comp 1: fuel code, comp 2: 1 at a burning structure,
    // comp 3: fireline length the cell stands for (launch_rate > 0)
    MultiFab launch(phi.boxArray(), phi.DistributionMap(), 4, 0);
    const Real dx0 = dx[0], dx1 = dx[1];
    // launch_rate: an unburned cell across a periodic seam makes a front cell
    // too (the copy's ghost cells hold the periodic image), so no fireline
    // length is lost at the seam. Without the rate the band test keeps to the
    // cells inside the domain, as it always has.
    const bool seam_x = by_rate && geom.isPeriodic(0);
    const bool seam_y = by_rate && geom.isPeriodic(1);
    for (MFIter mfi(launch); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        auto L   = launch.array(mfi);
        auto p   = phi_g->const_array(mfi);
        auto ib  = intensity.const_array(mfi);
        Array4<const Real> ex, code;
        if (has_extra) { ex = extra_launch_intensity->const_array(mfi); }
        if (has_codes) { code = fuel_model->const_array(mfi); }
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            Real I = 0.0;
            Real is_structure = 0.0;
            Real ds = 0.0;
            if (p(i, j, k) < Real(0.0) && ib(i, j, k) >= I_min) {
                bool near_unburned = !front_only;
                if (front_only) {
                    for (int dj = -band; dj <= band && !near_unburned; ++dj) {
                        for (int di = -band; di <= band; ++di) {
                            const int ii = i + di, jj = j + dj;
                            if ((!seam_x && (ii < dlo[0] || ii > dhi[0])) ||
                                (!seam_y && (jj < dlo[1] || jj > dhi[1]))) { continue; }
                            if (p(ii, jj, k) >= Real(0.0)) { near_unburned = true; break; }
                        }
                    }
                }
                if (near_unburned) { I = ib(i, j, k); }
                if (near_unburned && by_rate) {
                    // gradient of the burned (1) / unburned (0) indicator over
                    // the 3 x 3 block. A ghost cell outside a non-periodic
                    // face holds the nearest interior value (fire_fill_boundary
                    // on the copy above), so a front that meets the face keeps
                    // its direction there.
                    auto b = [=] (int di, int dj) -> Real {
                        return (p(i + di, j + dj, k) < Real(0.0)) ? Real(1.0) : Real(0.0);
                    };
                    const Real gx = ((b(1, -1) + Real(2.0) * b(1, 0) + b(1, 1))
                                   - (b(-1, -1) + Real(2.0) * b(-1, 0) + b(-1, 1))) / dx0;
                    const Real gy = ((b(-1, 1) + Real(2.0) * b(0, 1) + b(1, 1))
                                   - (b(-1, -1) + Real(2.0) * b(0, -1) + b(1, -1))) / dx1;
                    ds = albini_front_length_share(gx, gy, dx0, dx1);
                }
            } else if (has_extra && ex(i, j, k) > Real(0.0)) {
                // A burning structure: not fuel, not behind the front, but a
                // launch site with the equivalent intensity it was given. With
                // launch_rate it stands for the length of one cell.
                I = ex(i, j, k);
                is_structure = 1.0;
                if (by_rate) { ds = std::sqrt(dx0 * dx1); }
            }
            L(i, j, k, 0) = I;
            L(i, j, k, 2) = is_structure;
            L(i, j, k, 3) = ds;
            L(i, j, k, 1) = has_codes ? code(i, j, k) : Real(-1.0);
        });
    }
    Gpu::streamSynchronize();

    // This rank's launch cells, packed as (i, j, I_B, cap, model, ds) for the gather
    std::vector<Real> local_rec;
    for (MFIter mfi(launch); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        const ERFHostFabView Lv(launch[mfi]);
        auto L = Lv.array();
        LoopOnCpu(bx, [&](int i, int j, int /*k*/) {
            const Real I = L(i, j, 0, 0);
            if (I <= Real(0.0)) { return; }
            const int code = (L(i, j, 0, 1) >= Real(0.0)) ? static_cast<int>(L(i, j, 0, 1) + Real(0.5)) : fuel_model_id;
            // A burning structure is not the vegetation of its cell: it always
            // uses thermal_fuel_model, which the input check requires with
            // structure ignition. The checks at input time and at start-up
            // (FireLayer) leave this abort as a guard only.
            const bool structure = (L(i, j, 0, 2) > Real(0.5));
            const int model = structure ? sp.thermal_fuel_model
                                        : albini_thermal_model(code, fuel_system, sp.thermal_fuel_model);
            if (model == 0) {
                Abort(structure
                      ? std::string("[FIRE] Spotting: a burning structure launches brands, and Albini (1983) "
                                    "Table 4 has no structure fit. Set erf.fire.spotting.thermal_fuel_model.")
                      : "[FIRE] Spotting: fuel code " + std::to_string(code) + " (spotting.fuel_system = \""
                        + fuel_system + "\") has no Albini (1983) Table 4 thermal fit, which covers "
                        "Anderson models 1-7 and 9-13 only. Set erf.fire.spotting.thermal_fuel_model "
                        "to the Anderson model whose fit such cells should use.");
            }
            local_rec.push_back(static_cast<Real>(i));
            local_rec.push_back(static_cast<Real>(j));
            local_rec.push_back(I);
            local_rec.push_back(scott_max_spot_dist(code, fuel_system));
            local_rec.push_back(static_cast<Real>(model));
            local_rec.push_back(L(i, j, 0, 3));
        });
    }

    // Gather every rank's list; sort by (j, i) so the random draws below are
    // consumed in the same order whatever the decomposition.
    const int nranks = ParallelDescriptor::NProcs();
    std::vector<int> n_all(nranks, 0), displs(nranks + 1, 0);
    // six Reals per launch cell, counted in int for the gather
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(Long(6) * Long(ncells) <= Long(std::numeric_limits<int>::max()),
                                     "erf.fire.spotting: the fire grid has more cells than the launch gather "
                                     "can pack (6 values a cell in 2^31 - 1)");
    int n_local = static_cast<int>(local_rec.size());
#ifdef AMREX_USE_MPI
    MPI_Allgather(&n_local, 1, MPI_INT, n_all.data(), 1, MPI_INT, ParallelDescriptor::Communicator());
#else
    n_all[0] = n_local;
#endif
    for (int r = 0; r < nranks; ++r) { displs[r + 1] = displs[r] + n_all[r]; }
    std::vector<Real> all_rec(displs[nranks]);
#ifdef AMREX_USE_MPI
    MPI_Allgatherv(local_rec.data(), n_local, ParallelDescriptor::Mpi_typemap<Real>::type(),
                   all_rec.data(), n_all.data(), displs.data(),
                   ParallelDescriptor::Mpi_typemap<Real>::type(), ParallelDescriptor::Communicator());
#else
    all_rec = local_rec;
#endif
    std::vector<albini_detail::LaunchCell> front_cells;
    front_cells.reserve(all_rec.size() / 6);
    for (std::size_t n = 0; n + 5 < all_rec.size(); n += 6) {
        front_cells.push_back({static_cast<int>(all_rec[n]), static_cast<int>(all_rec[n + 1]), all_rec[n + 2], all_rec[n + 3],
                               static_cast<int>(all_rec[n + 4] + Real(0.5)), all_rec[n + 5]});
    }
    std::sort(front_cells.begin(), front_cells.end(),
              [](const albini_detail::LaunchCell& a, const albini_detail::LaunchCell& b) {
                  return (a.j != b.j) ? (a.j < b.j) : (a.i < b.i);
              });
    const int n_front = static_cast<int>(front_cells.size());
    if (n_front == 0) { return; }
    counts.launch_cells = n_front;
    // summed in the sorted order, so every rank and every decomposition agree
    for (const auto& c : front_cells) { counts.front_length += c.ds; }
    if (counts_out) { *counts_out = counts; }

    // ---------------------------------------------------------------------
    // 2. The fields the trajectory reads at arbitrary points: the reference
    //    wind and the ground, gathered to every rank.
    // ---------------------------------------------------------------------
    std::vector<Real> h_u(ncells, 0.0), h_v(ncells, 0.0), h_terrain(ncells, 0.0);
    albini_detail::gather_field(h_u, wind_ref, 0, nx);
    albini_detail::gather_field(h_v, wind_ref, 1, nx);
    if (terrain_z) { albini_detail::gather_field(h_terrain, *terrain_z, 0, nx); }
    // the roughness per cell, when the reference wind was brought down with it
    std::vector<Real> h_z0;
    if (z0_cell) {
        h_z0.resize(ncells);
        albini_detail::gather_field(h_z0, *z0_cell, 0, nx);
    }
    const Real z_ground_min = *std::min_element(h_terrain.begin(), h_terrain.end());

    // RNG: fixed seed when sp.random_seed > 0, otherwise time+step based.
    unsigned seed = (sp.random_seed > 0)
                    ? static_cast<unsigned>(sp.random_seed + step)
                    : static_cast<unsigned>(std::time(nullptr)) + static_cast<unsigned>(step);
    // Broadcast seed so all ranks use identical RNG state.
    int iseed = static_cast<int>(seed);
    ParallelDescriptor::Bcast(&iseed, 1, ParallelDescriptor::IOProcessorNumber());
    seed = static_cast<unsigned>(iseed);
    std::mt19937 rng(seed);
    std::uniform_real_distribution<Real> uniform(0.0, 1.0);

    struct LandingSite {
        Real x, y;
        int  src_i, src_j;
        Real dist;
        Real H_z;
    };
    std::vector<LandingSite> landings;
    int  n_launched = 0, n_above_top = 0;   // drift3d: brands that flew above GUST's top centre
    Real max_excess = 0.0;                  // and by how much at most [m]
    int  n_aloft = 0;                       // drift3d->vertical: brands still aloft after the last step
    const bool vertical = drift3d && drift3d->vertical;
    // a brand crossing a periodic seam flies on from the other side
    const bool per_x = geom.isPeriodic(0);
    const bool per_y = geom.isPeriodic(1);
    // With w the fall is v_t - w, not v_t: the brand keeps the step of the v_t
    // fall and steps on until it lands, up to albini_aloft_step_factor times
    // the steps of its v_t fall to the lowest ground (n_steps, per brand, in
    // Long: n_traj_steps has no upper bound)
    // vertical reads w, component 4 of the gathered columns
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!vertical || drift3d->cols.a.nComp() >= 5,
        "spotting drift with w: the frozen GUST columns were gathered without w");

    for (int fc = 0; fc < n_front; ++fc) {
        const int  si  = front_cells[fc].i;
        const int  sj  = front_cells[fc].j;
        const Real I_B = front_cells[fc].I_B;
        // INT-309: the thermal strength takes the mean 10 m wind, brought
        // from the reference height on the same log profile as the drift.
        const std::size_t sidx = static_cast<std::size_t>(sj) * nx + si;
        const Real z0_src = z0_cell ? h_z0[sidx] : z0;
        const Real U10 = std::sqrt(h_u[sidx] * h_u[sidx] + h_v[sidx] * h_v[sidx])
                       * albini_wind_profile_factor(Real(10.0), z_ref, z0_src);
        Real A_th = 0.0, B_th = 0.0;
        albini_thermal_fit(front_cells[fc].model, A_th, B_th);
        const Real H_z = albini_lofting_height(I_B, U10, A_th, B_th, sp.I_B_min);
        if (H_z <= Real(0.0)) { continue; }
        const Real cx  = prob_lo[0] + (si + Real(0.5)) * dx[0];
        const Real cy  = prob_lo[1] + (sj + Real(0.5)) * dx[1];
        const Real cz  = h_terrain[static_cast<std::size_t>(sj) * nx + si];

        // Stochastic launch: P_base per cell per pass, or the Poisson chance
        // of the cell's fireline length over the pass (spotting.launch_rate)
        const Real P_launch = albini_launch_probability(sp.P_base, launch_rate, front_cells[fc].ds, pass_dt);
        if (uniform(rng) >= P_launch) { continue; }

        // Forward-Euler trajectory. The brand is lofted H_z above the ground at
        // the source and descends at its terminal velocity until it meets the
        // ground beneath it, drifting on the reference wind scaled to its
        // height above that ground. n_traj_steps steps cover the fall of H_z,
        // so the step does not depend on the ground elsewhere in the domain
        // (until Nov 2026 it was the fall to the lowest ground in the domain
        // over n_traj_steps: a brand from ground 500 m above that lowest
        // ground took steps of about 26 m for a 30 m loft and landed 74 % too
        // far). Over lower ground the brand steps on, up to the fall to the
        // lowest ground (n_fall steps), so a brand without w always lands.
        // terminal_velocity > 0 and n_traj_steps >= 1 (FireParams::read).
        Real z_brand  = cz + H_z;
        const Real dz_step = H_z / sp.n_traj_steps;
        const Real dt_traj = dz_step / sp.terminal_velocity;
        const Real n_fall_r = amrex::max(Real(sp.n_traj_steps),
                                         Real(std::ceil((z_brand - z_ground_min) / dz_step)));
        if (!(n_fall_r <= Real(albini_max_fall_steps)) ||
            dz_step <= Real(4.0) * std::numeric_limits<Real>::epsilon() * std::abs(z_brand)) {
            amrex::Abort("erf.fire.spotting: a brand lofted " + std::to_string(H_z) +
                         " m from ground at " + std::to_string(cz) + " m needs " +
                         std::to_string(n_fall_r) + " steps of lofting height / n_traj_steps to "
                         "fall to the lowest ground (" + std::to_string(z_ground_min) +
                         " m), more than " + std::to_string(albini_max_fall_steps) +
                         " or below the round-off of its height; lower "
                         "erf.fire.spotting.n_traj_steps or raise erf.fire.spotting.I_B_min");
        }
        const Long n_fall  = Long(n_fall_r);
        const Long n_steps = vertical ? Long(albini_aloft_step_factor) * n_fall : n_fall;
        // frozen_uvw: w's share of the height change is summed apart from the
        // v_t fall, so z_brand steps exactly as in frozen and, with w = 0
        // (z_w == 0), the brand lands exactly where frozen lands it (also in
        // single precision and on sloping ground). With w != 0 a brand within
        // land_tol of the ground lands, so the round-off of the steps cannot
        // add one; and a brand that w has not lifted overall (z_w <= 0) lands
        // after the n_fall steps of the v_t fall at the latest, as in frozen.
        Real z_w = 0.0;
        const Real land_tol = Real(1.0e-3) * dz_step;

        Real px = cx;
        Real py = cy;
        bool in_domain = true;
        bool above_top = false;
        bool landed    = false;
        ++n_launched;

        for (Long ns = 0; ns < n_steps && in_domain; ++ns) {
            // the step's start, for the landing inside it
            const Real px0 = px, py0 = py;
            // px, py are not wrapped (the landing distance is the drift); the
            // fields are read at the position wrapped across a periodic seam
            const Real qx = albini_wrap(px, prob_lo[0], nx, dx[0], per_x);
            const Real qy = albini_wrap(py, prob_lo[1], ny, dx[1], per_y);
            Real u_w = 0.0, v_w = 0.0;
            in_domain = albini_interp_wind(h_u, h_v, nx, ny, dx[0], dx[1],
                                           prob_lo[0], prob_lo[1],
                                           qx, qy, u_w, v_w, per_x, per_y);
            if (!in_domain) { break; }
            const Real z_ground_here = albini_interp_scalar(h_terrain, nx, ny, dx[0], dx[1],
                                                            prob_lo[0], prob_lo[1], qx, qy, per_x, per_y);
            const Real a0 = z_brand + z_w - z_ground_here;   // height above the ground at the start
            if (drift3d) {
                // u, v of the frozen field at the brand's height above the ground
                // (and, with vertical, w)
                Real u3, v3, z_s, g_s, excess, w3 = 0.0;
                frozen_point_wind(drift3d->cols, qx, qy, z_brand + z_w - z_ground_here,
                                  drift3d->bilinear, drift3d->below_first_log, drift3d->z0_log,
                                  u3, v3, z_s, g_s, excess, vertical ? &w3 : nullptr);
                if (excess > Real(0.0)) { above_top = true; max_excess = std::max(max_excess, excess); }
                px += u3 * dt_traj;
                py += v3 * dt_traj;
                z_w += w3 * dt_traj;
            } else {
                const Real z0_here = z0_cell ? albini_interp_scalar(h_z0, nx, ny, dx[0], dx[1],
                                                                    prob_lo[0], prob_lo[1], qx, qy,
                                                                    per_x, per_y)
                                             : z0;
                const Real f = albini_wind_profile_factor(z_brand - z_ground_here, z_ref, z0_here);
                px += f * u_w * dt_traj;
                py += f * v_w * dt_traj;
            }
            z_brand -= dz_step;

            const Real z_ground = albini_interp_scalar(h_terrain, nx, ny, dx[0], dx[1], prob_lo[0], prob_lo[1],
                                                       albini_wrap(px, prob_lo[0], nx, dx[0], per_x),
                                                       albini_wrap(py, prob_lo[1], ny, dx[1], per_y),
                                                       per_x, per_y);
            const Real a1 = z_brand + z_w - z_ground;           // and at the end of the step
            if (a1 <= (z_w != Real(0.0) ? land_tol : Real(0.0)) ||
                (vertical && ns + 1 >= n_fall && z_w <= Real(0.0))) {
                // The brand crossed the ground inside the step: land it where
                // its height above the ground, linear over the step, is zero
                // (a1 = 0 keeps the step's end exactly; a brand that ends the
                // step still above the ground, within land_tol or at the last
                // v_t step, lands at the end)
                if (a1 < Real(0.0) && a0 > Real(0.0)) {
                    const Real back = -a1 / (a0 - a1);   // share of the step past the crossing, in (0, 1)
                    px -= (px - px0) * back;
                    py -= (py - py0) * back;
                }
                landed = true;
                break;
            }
        }

        if (above_top) { ++n_above_top; }
        if (!in_domain) { ++counts.lost; continue; }
        // frozen_uvw: a brand an updraft still holds up after the last step does not land
        // (without w the n_fall steps always reach the lowest ground, so every brand lands)
        if (vertical && !landed) { ++n_aloft; ++counts.lost; continue; }
        // The face is tested at the start of each step, so a brand can cross a
        // non-periodic face in its last step and meet the ground outside the
        // domain: it is lost too, as one that crosses the face in flight.
        {
            const Real fx = (px - prob_lo[0]) / dx[0];
            const Real fy = (py - prob_lo[1]) / dx[1];
            if ((!per_x && !(fx >= Real(0.0) && fx < static_cast<Real>(nx))) ||
                (!per_y && !(fy >= Real(0.0) && fy < static_cast<Real>(ny)))) { ++counts.lost; continue; }
        }

        // Maximum distance cap of the source cell's fuel
        Real dist = std::sqrt((px - cx) * (px - cx) + (py - cy) * (py - cy));
        const Real max_dist_cap = front_cells[fc].cap;
        if (dist > max_dist_cap && dist > Real(0.0)) {
            px = cx + (px - cx) / dist * max_dist_cap;
            py = cy + (py - cy) / dist * max_dist_cap;
            dist = max_dist_cap;
            ++counts.capped;
        }

        // Catching probability filter
        if (sp.P_catch < Real(1.0) && uniform(rng) >= sp.P_catch) { ++counts.not_caught; continue; }

        // the landing cell is found from the position wrapped into the domain
        landings.push_back({albini_wrap(px, prob_lo[0], nx, dx[0], per_x),
                            albini_wrap(py, prob_lo[1], ny, dx[1], per_y), si, sj, dist, H_z});
    }

    // every rank flew the same brands, so the counts agree
    if (n_above_top_out) { *n_above_top_out = n_above_top; }
    if (n_above_top > 0) {
        amrex::Print() << "[FIRE SPOTTING] step " << step << ": " << n_above_top << " of " << n_launched
                       << " brands flew above the highest GUST cell centre (by up to " << max_excess
                       << " m) and took that centre's wind there (erf.fire.spotting.drift_wind = "
                       << (vertical ? "frozen_uvw" : "frozen") << ")\n";
    }
    if (n_aloft_out) { *n_aloft_out = n_aloft; }
    if (n_aloft > 0) {
        amrex::Print() << "[FIRE SPOTTING] step " << step << ": " << n_aloft << " of " << n_launched
                       << " brands were still aloft after " << albini_aloft_step_factor
                       << " times the steps of their fall to the lowest ground (updrafts close to or above"
                          " the terminal velocity) and were dropped (erf.fire.spotting.drift_wind = frozen_uvw)\n";
    }
    const int nland = static_cast<int>(landings.size());
    counts.launched = n_launched;
    // the summary line of a pass: launched brands, where they went, accepted landings
    // (a pass with no launch cell returned above and prints nothing)
    auto print_summary = [&] (Real max_landing, Real phi_min) {
        amrex::Print() << "[FIRE SPOTTING] launch_cells=" << counts.launch_cells
                       << "  launched=" << counts.launched
                       << "  lost=" << counts.lost
                       << "  capped=" << counts.capped
                       << "  not_caught=" << counts.not_caught
                       << "  rejected=" << counts.rejected
                       << "  accepted=" << counts.accepted
                       << "  max_landing_dist=" << max_landing << " m"
                       << "  spot_radius=" << sp.spot_radius << " m";
        if (by_rate) { amrex::Print() << "  front_length=" << counts.front_length << " m"; }
        amrex::Print() << "  phi_min_after=" << phi_min << "\n";
    };
    if (nland == 0) {
        if (counts_out) { *counts_out = counts; }
        if (fire_debug) { print_summary(Real(0.0), phi.min(0)); }
        return;
    }

    // ---------------------------------------------------------------------
    // 3. Landing filters on the device: the mask and the re-entry fraction of
    //    the landing cell, decided by the rank that owns it and agreed by all.
    // ---------------------------------------------------------------------
    Gpu::DeviceVector<Real> d_lx(nland), d_ly(nland), d_ldist(nland), d_lhz(nland);
    Gpu::DeviceVector<int>  d_lsi(nland), d_lsj(nland), d_li(nland), d_lj(nland), d_ok(nland);
    {
        std::vector<Real> h_lx(nland), h_ly(nland), h_ldist(nland), h_lhz(nland);
        std::vector<int>  h_lsi(nland), h_lsj(nland), h_li(nland), h_lj(nland), h_ok(nland, 0);
        for (int n = 0; n < nland; ++n) {
            const auto& ls = landings[n];
            h_lx[n] = ls.x;  h_ly[n] = ls.y;  h_ldist[n] = ls.dist;  h_lhz[n] = ls.H_z;
            h_lsi[n] = ls.src_i;  h_lsj[n] = ls.src_j;
            int li = static_cast<int>((ls.x - prob_lo[0]) / dx[0]);
            int lj = static_cast<int>((ls.y - prob_lo[1]) / dx[1]);
            h_li[n] = std::max(0, std::min(nx - 1, li));
            h_lj[n] = std::max(0, std::min(ny - 1, lj));
        }
        Gpu::copy(Gpu::hostToDevice, h_lx.begin(),    h_lx.end(),    d_lx.begin());
        Gpu::copy(Gpu::hostToDevice, h_ly.begin(),    h_ly.end(),    d_ly.begin());
        Gpu::copy(Gpu::hostToDevice, h_ldist.begin(), h_ldist.end(), d_ldist.begin());
        Gpu::copy(Gpu::hostToDevice, h_lhz.begin(),   h_lhz.end(),   d_lhz.begin());
        Gpu::copy(Gpu::hostToDevice, h_lsi.begin(),   h_lsi.end(),   d_lsi.begin());
        Gpu::copy(Gpu::hostToDevice, h_lsj.begin(),   h_lsj.end(),   d_lsj.begin());
        Gpu::copy(Gpu::hostToDevice, h_li.begin(),    h_li.end(),    d_li.begin());
        Gpu::copy(Gpu::hostToDevice, h_lj.begin(),    h_lj.end(),    d_lj.begin());
        Gpu::copy(Gpu::hostToDevice, h_ok.begin(),    h_ok.end(),    d_ok.begin());
    }
    const Real* p_lx    = d_lx.data();
    const Real* p_ly    = d_ly.data();
    const Real* p_ldist = d_ldist.data();
    const Real* p_lhz   = d_lhz.data();
    const int*  p_lsi   = d_lsi.data();
    const int*  p_lsj   = d_lsj.data();
    const int*  p_li    = d_li.data();
    const int*  p_lj    = d_lj.data();
    int*        p_ok    = d_ok.data();

    const bool has_mask  = (nonburnable != nullptr);
    const bool has_fuel  = (fuel_load != nullptr);
    const bool has_w0    = (fuel_w0 != nullptr);
    const bool count_emb = (ember_landings != nullptr);
    const Real reentry   = sp.reentry_fuel_thresh;
    const Real w0_uniform = fuel_load_initial_kg_m2;

    for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        Array4<const Real> mask_arr, fuel_arr, w0_arr;
        if (has_mask) { mask_arr = nonburnable->const_array(mfi); }
        if (has_fuel) { fuel_arr = fuel_load->const_array(mfi); }
        if (has_w0)   { w0_arr   = fuel_w0->const_array(mfi); }
        Array4<Real> emb_arr;
        if (count_emb) { emb_arr = ember_landings->array(mfi); }
        // one thread per landing: the owning box decides
        ParallelFor(nland, [=] AMREX_GPU_DEVICE (int n) noexcept {
            const int li = p_li[n], lj = p_lj[n];
            if (!bx.contains(IntVect(li, lj, 0))) { return; }
            if (has_mask && mask_arr(li, lj, 0) > Real(0.5)) {
                // A brand on a non-burnable cell (structure, non-burnable fuel
                // code, masked firebreak) does not ignite; counted for the
                // exposure diagnostics when they are on.
                if (count_emb) { Gpu::Atomic::AddNoRet(&emb_arr(li, lj, 0), Real(1.0)); }
                return;
            }
            if (has_fuel) {
                // reentry_fuel_thresh is a fraction of the load the landing
                // cell started with (its own on a fuel map): brands landing in
                // the burned area or on consumed fuel are discarded.
                const Real w0 = has_w0 ? w0_arr(li, lj, 0) : w0_uniform;
                const Real frac = (w0 > Real(0.0)) ? fuel_arr(li, lj, 0) / amrex::max(w0, std::numeric_limits<Real>::min())
                                             : Real(1.0);
                if (frac < reentry) { return; }
            }
            p_ok[n] = 1;
        });
    }
    Gpu::streamSynchronize();
    std::vector<int> h_ok(nland, 0);
    Gpu::copy(Gpu::deviceToHost, d_ok.begin(), d_ok.end(), h_ok.begin());
    ParallelDescriptor::ReduceIntMax(h_ok.data(), nland);
    Gpu::copy(Gpu::hostToDevice, h_ok.begin(), h_ok.end(), d_ok.begin());
    int n_accepted = 0;
    Real max_dist = 0.0;
    for (int n = 0; n < nland; ++n) { if (h_ok[n]) { ++n_accepted; max_dist = std::max(max_dist, landings[n].dist); } }
    counts.accepted  = n_accepted;
    counts.rejected = nland - n_accepted;
    if (counts_out) { *counts_out = counts; }

    // ---------------------------------------------------------------------
    // 4. Stamp phi at the accepted landings and record the source diagnostics,
    //    in one pass over the cells against the landing list.
    // ---------------------------------------------------------------------
    if (n_accepted > 0) {
        const Real spot_radius = sp.spot_radius;
        const Real h_min = amrex::min(dx[0], dx[1]);
        // across a periodic seam the disc is measured to the nearest image of the landing
        const Real Lx = static_cast<Real>(nx) * dx[0];
        const Real Ly = static_cast<Real>(ny) * dx[1];
        for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            auto phi_arr  = phi.array(mfi);
            auto alb_arr  = albini_data.array(mfi);
            Array4<const Real> mask_arr;
            if (has_mask) { mask_arr = nonburnable->const_array(mfi); }

            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int /*k*/) noexcept
            {
                // Non-burnable cells never receive a spot stamp, even inside the
                // disc of a landing that fell on a burnable neighbour.
                if (has_mask && mask_arr(i, j, 0) > Real(0.5)) { return; }
                const Real ccx = prob_lo[0] + (i + Real(0.5)) * dx[0];
                const Real ccy = prob_lo[1] + (j + Real(0.5)) * dx[1];

                Real phi_new  = phi_arr(i, j, 0, 0);
                bool spotted  = false;
                Real hz_here  = 0.0;
                Real n_brands = 0.0;
                Real max_d    = alb_arr(i, j, 0, 2);

                for (int n = 0; n < nland; ++n) {
                    if (p_ok[n] == 0) { continue; }
                    Real ddx = ccx - p_lx[n];
                    Real ddy = ccy - p_ly[n];
                    if (per_x) { ddx -= Lx * std::floor(ddx / Lx + Real(0.5)); }
                    if (per_y) { ddy -= Ly * std::floor(ddy / Ly + Real(0.5)); }
                    const Real d   = std::sqrt(ddx*ddx + ddy*ddy);
                    // Signed distance of the spot disc: normalized by the
                    // radius in the [-1, 1] convention (as initialize_ignition
                    // does), in metres on the level-set path; the landing
                    // cell is stamped whatever the radius
                    const Real sdf_val = albini_spot_stamp(d, spot_radius, i == p_li[n] && j == p_lj[n],
                                                           h_min, phi_normalized);
                    if (sdf_val <= Real(0.0)) {
                        phi_new = amrex::min(phi_new, sdf_val);
                        spotted = true;
                    }
                    if (i == p_lsi[n] && j == p_lsj[n]) {
                        hz_here   = p_lhz[n];
                        n_brands += 1.0;
                        max_d     = amrex::max(max_d, p_ldist[n]);
                    }
                }

                phi_arr(i, j, 0, 0) = phi_new;
                if (spotted) { alb_arr(i, j, 0, 3) = 1.0; }   // active spot flag; the fuel is left as it is
                if (n_brands > Real(0.0)) {
                    alb_arr(i, j, 0, 0)  = hz_here;    // lofting height
                    alb_arr(i, j, 0, 1) += n_brands;   // brand count
                    alb_arr(i, j, 0, 2)  = max_d;      // max landing dist
                }
            });
        }
    }
    // The kernels above read the device vectors, which are freed on return.
    Gpu::streamSynchronize();

    // Clamp phi to [-1, 1] after all spotting stamps. Only in the normalized
    // convention: on the level-set path phi is a signed distance in metres.
    if (phi_normalized && n_accepted > 0) {
        for (amrex::MFIter mfi(phi); mfi.isValid(); ++mfi) {
            auto p = phi.array(mfi);
            amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (const amrex::IntVect& iv) noexcept {
                p(iv) = amrex::max(static_cast<amrex::Real>(-1.0), static_cast<amrex::Real>(amrex::min(static_cast<amrex::Real>(p(iv)), static_cast<amrex::Real>(1.0))));
            });
        }
    }

    // Every fire-grid exchange goes through fire_fill_boundary, which also
    // copies the nearest interior value into the ghosts outside a
    // non-periodic face; FillBoundary alone leaves those untouched.
    fire_fill_boundary(phi, geom);

    if (fire_debug) { print_summary(max_dist, phi.min(0)); }
}

#endif
