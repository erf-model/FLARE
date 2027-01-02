// Flame contact from a burning structure: the wind-blown flame as a tilted
// cylinder, and the heat flux of the cells it covers.
//
// With erf.fire.structures.ignition.flame_contact a burning structure of
// StructureIgnition carries a flame. Its length follows from the structure's
// heat release now (Thomas 1963, wood cribs, no wind), its tilt from the wind
// around it (the American Gas Association rule as used in FERC 2013). The
// flame covers the ground within L sin(theta) straight downwind of the
// footprint, and the cells it covers receive flame_flux_W_m2. A cell the
// flame covers in part takes the covered share, so the reach is not rounded
// to whole fire cells and the flux is continuous in the wind speed and the
// heat release.
//
// References:
//   Thomas, P. H. (1963). The size of flames from natural fires. Symposium
//     (International) on Combustion 9, 844-859.
//     doi:10.1016/S0082-0784(63)80091-0. Equation 12(ii).
//   FERC (2013). Docket AD13-4, report on LNG fire models: the American Gas
//     Association tilt correlation, equation 7.

#ifndef ERF_FLAME_CONTACT_H
#define ERF_FLAME_CONTACT_H

#include <AMReX_Algorithm.H>
#include <AMReX_Math.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <vector>

namespace erf_flame_contact {

/// Density of the ambient air in both correlations [kg/m3]
inline constexpr amrex::Real rho_air = amrex::Real(1.2);
/// Gravitational acceleration [m/s2]
inline constexpr amrex::Real grav = amrex::Real(9.81);

/// Mass of volatiles released per unit floor area and time [kg/m2/s]
inline amrex::Real mass_flux (amrex::Real q_W_m2, amrex::Real dHc_J_kg) noexcept
{
    return q_W_m2 / dHc_J_kg;
}

/**
 * @brief Flame length L [m] in still air, Thomas (1963) equation 12(ii):
 *        L / D = 42 [m / (rho_air sqrt(g D))]^0.61.
 *
 * @param m  Mass flux of volatiles [kg/m2/s]
 * @param D  Side of the square with the area of the footprint [m]
 */
inline amrex::Real flame_length (amrex::Real m, amrex::Real D) noexcept
{
    using amrex::Real;
    if (m <= Real(0.0) || D <= Real(0.0)) { return Real(0.0); }
    return Real(42.0) * D * std::pow(m / (rho_air * std::sqrt(grav * D)), Real(0.61));
}

/**
 * @brief Sine of the flame's tilt from the vertical, the American Gas
 *        Association rule: cos(theta) = 1 / sqrt(u*), with
 *        u* = u / (m g D / rho_air)^(1/3), upright for u* <= 1.
 */
inline amrex::Real sin_tilt (amrex::Real u, amrex::Real m, amrex::Real D) noexcept
{
    using amrex::Real;
    if (m <= Real(0.0) || D <= Real(0.0)) { return Real(0.0); }
    const Real ustar = u / std::cbrt(m * grav * D / rho_air);
    return (ustar > Real(1.0)) ? std::sqrt(Real(1.0) - Real(1.0) / ustar) : Real(0.0);
}

/// One flame on the ground plane: the footprint cells c0..c1-1 of a list, each
/// swept downwind over the reach
struct Flame
{
    amrex::Real ex = 1.0, ey = 0.0;   ///< Unit vector along the wind
    amrex::Real reach = 0.0;          ///< Ground the flame covers past the footprint, along the wind [m]
    amrex::Real xlo = 0.0, xhi = 0.0, ylo = 0.0, yhi = 0.0; ///< Box that holds the footprint and the flame [m]
    int c0 = 0, c1 = 0;               ///< Its footprint cells in the list of cell centres
    int id = 0;                       ///< The structure the flame belongs to
};

/**
 * @brief Distance from the point (x, y) straight upwind to a footprint cell
 *        centred on (cx, cy); 0 inside it, 1e30 if the line misses it.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real upwind_distance (const Flame& f, amrex::Real x, amrex::Real y, amrex::Real cx, amrex::Real cy,
                             amrex::Real dx, amrex::Real dy) noexcept
{
    using amrex::Real;
    // the line (x, y) - t e enters and leaves each pair of faces at t; a
    // component of e at zero is floored, so nothing divides by zero
    constexpr Real tiny = Real(1.0e-10);
    const Real ax = amrex::max(amrex::Math::abs(f.ex), tiny);
    const Real ay = amrex::max(amrex::Math::abs(f.ey), tiny);
    const Real rx = (f.ex < Real(0.0)) ? (cx - x) : (x - cx);
    const Real ry = (f.ey < Real(0.0)) ? (cy - y) : (y - cy);
    const Real t0 = amrex::max((rx - Real(0.5) * dx) / ax, (ry - Real(0.5) * dy) / ay, Real(0.0));
    const Real t1 = amrex::min((rx + Real(0.5) * dx) / ax, (ry + Real(0.5) * dy) / ay);
    return (t1 > t0) ? t0 : Real(1.0e30);
}

/// Points per side of a fire cell at which the cover of a flame is read
inline constexpr int n_sub = 4;

/**
 * @brief Share of a fire cell the flame covers, in [0, 1].
 *
 * Read at n_sub x n_sub points of the cell: each is in the flame when the
 * footprint lies within the reach straight upwind of it. Each point stands
 * for its own length along the wind, so the share grows continuously with the
 * reach. Exact for a footprint and a wind along the grid axes.
 *
 * @param f        The flame
 * @param px, py   Centres of the footprint cells of all flames [m]
 * @param x, y     Centre of the cell [m]
 * @param dx, dy   Size of the cells [m]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real coverage (const Flame& f, const amrex::Real* px, const amrex::Real* py,
                      amrex::Real x, amrex::Real y, amrex::Real dx, amrex::Real dy) noexcept
{
    using amrex::Real;
    if (f.reach <= Real(0.0) || x + Real(0.5) * dx < f.xlo || x - Real(0.5) * dx > f.xhi
        || y + Real(0.5) * dy < f.ylo || y - Real(0.5) * dy > f.yhi) { return Real(0.0); }
    const Real sx = dx / Real(n_sub);
    const Real sy = dy / Real(n_sub);
    const Real h  = amrex::Math::abs(f.ex) * sx + amrex::Math::abs(f.ey) * sy;
    Real sum = Real(0.0);
    for (int b = 0; b < n_sub; ++b) {
        for (int a = 0; a < n_sub; ++a) {
            const Real qx = x - Real(0.5) * dx + (Real(a) + Real(0.5)) * sx;
            const Real qy = y - Real(0.5) * dy + (Real(b) + Real(0.5)) * sy;
            Real d = Real(1.0e30);
            for (int c = f.c0; c < f.c1; ++c) {
                d = amrex::min(d, upwind_distance(f, qx, qy, px[c], py[c], dx, dy));
            }
            // the point stands for the length h about it, less what lies in the footprint
            const Real lo = amrex::max(d - Real(0.5) * h, Real(0.0));
            const Real len = amrex::min(h, d + Real(0.5) * h);
            sum += amrex::max(Real(0.0), amrex::min(Real(1.0), (f.reach - lo) / len));
        }
    }
    return sum / Real(n_sub * n_sub);
}

} // namespace erf_flame_contact

/**
 * @brief Builds the flames of the burning structures and lays their heat flux
 *        on the fire grid. The flames are built anew every step from the
 *        burning structures and the wind, so a restart needs nothing from the
 *        checkpoint but the inputs the run had.
 */
class FlameContact
{
public:
    /**
     * @param dHc_J_kg   Heat of combustion of the volatiles [J/kg]
     * @param flux_W_m2  Heat flux inside a flame [W/m2]
     */
    FlameContact (amrex::Real dHc_J_kg, amrex::Real flux_W_m2) noexcept
        : m_dHc(dHc_J_kg), m_flux(flux_W_m2) {}

    /// Forget the flames of the last step
    void clear ();

    /// Flames that reach past their own footprint, and the longest reach [m]
    int count () const noexcept { return static_cast<int>(m_flames.size()); }
    amrex::Real longest_reach () const noexcept;

    /**
     * @brief Add the flame of one structure, unless it is upright or out
     *
     * @param id       Structure id
     * @param q        Its heat release now [W/m2]
     * @param u, v     Wind around it [m/s]
     * @param fi, fj   Its footprint cells
     * @param geom     Geometry of the fire grid
     */
    void add_flame (int id, amrex::Real q, amrex::Real u, amrex::Real v,
                    const std::vector<int>& fi, const std::vector<int>& fj,
                    const amrex::Geometry& geom);

    [[nodiscard]] const std::vector<erf_flame_contact::Flame>& flames () const noexcept { return m_flames; }
    /// Centres of the footprint cells of the flames [m]
    [[nodiscard]] const std::vector<amrex::Real>& cell_x () const noexcept { return m_px; }
    [[nodiscard]] const std::vector<amrex::Real>& cell_y () const noexcept { return m_py; }

    /**
     * @brief Collective. The wind (u, v) around every structure with
     *        release[s] > 0 (index 0 unused), the same on every rank
     *
     * The mean over the open ground (no structure) within width cells of the
     * footprint's bounding box. The footprint itself is left out: where the
     * buildings are resolved in the flow the air inside them is nearly at
     * rest. A structure without open ground there takes the mean over all the
     * cells. The sum is taken in the order of the cells whatever the boxes
     * and ranks. Periodic images are not read. The structures are gathered in
     * groups of about a million values, which bounds the memory.
     */
    static void surrounding_wind (const amrex::MultiFab& wind, const amrex::MultiFab& structure_id,
                                  const std::vector<amrex::Real>& release,
                                  const std::vector<std::vector<int>>& foot_i,
                                  const std::vector<std::vector<int>>& foot_j,
                                  const amrex::Box& domain, int width,
                                  std::vector<amrex::Real>& u, std::vector<amrex::Real>& v);

    /**
     * @brief Put the flux of the flames on the cells they cover
     *
     * The covered share of a cell takes the flame flux in place of the flux
     * already in flux_in (the radiation), the rest keeps it: the flame flux
     * holds both parts. A flux already above the flame's stays. Where flames
     * overlap the largest share counts. The cells of the structure a flame
     * belongs to are left out.
     */
    void lay_flux (amrex::MultiFab& flux_in, const amrex::MultiFab& structure_id,
                   const amrex::Geometry& geom) const;

private:
    amrex::Real m_dHc;
    amrex::Real m_flux;
    std::vector<erf_flame_contact::Flame> m_flames;
    std::vector<amrex::Real> m_px, m_py;
};

#endif
