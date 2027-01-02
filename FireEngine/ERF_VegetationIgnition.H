#ifndef ERF_VEGETATIONIGNITION_H
#define ERF_VEGETATIONIGNITION_H

#include <memory>

#include <AMReX_MultiFab.H>
#include <AMReX_Geometry.H>

/**
 * @file ERF_VegetationIgnition.H
 * @brief Vegetation ignited by the heat of burning structures
 *        (erf.fire.structures.ignition.veg_ignition).
 *
 * A bed of litter under a constant heat flux q ignites after a time t with
 * 1/t linear in q (Mindykowski et al. 2011, doi:10.1016/j.firesaf.2010.09.003,
 * Figures 3b and 5), so (q - q_min) t is a constant E of the fuel. Here the
 * flux changes in time and the product becomes the integral of q - q_min over
 * the time it is positive; the cell ignites when that reaches E.
 *
 * Moisture raises E by the ratio of Rothermel's (1972) heats of preignition,
 * 1 + (1116/250) M with M the moisture of the 1-hour fuel. The load is divided
 * by that ratio as it is added, so a moisture that changes is followed.
 */
namespace erf_vegetation_ignition {

/// Heat needed by fuel of moisture m (a fraction) over that of dry fuel
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real moisture_ratio (amrex::Real m) noexcept
{
    return amrex::Real(1.0) + amrex::Real(1116.0 / 250.0) * amrex::max(m, amrex::Real(0.0));
}

/// Dry-fuel heat load [J/m2] that a flux q [W/m2] adds in dt [s]
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real load_increment (amrex::Real q, amrex::Real q_min, amrex::Real m, amrex::Real dt) noexcept
{
    return amrex::max(q - q_min, amrex::Real(0.0)) * dt / moisture_ratio(m);
}

} // namespace erf_vegetation_ignition

/**
 * @brief The heat load of the vegetation and its ignition rule. The load is
 *        state: the checkpoint writes and reads load_field().
 *
 * Every method that launches a kernel is public (nvcc rejects an extended
 * device lambda in a private member function).
 */
class VegetationIgnition
{
public:
    VegetationIgnition (const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                        amrex::Real flux_min, amrex::Real heat);

    /// Dry-fuel heat load above flux_min on every cell [J/m2]
    const amrex::MultiFab* load_field () const { return m_load.get(); }
    amrex::MultiFab*       load_field_mut ()   { return m_load.get(); }

    /**
     * @brief Add the flux of a step and ignite the cells that reach the load.
     *
     * A cell ignites when it is ahead of the front (phi >= 0), burnable, holds
     * fuel and has not burned. It is lit as a disc of half a cell with
     * stamp_flagged_cells(), which on the level-set path also writes the
     * distance around it so that the fire does not go out, and its arrival
     * time is the end of the step. Collective.
     *
     * @param[in]     flux         Incident flux of the burning structures [W/m2]
     * @param[in]     nonburnable  1 where nothing burns
     * @param[in]     fuel_load    Fuel load [kg/m2], or null
     * @param[in]     moisture     1-hour fuel moisture in component 0, or null
     * @param[in]     m_uniform    Moisture where moisture is null
     * @param[in]     normalized   phi runs over [-1, 1] instead of metres
     * @return        Number of cells ignited in the step
     */
    amrex::Long advance (const amrex::MultiFab& flux, const amrex::MultiFab& nonburnable,
                         const amrex::MultiFab* fuel_load, const amrex::MultiFab* moisture,
                         amrex::Real m_uniform, amrex::Real time_new, amrex::Real dt,
                         const amrex::Geometry& geom, bool normalized,
                         amrex::MultiFab& phi, amrex::MultiFab& arrival_time);

private:
    amrex::Real                      m_flux_min;   // [W/m2]
    amrex::Real                      m_heat;       // [J/m2]
    std::unique_ptr<amrex::MultiFab> m_load;       // [J/m2]
};

#endif
