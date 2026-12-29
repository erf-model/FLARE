#ifndef ERF_GROUND_SURFACE_H
#define ERF_GROUND_SURFACE_H

/** The terrain's height under a structure model's points, on a fitted, an immersed or a flat ground. */

#include <memory>
#include <vector>

#include <AMReX_FArrayBox.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

namespace erf_conductors {

class GroundSurface
{
public:
    /** Take the height [m] of an immersed terrain at the mesh's nodes (StructureInit::immersed_terrain_surface). */
    void set (const amrex::FArrayBox& surface, const amrex::Geometry& geom);
    /** Whether set() gave a surface. */
    bool given () const { return m_height != nullptr; }
    /**
     * The terrain height (m) under each point: pos holds 3 coordinates per point (m); h receives one height per
     * point, from the immersed surface when one was given, else from z_phys_nd's bottom node plane, or prob_lo z
     * without terrain.
     */
    void heights (const amrex::MultiFab* z_phys_nd, const amrex::Geometry& geom, const std::vector<amrex::Real>& pos,
                  std::vector<amrex::Real>& h) const;

private:
    std::unique_ptr<amrex::FArrayBox> m_height;
    amrex::Geometry m_geom;
};

} // namespace erf_conductors

#endif
