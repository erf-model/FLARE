#include "ERF_GroundSurface.H"

#include "ERF_ActuatorSampling.H"

#include <AMReX_Gpu.H>

#include <algorithm>
#include <cmath>

using namespace amrex;

namespace erf_conductors {

void GroundSurface::set (const FArrayBox& surface, const Geometry& geom)
{
    m_height = std::make_unique<FArrayBox>(surface.box(), 1, The_Pinned_Arena());
    // the surface may have just been filled by a kernel (init_terrain_surface): let it finish before the host reads it
    Gpu::streamSynchronize();
    m_height->template copy<RunOn::Host>(surface, 0, 0, 1);
    m_geom = geom;
}

void GroundSurface::heights (const MultiFab* z_phys_nd, const Geometry& geom, const std::vector<Real>& pos, std::vector<Real>& h) const
{
    if (!m_height) {
        erf_actuator::terrain_heights(z_phys_nd, geom, pos, h);
        return;
    }
    // bilinear between the surface's nodes, the cell's four corners, as on a fitted mesh's bottom
    const Box& b = m_height->box();
    const int k = b.smallEnd(2);
    const auto plo = m_geom.ProbLoArray();
    const auto dxi = m_geom.InvCellSizeArray();
    const auto s = m_height->const_array();
    const std::vector<Real> wpos = erf_actuator::wrap_periodic(pos, geom);
    h.resize(pos.size() / 3);
    for (std::size_t p = 0; p < h.size(); ++p) {
        const Real xi = (wpos[3*p] - plo[0]) * dxi[0], yi = (wpos[3*p+1] - plo[1]) * dxi[1];
        const int i = std::clamp(static_cast<int>(std::floor(xi)), b.smallEnd(0), b.bigEnd(0) - 1);
        const int j = std::clamp(static_cast<int>(std::floor(yi)), b.smallEnd(1), b.bigEnd(1) - 1);
        const Real wx = xi - static_cast<Real>(i), wy = yi - static_cast<Real>(j);
        h[p] = (Real(1.0) - wy) * ((Real(1.0) - wx) * s(i, j, k) + wx * s(i+1, j, k)) + wy * ((Real(1.0) - wx) * s(i, j+1, k) + wx * s(i+1, j+1, k));
    }
}

} // namespace erf_conductors
