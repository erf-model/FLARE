/**
 * @file ERF_FireRadiation.cpp
 * @brief The fire's radiation on a conductor: the burning fire cells as point sources
 */
#include "ERF_FireRadiation.H"
#include "ERF_GroundSurface.H"
#include "ERF_LineHeatBalance.H"

#include "ERF_ActuatorSampling.H"

#include <ERF_StructureModel.H>

#include <AMReX_FArrayBox.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

using namespace amrex;

namespace erf_conductors {

namespace { constexpr double pi = 3.14159265358979323846; }

std::vector<FireSource> gather_fire_sources (const StructureFire& fire, const std::array<double,3>& lo,
                                             const std::array<double,3>& hi, double reach, const std::array<double,2>& period,
                                             const std::string& keys)
{
    std::vector<double> mine;   // x, y, Q per source
    if (fire.heat_release != nullptr) {
        const MultiFab& q = *fire.heat_release;
        const auto plo = fire.geom.ProbLoArray();
        const auto dx = fire.geom.CellSizeArray();
        const double dA = static_cast<double>(dx[0]) * static_cast<double>(dx[1]);
        for (MFIter mfi(q); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            // the box on the host (ghost cells included, component 0): the fire's fields live in device memory on
            // a GPU build; dtoh_memcpy waits for the copy
            const FArrayBox& src = q[mfi];
            FArrayBox h(src.box(), 1, The_Pinned_Arena());
            Gpu::dtoh_memcpy(h.dataPtr(), src.dataPtr(0), h.nBytes());
            const auto a = h.const_array();
            const auto lo3 = lbound(bx), hi3 = ubound(bx);
            for (int k = lo3.z; k <= hi3.z; ++k) {
                for (int j = lo3.y; j <= hi3.y; ++j) {
                    for (int i = lo3.x; i <= hi3.x; ++i) {
                        const double v = static_cast<double>(a(i, j, k));
                        if (!std::isfinite(v)) {
                            Abort(keys + "*: the fire's heat release is not finite in fire cell (" +
                                  std::to_string(i) + ", " + std::to_string(j) + ")");
                        }
                        if (!(v > 0.0)) { continue; }
                        const double x = static_cast<double>(plo[0]) + (i + 0.5) * static_cast<double>(dx[0]);
                        const double y = static_cast<double>(plo[1]) + (j + 0.5) * static_cast<double>(dx[1]);
                        // the distance wraps in a periodic direction: no cell is left out there
                        const bool far_x = !(period[0] > 0.0) && (x < lo[0] - reach || x > hi[0] + reach);
                        const bool far_y = !(period[1] > 0.0) && (y < lo[1] - reach || y > hi[1] + reach);
                        if (reach >= 0.0 && (far_x || far_y)) { continue; }
                        mine.insert(mine.end(), {x, y, v * dA});
                    }
                }
            }
        }
    }
    // every rank gets every rank's sources
    const int nprocs = ParallelDescriptor::NProcs();
    if (mine.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        Abort(keys + "cutoff_radius: too many burning fire cells on one rank; set it smaller");
    }
    const int n = static_cast<int>(mine.size());
    std::vector<int> counts(static_cast<std::size_t>(nprocs), 0), disp(static_cast<std::size_t>(nprocs), 0);
    // a sum, not ParallelAllGather::AllGather: that leaves counts as it was in a build without MPI
    counts[static_cast<std::size_t>(ParallelDescriptor::MyProc())] = n;
    ParallelDescriptor::ReduceIntSum(counts.data(), nprocs);
    Long sum = 0;
    for (int r = 0; r < nprocs; ++r) { sum += counts[static_cast<std::size_t>(r)]; }
    if (sum > static_cast<Long>(std::numeric_limits<int>::max())) {
        Abort(keys + "cutoff_radius: too many burning fire cells to gather; set it smaller");
    }
    int total = 0;
    for (int r = 0; r < nprocs; ++r) { disp[static_cast<std::size_t>(r)] = total; total += counts[static_cast<std::size_t>(r)]; }
    std::vector<double> all(static_cast<std::size_t>(total));
    const int root = ParallelDescriptor::IOProcessorNumber();
    ParallelDescriptor::Gatherv(mine.data(), n, all.data(), counts, disp, root);
    if (total > 0) { ParallelDescriptor::Bcast(all.data(), static_cast<std::size_t>(total), root); }
    std::vector<FireSource> src(static_cast<std::size_t>(total / 3));
    for (std::size_t j = 0; j < src.size(); ++j) { src[j] = FireSource{all[3*j], all[3*j+1], 0.0, all[3*j+2]}; }
    // one order whatever the boxes and ranks, so that the sums do not depend on the decomposition
    std::sort(src.begin(), src.end(), [] (const FireSource& a, const FireSource& b) {
        if (a.y != b.y) { return a.y < b.y; }
        if (a.x != b.x) { return a.x < b.x; }
        return a.Q < b.Q;
    });
    return src;
}

std::vector<double> fire_irradiance (const std::vector<double>& nodes, const std::vector<double>& tangents,
                                     const std::vector<FireSource>& sources, double radiative_fraction,
                                     double cutoff, double r_min2, const std::array<double,2>& period)
{
    // the nearest image's offset in a periodic direction
    auto image = [] (double d, double L) { return (L > 0.0) ? d - L * std::round(d / L) : d; };
    const std::size_t n = nodes.size() / 3;
    std::vector<double> E(n, 0.0);
    const double cut2 = (cutoff > 0.0) ? cutoff * cutoff : std::numeric_limits<double>::infinity();
    for (std::size_t m = 0; m < n; ++m) {
        const double tx = tangents[3*m], ty = tangents[3*m+1], tz = tangents[3*m+2];
        double sum = 0.0;
        for (const FireSource& s : sources) {
            const double rx = image(nodes[3*m] - s.x, period[0]), ry = image(nodes[3*m+1] - s.y, period[1]), rz = nodes[3*m+2] - s.z;
            const double r2 = rx * rx + ry * ry + rz * rz;
            if (r2 > cut2) { continue; }
            // sin of the angle between the ray and the axis: |t x r| / |r|
            double sin_psi = 1.0;
            if (r2 > 0.0) {
                const double cx = ty * rz - tz * ry, cy = tz * rx - tx * rz, cz = tx * ry - ty * rx;
                sin_psi = std::min(1.0, std::sqrt((cx * cx + cy * cy + cz * cz) / r2));
            }
            sum += s.Q * sin_psi / (4.0 * pi * std::max(r2, r_min2));
        }
        E[m] = radiative_fraction * sum;
    }
    return E;
}

FireOnLines fire_on_lines (const StructureFire* fire, const std::vector<Real>& points, const ThermalSettings& s,
                           const GroundSurface& surface, const BoxArray& ba, const MultiFab* z_phys_nd,
                           const Geometry& geom, int lev, const std::string& keys)
{
    FireOnLines on;
    on.period = {{geom.isPeriodic(0) ? static_cast<double>(geom.ProbLength(0)) : 0.0,
                  geom.isPeriodic(1) ? static_cast<double>(geom.ProbLength(1)) : 0.0}};
    if (fire == nullptr || fire->heat_release == nullptr) { return on; }
    if (!s.radiative_fraction_given) {
        Abort(keys + "radiative_fraction is needed when the run has a fire (the fraction of its heat release it radiates)");
    }
    if (!(s.cutoff_radius > 0.0)) {
        Abort(keys + "cutoff_radius is needed (> 0, m) when the run has a fire: only burning cells within it of the "
              "lines are gathered every step");
    }
    std::array<double,3> lo{{std::numeric_limits<double>::max(), std::numeric_limits<double>::max(), std::numeric_limits<double>::max()}};
    std::array<double,3> hi{{-lo[0], -lo[1], -lo[2]}};
    for (std::size_t p = 0; p < points.size() / 3; ++p) {
        for (std::size_t d = 0; d < 3; ++d) {
            lo[d] = std::min(lo[d], static_cast<double>(points[3*p+d]));
            hi[d] = std::max(hi[d], static_cast<double>(points[3*p+d]));
        }
    }
    on.sources = gather_fire_sources(*fire, lo, hi, s.cutoff_radius, on.period, keys);
    on.r_min2 = static_cast<double>(fire->geom.CellSize(0)) * static_cast<double>(fire->geom.CellSize(1)) / pi;
    if (on.sources.empty()) { return on; }
    std::vector<Real> sp(3 * on.sources.size(), Real(0.0));
    for (std::size_t j = 0; j < on.sources.size(); ++j) {
        sp[3*j] = static_cast<Real>(on.sources[j].x);
        sp[3*j+1] = static_cast<Real>(on.sources[j].y);
    }
    if (z_phys_nd != nullptr && !surface.given()) {
        // the terrain under a source is read from level lev, which must cover it
        std::string outside;
        if (!erf_actuator::points_covered_by(ba, geom, sp, Real(0.0), outside, erf_actuator::CoverZ::Footprint)) {
            Abort(keys + "cutoff_radius: a burning fire cell lies outside the lines' anchor level " + std::to_string(lev) + " (" +
                  outside + "), whose terrain gives the fire's height there; refine that level over the fire or set "
                  "cutoff_radius to leave far cells out");
        }
    }
    std::vector<Real> h;
    surface.heights(z_phys_nd, geom, sp, h);
    for (std::size_t j = 0; j < on.sources.size(); ++j) { on.sources[j].z = static_cast<double>(h[j]) + s.source_height; }
    return on;
}

} // namespace erf_conductors
