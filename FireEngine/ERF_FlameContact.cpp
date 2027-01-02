#include <ERF_FlameContact.H>

#include <AMReX_GpuContainers.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <limits>

using namespace amrex;
using namespace erf_flame_contact;

void FlameContact::clear ()
{
    m_flames.clear();
    m_px.clear();
    m_py.clear();
}

Real FlameContact::longest_reach () const noexcept
{
    Real r = 0.0_rt;
    for (const Flame& f : m_flames) { r = std::max(r, f.reach); }
    return r;
}

void FlameContact::add_flame (int id, Real q, Real u, Real v,
                              const std::vector<int>& fi, const std::vector<int>& fj,
                              const Geometry& geom)
{
    const Real speed = std::sqrt(u * u + v * v);
    if (fi.empty() || q <= 0.0_rt || speed <= 0.0_rt) { return; }

    const Real dx = geom.CellSize(0);
    const Real dy = geom.CellSize(1);
    const Real D  = std::sqrt(static_cast<Real>(fi.size()) * dx * dy);
    const Real m  = mass_flux(q, m_dHc);

    Flame f;
    f.id = id;
    f.ex = u / speed;
    f.ey = v / speed;
    f.reach = flame_length(m, D) * sin_tilt(speed, m, D);
    if (f.reach <= 0.0_rt) { return; }

    f.c0 = static_cast<int>(m_px.size());
    f.xlo = f.ylo = std::numeric_limits<Real>::max();
    f.xhi = f.yhi = std::numeric_limits<Real>::lowest();
    for (std::size_t c = 0; c < fi.size(); ++c) {
        const Real x = geom.ProbLo(0) + (static_cast<Real>(fi[c]) + 0.5_rt) * dx;
        const Real y = geom.ProbLo(1) + (static_cast<Real>(fj[c]) + 0.5_rt) * dy;
        m_px.push_back(x);
        m_py.push_back(y);
        f.xlo = std::min(f.xlo, x - 0.5_rt * dx);
        f.xhi = std::max(f.xhi, x + 0.5_rt * dx);
        f.ylo = std::min(f.ylo, y - 0.5_rt * dy);
        f.yhi = std::max(f.yhi, y + 0.5_rt * dy);
    }
    f.c1 = static_cast<int>(m_px.size());
    // grown by a cell for the points whose own length overlaps the tip
    f.xlo += std::min(f.ex * f.reach, 0.0_rt) - dx;
    f.xhi += std::max(f.ex * f.reach, 0.0_rt) + dx;
    f.ylo += std::min(f.ey * f.reach, 0.0_rt) - dy;
    f.yhi += std::max(f.ey * f.reach, 0.0_rt) + dy;
    m_flames.push_back(f);
}

void FlameContact::surrounding_wind (const MultiFab& wind, const MultiFab& structure_id,
                                     const std::vector<Real>& release,
                                     const std::vector<std::vector<int>>& foot_i,
                                     const std::vector<std::vector<int>>& foot_j,
                                     const Box& domain, int width,
                                     std::vector<Real>& u, std::vector<Real>& v)
{
    u.assign(release.size(), 0.0_rt);
    v.assign(release.size(), 0.0_rt);

    // The structures in groups of about max_cells cells: who they are, the
    // cells read for each and where these start in the group's list
    const int max_cells = 350000;
    const int ncomp = 3;   // u, v and 1 on open ground
    std::size_t next = 1;
    while (next < release.size()) {
        std::vector<std::size_t> who;
        std::vector<Box> area;
        std::vector<int> start;
        int total = 0;
        for (; next < release.size() && total < max_cells; ++next) {
            const auto& fi = foot_i[next];
            const auto& fj = foot_j[next];
            if (release[next] <= 0.0_rt || fi.empty()) { continue; }
            const auto ii = std::minmax_element(fi.begin(), fi.end());
            const auto jj = std::minmax_element(fj.begin(), fj.end());
            const int k0 = domain.smallEnd(2);
            Box b(IntVect(AMREX_D_DECL(*ii.first - width, *jj.first - width, k0)),
                  IntVect(AMREX_D_DECL(*ii.second + width, *jj.second + width, k0)));
            b &= domain;
            who.push_back(next);
            area.push_back(b);
            start.push_back(total);
            total += static_cast<int>(b.numPts());
        }
        if (total == 0) { continue; }

        // every cell by the rank that owns it
        Gpu::DeviceVector<Real> d_w(static_cast<std::size_t>(total) * ncomp, 0.0_rt);
        Real* p_w = d_w.data();
        for (MFIter mfi(structure_id); mfi.isValid(); ++mfi) {
            auto const& id = structure_id.const_array(mfi);
            auto const& w  = wind.const_array(mfi);
            for (std::size_t n = 0; n < who.size(); ++n) {
                const Box bx = mfi.validbox() & area[n];
                if (!bx.ok()) { continue; }
                const int i0 = area[n].smallEnd(0);
                const int j0 = area[n].smallEnd(1);
                const int nx = area[n].length(0);
                const int off = start[n];
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    const int c = (off + (j - j0) * nx + (i - i0)) * ncomp;
                    p_w[c]     = w(i, j, k, 0);
                    p_w[c + 1] = w(i, j, k, 1);
                    p_w[c + 2] = (id(i, j, k) < 0.5_rt) ? 1.0_rt : 0.0_rt;
                });
            }
        }
        Gpu::streamSynchronize();
        std::vector<Real> h_w(d_w.size());
        Gpu::copy(Gpu::deviceToHost, d_w.begin(), d_w.end(), h_w.begin());
        ParallelDescriptor::ReduceRealSum(h_w.data(), static_cast<int>(h_w.size()));

        for (std::size_t n = 0; n < who.size(); ++n) {
            const int npts = static_cast<int>(area[n].numPts());
            Real su = 0.0_rt, sv = 0.0_rt, so = 0.0_rt, au = 0.0_rt, av = 0.0_rt;
            for (int c = 0; c < npts; ++c) {
                const Real* r = h_w.data() + static_cast<std::size_t>(start[n] + c) * ncomp;
                au += r[0];
                av += r[1];
                su += r[0] * r[2];
                sv += r[1] * r[2];
                so += r[2];
            }
            const bool open = so > 0.5_rt;
            const Real cnt = open ? so : static_cast<Real>(npts);
            u[who[n]] = (open ? su : au) / cnt;
            v[who[n]] = (open ? sv : av) / cnt;
        }
    }
}

void FlameContact::lay_flux (MultiFab& flux_in, const MultiFab& structure_id, const Geometry& geom) const
{
    if (m_flames.empty()) { return; }

    Gpu::DeviceVector<Real> d_px(m_px.size()), d_py(m_py.size());
    Gpu::copy(Gpu::hostToDevice, m_px.begin(), m_px.end(), d_px.begin());
    Gpu::copy(Gpu::hostToDevice, m_py.begin(), m_py.end(), d_py.begin());
    const Real* px = d_px.data();
    const Real* py = d_py.data();
    const Real dx = geom.CellSize(0);
    const Real dy = geom.CellSize(1);
    const Real flux = m_flux;
    const auto prob_lo = geom.ProbLoArray();
    for (MFIter mfi(flux_in, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        // only the flames that reach this box
        const Real bxlo = prob_lo[0] + static_cast<Real>(bx.smallEnd(0)) * dx;
        const Real bxhi = prob_lo[0] + static_cast<Real>(bx.bigEnd(0) + 1) * dx;
        const Real bylo = prob_lo[1] + static_cast<Real>(bx.smallEnd(1)) * dy;
        const Real byhi = prob_lo[1] + static_cast<Real>(bx.bigEnd(1) + 1) * dy;
        std::vector<Flame> hits;
        for (const Flame& f : m_flames) {
            if (f.xhi >= bxlo && f.xlo <= bxhi && f.yhi >= bylo && f.ylo <= byhi) { hits.push_back(f); }
        }
        if (hits.empty()) { continue; }
        const int nf = static_cast<int>(hits.size());
        Gpu::DeviceVector<Flame> d_f(hits.size());
        Gpu::copy(Gpu::hostToDevice, hits.begin(), hits.end(), d_f.begin());
        const Flame* p_f = d_f.data();
        auto const& q  = flux_in.array(mfi);
        auto const& id = structure_id.const_array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const int  sid = static_cast<int>(id(i, j, k) + 0.5_rt);
            const Real x = prob_lo[0] + (static_cast<Real>(i) + 0.5_rt) * dx;
            const Real y = prob_lo[1] + (static_cast<Real>(j) + 0.5_rt) * dy;
            Real share = 0.0_rt;
            for (int n = 0; n < nf; ++n) {
                if (p_f[n].id == sid) { continue; }
                share = amrex::max(share, coverage(p_f[n], px, py, x, y, dx, dy));
            }
            q(i, j, k) += share * amrex::max(flux - q(i, j, k), 0.0_rt);
        });
        Gpu::streamSynchronize();   // d_f goes out of scope here
    }
}
