#include <ERF_VegetationIgnition.H>
#include <ERF_FireIgnition.H>

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>
#include <AMReX_Reduce.H>

using namespace amrex;

VegetationIgnition::VegetationIgnition (const BoxArray& ba, const DistributionMapping& dm,
                                        Real flux_min, Real heat)
    : m_flux_min(flux_min), m_heat(heat), m_load(std::make_unique<MultiFab>(ba, dm, 1, 0))
{
    m_load->setVal(0.0_rt);
    Print() << "[FIRE] Structure ignition: burning structures ignite vegetation at "
            << m_heat * 1.0e-6 << " MJ/m2 above " << m_flux_min * 1.0e-3 << " kW/m2 (dry fuel)\n";
}

Long VegetationIgnition::advance (const MultiFab& flux, const MultiFab& nonburnable,
                                  const MultiFab* fuel_load, const MultiFab* moisture,
                                  Real m_uniform, Real time_new, Real dt,
                                  const Geometry& geom, bool normalized,
                                  MultiFab& phi, MultiFab& arrival_time)
{
    const Real q_min = m_flux_min;
    const Real heat  = m_heat;
    // a disc of half a cell: the cell alone
    const Real radius = 0.5_rt * amrex::min(geom.CellSize(0), geom.CellSize(1));
    const int  ns     = ignition_stamp_reach(geom, radius, normalized);
    MultiFab flag(phi.boxArray(), phi.DistributionMap(), 1, IntVect(AMREX_D_DECL(ns, ns, 0)));
    flag.setVal(0.0_rt);

    ReduceOps<ReduceOpSum> ops;
    ReduceData<Long> data(ops);
    for (MFIter mfi(*m_load, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        auto const& load = m_load->array(mfi);
        auto const& f    = flag.array(mfi);
        auto const& p    = phi.const_array(mfi);
        auto const& at   = arrival_time.array(mfi);
        auto const& q    = flux.const_array(mfi);
        auto const& nb   = nonburnable.const_array(mfi);
        const bool has_w = (fuel_load != nullptr);
        const bool has_m = (moisture != nullptr);
        auto const w = has_w ? fuel_load->const_array(mfi) : Array4<const Real>{};
        auto const m = has_m ? moisture->const_array(mfi) : Array4<const Real>{};
        ops.eval(bx, data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> GpuTuple<Long> {
            if (nb(i, j, k) > 0.5_rt || p(i, j, k) < 0.0_rt || at(i, j, k) >= 0.0_rt) { return {0}; }
            if (has_w && w(i, j, k) <= 0.0_rt) { return {0}; }
            load(i, j, k) += erf_vegetation_ignition::load_increment(
                q(i, j, k), q_min, has_m ? m(i, j, k, 0) : m_uniform, dt);
            if (load(i, j, k) < heat) { return {0}; }
            f(i, j, k)  = 1.0_rt;
            at(i, j, k) = time_new;
            return {1};
        });
    }
    Long n = amrex::get<0>(data.value(ops));
    ParallelDescriptor::ReduceLongSum(n);
    if (n > 0) {
        fire_fill_boundary(flag, geom);
        stamp_flagged_cells(phi, flag, &nonburnable, geom, radius, normalized);
    }
    return n;
}
