/**
 * @file ERF_LineRatingModel.cpp
 * @brief The ratings along a line route as a structure model on ERF's structure coupling
 *
 * erf.structures.model = line_ratings selects it. It reads the flow and the fire at the start of a step and puts
 * nothing into the air: the flow is the same with the model and without it. It uses the actuator core's sampler only,
 * which reads the velocity at a place on the mesh, so, unlike the conductor model, it runs with map factors.
 */
#include <ERF_StructureModelRegistry.H>

#include "ERF_LineRatings.H"

#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Utility.H>

#include <string>
#include <vector>

using namespace amrex;

namespace {

class LineRatingModel : public StructureModel
{
public:
    explicit LineRatingModel (int max_level)
        : m_r(max_level)
    {
        std::string terrain;
        ParmParse("erf").query("terrain_type", terrain);
        terrain = amrex::toLower(terrain);
        // no mesh heights reach a structure model with an embedded boundary, and the points stay where the first step's terrain put them
        if (terrain == "eb" || terrain == "movingfittedmesh") {
            Abort("erf.structures.model = line_ratings does not support erf.terrain_type = EB or MovingFittedMesh; use a "
                  "terrain-following mesh that does not move, or ImmersedForcing, for the ground under the lines");
        }
    }

    const char* name () const override { return "line_ratings"; }
    int level (int finest_level) const override { return m_r.level(finest_level); }

    // no force: no place where a finer level could overwrite one
    std::vector<RealBox> support () const override { return {}; }
    void add_momentum_sources (int lev, MultiFab& xmom_src, MultiFab& ymom_src, MultiFab& zmom_src) const override
    {
        ignore_unused(lev, xmom_src, ymom_src, zmom_src);
    }

    bool wants_immersed_terrain_surface () const override { return true; }

    void initialize (const StructureInit& init) override
    {
        if (init.immersed_terrain_surface != nullptr) { m_r.set_ground_surface(*init.immersed_terrain_surface, init.geom); }
        m_r.place(init.xvel.boxArray(), init.z_phys_nd, init.geom);
        if (!init.restart_chkfile.empty()) { m_r.restore(init.restart_chkfile, init.time); }
    }

    void advance (const StructureStep& step) override
    {
        m_r.advance(step.lev, step.time, step.xvel, step.yvel, step.zvel, step.cons, step.z_phys_nd, step.geom, step.fire, step.radiation);
    }

    void write_checkpoint (const std::string& checkpointname) const override { m_r.write_checkpoint(checkpointname); }
    bool supports_restart () const override { return true; }

private:
    erf_ratings::LineRatings m_r;
};

} // namespace

ERF_REGISTER_STRUCTURE_MODEL(LineRatingModel, "line_ratings")
