#ifndef ERF_TOWER_INPUTS_H
#define ERF_TOWER_INPUTS_H

/** The inputs of a lattice tower type (conductors.<type>.*) and their range checks. */

#include <string>
#include <vector>

#include <AMReX_REAL.H>

namespace erf_towers {

/**
 * One lattice tower type: the geometry, weight, damping and foundation shared by every tower of
 * that type, read from the block conductors.<type>.* for each name in conductors.tower_types.
 * The ParmParse reader that fills this struct belongs to the body model that owns the towers (the
 * conductor lines); here the struct is filled by its caller and checked by validate().
 *
 * The tower's shaft (its "body") is a square lattice tapering linearly from base_width at the
 * ground to top_width at the cross-arm, with an optional peak above the cross-arm. The cross-arm
 * is a lattice of arm_length across the line, at the height the conductor hangs from, whose face
 * is arm_depth deep out to the shaft's corners at the arm's bottom and tapers to the tips (a truss
 * of chords converging on each tip, as the generated frame's). The wind acts on the members'
 * projected area: the solidity times the outline of a face.
 *
 *   conductors.tower_types       = lattice
 *   conductors.lattice.base_width = 6.     (m, the shaft's width at the ground; required, > 0)
 *   conductors.lattice.top_width  = 1.5    (m, the shaft's width at the cross-arm; required, in (0, base_width])
 *   conductors.lattice.solidity   = 0.2    (-, the members' area over a face's outline, shaft and cross-arm;
 *                                               required, in (0, 1))
 *   conductors.lattice.arm_length = 12.    (m, the cross-arm's length, centred on the shaft; required, > 0,
 *                                               and with arm_outside_shaft longer than the shaft is wide at the
 *                                               middle of the arm's face, at least top_width)
 *   conductors.lattice.arm_depth  = 1.5    (m, the depth of the cross-arm's face at the shaft, kept out to
 *                                               the shaft's corners at the arm's bottom, then tapering linearly
 *                                               to 0 at the tips; >= 0, default 0: top_width;
 *                                               with arm_outside_shaft under twice the cross-arm's height)
 *   conductors.lattice.peak       = 0.     (m, the shaft above the cross-arm, at top_width; >= 0, default 0)
 *   conductors.lattice.drag_coefficient = 0. (-, the force coefficient on the members' area; >= 0,
 *                                                 default 0: 4 phi^2 - 5.9 phi + 4 from the solidity phi)
 *   conductors.lattice.segments   = 10     (the number of equal segments of the shaft up to the cross-arm,
 *                                               one drag node at the middle of each; >= 1, default 10)
 *   conductors.lattice.diagonal_wind_factor = true (the shaft's and the peak's drag times 1 + g sin^2(2 theta), theta the
 *                                               wind's angle from a face's normal and g = min(0.75 solidity, 0.2):
 *                                               ASCE 7's factor along a diagonal; default true, false: none)
 *   conductors.lattice.arm_outside_shaft = true (the cross-arm's drag nodes on its two outer parts only, from
 *                                               the shaft's half width at the middle of the face's depth at the
 *                                               shaft to the tips, each at the centroid of its segment's tapering
 *                                               face; default true, and then arm_length must exceed the shaft's
 *                                               width there; false, the earlier layout: along its whole length,
 *                                               through the shaft, at the cross-arm's height, arm_depth deep all
 *                                               along)
 *   conductors.lattice.weight     = 9.0e4  (N, the tower's own weight on its foundation; >= 0, default 0;
 *                                               required > 0 when frequency > 0, since it sets the mass)
 *   conductors.lattice.leg_spacing = 6.    (m, between the four legs' footings, a square; >= 0,
 *                                               default 0: base_width; not with a frame, whose supports are its footings)
 *   conductors.lattice.allowable_uplift      = 1.0e5 (N, a footing's pull-out capacity; >= 0, default 0: not checked)
 *   conductors.lattice.allowable_compression = 3.0e5 (N, a footing's bearing capacity; >= 0, default 0: not checked)
 *   conductors.lattice.frequency  = 2.0    (Hz, the first bending frequency on a rigid foundation; >= 0,
 *                                               default 0: the tower stands still and the lines hang from
 *                                               fixed MoorDyn points; > 0 needs weight > 0)
 *   conductors.lattice.damping_ratio = 0.02 (-, the fraction of critical damping of that mode; in [0, 1),
 *                                               default 0.02; needs a tower that moves, and > 0 with a frame;
 *                                               on a still tower with frequency = 0 given: a warning)
 *   conductors.lattice.foundation_rotational_stiffness = 1.0e9 (N m/rad, the footing's resistance to tilting;
 *                                                                   >= 0, default 0: rigid; > 0 needs frequency,
 *                                                                   or with frequency = 0 given: a warning)
 *   conductors.lattice.foundation_lateral_stiffness    = 1.0e8 (N/m, the footing's resistance to sliding;
 *                                                                   >= 0, default 0: rigid; > 0 needs frequency,
 *                                                                   or with frequency = 0 given: a warning)
 *   conductors.lattice.frame_file = tower.dat (a SubDyn input file of the tower's frame in tower-local axes:
 *                                       origin at the base centre, x along the line, y along the cross-arm,
 *                                       z up; default none. The tower then bends as that frame model, which
 *                                       gives its stiffness, mass and footings: frequency, weight and the
 *                                       foundation stiffnesses are not given with it. damping_ratio sets the
 *                                       frame's Rayleigh damping at its first natural frequency and ten times it)
 *   conductors.lattice.member_file = members.dat (the design data of every member of frame_file's frame, for
 *                                       the members' strength checks (ERF_MemberChecks.H: role, yield strength,
 *                                       angle, net area, end conditions); default none: no checks; needs frame_file)
 *   conductors.lattice.frame_panels = 10 (generate the tower's frame (ERF_LatticeFrame.H) from this type's
 *                                       dimensions, with this many panels of the shaft below the cross-arm;
 *                                       >= 0, at most 200, default 0: none. Not given with frame_file; like it,
 *                                       not with frequency, weight or the foundation stiffnesses)
 *   conductors.lattice.leg_angle   = 0.15 0.012 (m, the leg width and thickness of the equal-leg angle of the
 *                                       generated frame's legs and cross-arm chords; required with frame_panels,
 *                                       0 < thickness < width)
 *   conductors.lattice.brace_angle = 0.09 0.007 (m, the same for every other member; required with frame_panels)
 *   conductors.lattice.bracing     = crossed (the generated frame's face bracing: crossed, two diagonals per
 *                                       panel face bolted where they cross, or single, one diagonal alternating
 *                                       from panel to panel; default crossed; only with frame_panels)
 *   conductors.lattice.yield_strength = 3.45e8 (Pa, the generated frame's steel; > 0, default 0: 3.45e8;
 *                                          only with frame_panels)
 *   conductors.lattice.angle_principal_axes = true (turn every generated angle (SubDyn's MSpin) so that its
 *                                          principal axes lie as on a real tower: a leg's or a chord's axis of
 *                                          symmetry towards the corner it stands on, a brace's at 45 degrees to
 *                                          its face; default true; false: MSpin 0, the hangers always; only with
 *                                          frame_panels)
 *   conductors.lattice.steel_temperature = 20. (C, the steel's temperature, which lowers its stiffness and
 *                                          yield strength by EN 1993-1-2; above -273.15 and below 1200, default 20;
 *                                          only with a frame model, frame_file or frame_panels)
 *   conductors.lattice.epsilon = 3. (> 0; the width of the kernel that spreads the drag of this type's towers'
 *                                          drag nodes into the flow, in units of the anchor level's x spacing dx;
 *                                          default conductors.epsilon; needs conductors.drag_on_flow = true
 *                                          as that key does, a warning with drag_on_flow = false given)
 *   conductors.lattice.structure = lattice   (lattice, pole, concrete_pole, wood_pole or wood_h_frame; default lattice. pole: a tubular steel pole on
 *                                          one foundation, which takes base_width and top_width as its
 *                                          shaft's outside diameters and has the keys below; it takes none
 *                                          of the lattice's solidity, arm_depth, weight, leg_spacing,
 *                                          allowable_uplift, allowable_compression, frequency, foundation
 *                                          stiffnesses, frame_file, member_file, frame_panels, leg_angle,
 *                                          brace_angle, bracing, angle_principal_axes, diagonal_wind_factor)
 *   conductors.pole.pole_wall = 0.010        (m; > 0, under a quarter of top_width, within ASCE/SEI 48-19's
 *                                          equations at 20 C; must be set for a pole)
 *   conductors.pole.pole_sides = 12          (0: round, 8, 12 or 16; default 0)
 *   conductors.pole.pole_bend_radius = 0.02  (m; in [0, 4 pole_wall]; default 0)
 *   conductors.pole.arm_tube = 0.25 0.008    (m; the round cross-arm's outside diameter and wall; must be set
 *                                          for a pole)
 *   conductors.pole.allowable_overturning = 0.  (N m; >= 0; 0: not checked; the one foundation's capacity)
 *   A pole's segments must be at least (base_width - top_width) / (0.3 top_width).
 *   conductors.wood.structure = wood_pole    (a solid round wood pole on one foundation with a rectangular timber
 *                                          cross-arm; base_width and top_width are its shaft's diameters. It takes
 *                                          the pole's allowable_overturning, segments, peak, arm_length,
 *                                          drag_coefficient (0: 1, a round shaft) and damping_ratio, none of a steel
 *                                          pole's pole_wall, pole_sides, pole_bend_radius, arm_tube, yield_strength
 *                                          or steel_temperature, none of the lattice's keys, and the keys below)
 *   conductors.wood.wood_strength = 5.516e7  (Pa; the shaft's designated ultimate bending stress, its modulus of
 *                                          rupture; > 0; must be set for a wood pole)
 *   conductors.wood.wood_modulus = 1.324e10  (Pa; the wood's modulus of elasticity; > 0; must be set)
 *   conductors.wood.wood_density = 800.      (kg/m^3; > 0; must be set)
 *   conductors.wood.wood_shear_modulus = 0.  (Pa; >= 0; default 0: wood_modulus / 16)
 *   conductors.wood.arm_timber = 0.092 0.238 (m; the cross-arm's horizontal width, along the line, and its vertical
 *                                          depth; both > 0; must be set)
 *   conductors.wood.arm_strength = 0.        (Pa; the cross-arm's bending strength; >= 0; default 0: wood_strength)
 *   conductors.wood.char_rate = 0.65         (mm/min; the one-dimensional char rate while a member's fire irradiance
 *                                          is at least char_onset_flux; in (0, 3]; default 0.65)
 *   conductors.wood.char_onset_flux = 0.     (W/m^2; 0, the default: not given, or in [1000, 200000]. Must be given
 *                                          with conductors.thermal.towers = true, which chars the pole)
 *   conductors.wood.zero_strength_layer = 0.007 (m; the layer without strength under the char; in [0, 0.05];
 *                                          default 0.007)
 *   conductors.wood.zero_strength_time = 1200. (s; the exposure over which that layer builds up linearly; in
 *                                          [0, 7200]; default 1200; 0: the whole layer once a face has charred)
 *   conductors.hframe.structure = wood_h_frame (two such wood poles pole_spacing apart on two foundations, with one
 *                                          cross-arm across both, hinged to each, and optionally an X-brace. It
 *                                          takes the wood pole's keys, allowable_uplift, allowable_compression and
 *                                          allowable_overturning, each per pole, and the keys below)
 *   conductors.hframe.pole_spacing = 4.7     (m; the poles' axes apart; > base_width; arm_length must exceed
 *                                          pole_spacing + top_width; must be set for an H-frame)
 *   conductors.hframe.x_brace = 9.0 13.7     (m; the heights above the base where the X-brace meets the poles, foot and
 *                                          head; 0 < foot < head < the cross-arm's height, 0.05 m apart at least,
 *                                          each on the end of a shaft segment or at least 0.05 m from it; not given:
 *                                          no X-brace)
 *   conductors.hframe.brace_timber = 0.086 0.137 (m; an X-brace timber's width along the line and its depth in the
 *                                          poles' plane; both > 0; must be set with x_brace)
 *   conductors.hframe.brace_capacity = 88964. (N; the tension or compression a brace's hardware holds; in [0, 1e7];
 *                                          0: not checked; default 88964, 20,000 lb; needs x_brace)
 *
 *   conductors.spun.structure = concrete_pole (a hollow round prestressed concrete pole on one foundation with a round
 *                                          steel tube as its cross-arm; base_width and top_width are its shaft's outside
 *                                          diameters. It takes the steel pole's arm_tube, yield_strength (the tube's),
 *                                          allowable_overturning, segments, peak, arm_length, drag_coefficient (0: 1) and
 *                                          damping_ratio, and the keys below)
 *   conductors.spun.concrete_strength = 6.2e7 (Pa; f'c; in [2e7, 1.5e8]; must be set)
 *   conductors.spun.concrete_modulus = 3.7e10 (Pa; in [1e10, 1e11]; must be set)
 *   conductors.spun.concrete_density = 2400. (kg/m^3; in [1500, 3500]; default 2400)
 *   conductors.spun.concrete_wall = 0.088 0.0635 (m; the wall at the ground and at the cross-arm, or one value for both;
 *                                          > 0 and under half the diameter there; must be set)
 *   conductors.spun.strand_count = 16        (in [4, 200]; must be set)
 *   conductors.spun.strand_area = 9.871e-5   (m^2; one strand's steel; in [1e-6, 1e-3]; must be set)
 *   conductors.spun.strand_strength = 1.862e9 (Pa; f_pu; in [1e9, 2.5e9]; must be set)
 *   conductors.spun.strand_prestress = 6.43e8 (Pa; after losses; > 0, at most 0.8 strand_strength; must be set)
 *   conductors.spun.strand_depth = 0.030     (m; outer face to the strands' centres; > 0, within the wall; must be set)
 *   conductors.spun.concrete_emissivity = 0.8 (in (0, 1]; default 0.8; used with conductors.thermal.towers, as are the next three)
 *   conductors.spun.concrete_cells = 40      (rings through the wall; in [10, 200]; default 40)
 *   conductors.spun.spall_depth = 0.         (m; the cover that falls off; in [0, 0.8 of the thinnest wall]; default 0: none)
 *   conductors.spun.spall_temperature = 0.   (C; the outer face's temperature at which it does; in [100, 1000]; must be
 *                                          set with spall_depth, and only with it)
 *
 * Every value must also be finite. The members mirror the keys, with the same units.
 */
struct TowerType
{
    std::string name;
    amrex::Real base_width{0.0};                       //!< m
    amrex::Real top_width{0.0};                        //!< m
    amrex::Real solidity{0.0};                         //!< -
    amrex::Real arm_length{0.0};                       //!< m
    amrex::Real arm_depth{0.0};                        //!< m; 0: top_width
    amrex::Real peak{0.0};                             //!< m
    amrex::Real drag_coefficient{0.0};                 //!< -; 0: the lattice curve of the solidity
    int segments{10};                                  //!< equal segments of the shaft up to the cross-arm
    amrex::Real weight{0.0};                           //!< N
    amrex::Real leg_spacing{0.0};                      //!< m; 0: base_width
    amrex::Real allowable_uplift{0.0};                 //!< N; 0: not checked
    amrex::Real allowable_compression{0.0};            //!< N; 0: not checked
    amrex::Real frequency{0.0};                        //!< Hz; 0: the tower stands still
    bool frequency_given{false};                       //!< frequency was given (0 then turns the motion off on purpose)
    amrex::Real damping_ratio{0.02};                   //!< - (fraction of critical)
    bool damping_given{false};                         //!< damping_ratio was given (it needs a tower that moves)
    amrex::Real foundation_rotational_stiffness{0.0};  //!< N m/rad; 0: rigid
    amrex::Real foundation_lateral_stiffness{0.0};     //!< N/m; 0: rigid
    std::string frame_file;                            //!< SubDyn input file of the tower's frame; empty: none
    std::string member_file;                           //!< the design data of frame_file's members; empty: none
    int frame_panels{0};                               //!< the generated frame's shaft panels; 0: no generated frame
    std::vector<amrex::Real> leg_angle;                //!< m: width, thickness
    std::vector<amrex::Real> brace_angle;              //!< m: width, thickness
    std::string bracing;                               //!< crossed or single; empty: crossed
    amrex::Real yield_strength{0.0};                   //!< Pa; 0: 3.45e8
    amrex::Real steel_temperature{20.0};               //!< C
    bool diagonal_wind_factor{true};                   //!< the shaft's and peak's wind-direction factor (lattice_diagonal_gain)
    bool arm_outside_shaft{true};                      //!< the cross-arm's drag outside the shaft, at its pieces' centroids
    bool angle_principal_axes{true};                   //!< the generated angles turned to their principal axes
    bool angle_axes_given{false};                      //!< angle_principal_axes was given (it needs frame_panels)
    amrex::Real epsilon{0.0};                          //!< the drag kernel's width (anchor level's dx); used when epsilon_given
    bool epsilon_given{false};                         //!< epsilon was given; else the towers take conductors.epsilon
    std::string structure;                             //!< lattice or pole; empty: lattice
    amrex::Real pole_wall{0.0};                        //!< m: the pole shaft's wall thickness
    int pole_sides{0};                                 //!< 0: round; 8, 12 or 16: a regular polygon
    amrex::Real pole_bend_radius{0.0};                 //!< m: the inside bend radius at a polygonal shaft's corners
    std::vector<amrex::Real> arm_tube;                 //!< m: the pole's round cross-arm, outside diameter and wall thickness
    amrex::Real allowable_overturning{0.0};            //!< N m; 0: not checked (a pole's one foundation)
    bool diagonal_given{false};                        //!< diagonal_wind_factor was given (a lattice shaft's)
    amrex::Real wood_strength{0.0};                    //!< Pa: a wood pole shaft's bending strength (modulus of rupture)
    amrex::Real wood_modulus{0.0};                     //!< Pa: the wood's modulus of elasticity
    amrex::Real wood_shear_modulus{0.0};               //!< Pa; 0: wood_modulus / 16
    amrex::Real wood_density{0.0};                     //!< kg/m^3
    std::vector<amrex::Real> arm_timber;               //!< m: a wood pole's cross-arm, horizontal width and vertical depth
    amrex::Real arm_strength{0.0};                     //!< Pa; 0: wood_strength
    amrex::Real char_rate{0.65};                       //!< mm/min: the one-dimensional char rate under a fire
    bool char_rate_given{false};                       //!< char_rate was given (a wood pole's)
    amrex::Real char_onset_flux{0.0};                  //!< W/m^2; 0: not given
    amrex::Real zero_strength_layer{0.007};            //!< m
    bool zero_strength_layer_given{false};             //!< zero_strength_layer was given (a wood pole's)
    amrex::Real zero_strength_time{1200.0};            //!< s; 0: the whole layer at once
    bool zero_strength_time_given{false};              //!< zero_strength_time was given (a wood pole's)
    amrex::Real pole_spacing{0.0};                     //!< m: a wood H-frame's poles apart, axis to axis
    bool pole_spacing_given{false};                    //!< pole_spacing was given
    std::vector<amrex::Real> x_brace;                  //!< m: the heights where an H-frame's X-brace meets the poles; empty: none
    std::vector<amrex::Real> brace_timber;             //!< m: an X-brace timber's width along the line and depth in the poles' plane
    amrex::Real brace_capacity{amrex::Real(88964.0)};  //!< N: the load a brace's hardware holds (20,000 lb); 0: not checked
    bool brace_capacity_given{false};                  //!< brace_capacity was given (it needs x_brace)

    amrex::Real concrete_strength{0.0};                //!< Pa: a concrete pole's compressive strength f'c
    amrex::Real concrete_modulus{0.0};                 //!< Pa: its modulus of elasticity
    amrex::Real concrete_density{amrex::Real(2400.0)}; //!< kg/m^3: with its reinforcement
    bool concrete_density_given{false};                //!< concrete_density was given (a concrete pole's)
    std::vector<amrex::Real> concrete_wall;            //!< m: the shaft's wall at the ground and at the cross-arm, or one value for both
    int strand_count{0};                               //!< the prestressing strands, equally spaced around the wall
    amrex::Real strand_area{0.0};                      //!< m^2: one strand's
    amrex::Real strand_strength{0.0};                  //!< Pa: f_pu
    amrex::Real strand_prestress{0.0};                 //!< Pa: the effective stress after losses
    amrex::Real strand_depth{0.0};                     //!< m: from the outer face to the strands' centres
    amrex::Real concrete_emissivity{amrex::Real(0.8)}; //!< -
    bool concrete_emissivity_given{false};             //!< concrete_emissivity was given (a concrete pole's)
    int concrete_cells{40};                            //!< rings through the wall
    bool concrete_cells_given{false};                  //!< concrete_cells was given (a concrete pole's)
    amrex::Real spall_depth{0.0};                      //!< m; 0: no spalling
    amrex::Real spall_temperature{0.0};                //!< C: of the outer face; 0: not given

    /** The number of drag nodes on the cross-arm, one per equal segment at its face's centroid (half on each side). */
    static constexpr int arm_segments = 4;
    static_assert(arm_segments % 2 == 0, "the cross-arm's drag nodes come in pairs, one per side");

    /** The force coefficient of a wood pole's rectangular cross-arm: a flat surface's wind pressure over a cylinder's, 0.004 / 0.00256 (RUS Bulletin 1724E-200, Appendix E). */
    static constexpr amrex::Real flat_force_coefficient = amrex::Real(1.5625);

    /** The number of drag nodes on an H-frame's cross-arm between its poles; each part outside them has arm_segments / 2. */
    static constexpr int arm_segments_between = 4;

    /** Whether the tower is two wood poles under one cross-arm (structure = wood_h_frame). */
    bool is_h_frame () const { return structure == "wood_h_frame"; }
    /** Whether the tower is of solid wood: one pole (structure = wood_pole) or an H-frame's two (wood_h_frame). */
    bool is_wood () const { return structure == "wood_pole" || is_h_frame(); }
    /** Whether the tower is a prestressed concrete pole (structure = concrete_pole). */
    bool is_concrete () const { return structure == "concrete_pole"; }
    /** A concrete pole's wall at the ground and at the cross-arm (m). */
    amrex::Real wall_base () const { return concrete_wall.empty() ? amrex::Real(0.0) : concrete_wall.front(); }
    amrex::Real wall_top () const { return concrete_wall.empty() ? amrex::Real(0.0) : concrete_wall.back(); }
    /** Whether the tower is made of poles (structure = pole, a steel tube, concrete_pole, wood_pole or wood_h_frame) and not a four-legged lattice. */
    bool is_pole () const { return structure == "pole" || is_wood() || is_concrete(); }
    /** The number of shafts: an H-frame's two, else one. */
    int shafts () const { return is_h_frame() ? 2 : 1; }
    /** Whether an H-frame has an X-brace. */
    bool braced () const { return is_h_frame() && !x_brace.empty(); }
    /** The depth of the cross-arm's face (m): arm_depth, or top_width when arm_depth is 0; a pole's is its arm tube's diameter, a wood pole's its timber's depth. */
    amrex::Real arm_face () const
    {
        if (is_wood()) { return arm_timber.size() < 2 ? amrex::Real(0.0) : arm_timber[1]; }
        if (is_pole()) { return arm_tube.empty() ? amrex::Real(0.0) : arm_tube[0]; }
        return arm_depth > 0.0 ? arm_depth : top_width;
    }
    /** The spacing of the legs' footings (m): leg_spacing, or base_width when leg_spacing is 0. */
    amrex::Real legs () const { return leg_spacing > 0.0 ? leg_spacing : base_width; }
    /** Whether the tower bends as a frame model, read from frame_file or generated (frame_panels > 0, or a pole). */
    bool has_frame () const { return !frame_file.empty() || frame_panels > 0 || is_pole(); }
    /** Whether the tower bends under its loads (a frequency or a frame model is given) or stands still. */
    bool moves () const { return frequency > 0.0 || has_frame(); }
    /** A wood pole's shear modulus (Pa): wood_shear_modulus, or wood_modulus / 16 when it is 0. */
    amrex::Real wood_shear () const { return wood_shear_modulus > 0.0 ? wood_shear_modulus : wood_modulus / amrex::Real(16.0); }
    /** A wood pole's cross-arm's bending strength (Pa): arm_strength, or wood_strength when it is 0. */
    amrex::Real arm_bending_strength () const { return arm_strength > 0.0 ? arm_strength : wood_strength; }
    /** The generated frame's yield strength (Pa): yield_strength, or 3.45e8 when it is 0. */
    amrex::Real yield () const { return yield_strength > 0.0 ? yield_strength : amrex::Real(3.45e8); }
    /**
     * The force coefficient on the members' area (-): drag_coefficient, or the lattice value of the solidity;
     * on a pole's shaft drag_coefficient, or the shape factor of its cross-section (pole_shape_factor()).
     */
    amrex::Real force_coefficient () const;
    /**
     * Check every range: returns an empty string when the type is acceptable, else the message, naming the key.
     * Keys of a tower's motion on a tower that stands still are refused when frequency was never given.
     */
    std::string validate () const;
    /** validate() for structure = pole: the pole's own keys in range, and no key of a lattice tower or of a one-mode tower. */
    std::string validate_pole () const;
    /** validate() for structure = wood_pole or wood_h_frame: its own keys in range, and no key of a lattice tower, a one-mode tower or a steel pole. */
    std::string validate_wood () const;
    /** validate() for structure = concrete_pole. */
    std::string validate_concrete () const;
    /** The first concrete pole key given on a type that is not one (an empty string: none). */
    std::string concrete_key_given () const;
    /** The first wood pole key given on a type that is not one (an empty string: none). */
    std::string wood_key_given () const;
    /** The first H-frame key given on a type that is not one (an empty string: none). */
    std::string h_frame_key_given () const;
    /** With frequency = 0 given and no frame, the keys of a tower's motion that are given but unused (a warning). */
    std::string unused_on_a_still_tower () const;
};

} // namespace erf_towers

#endif
