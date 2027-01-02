#ifndef ERF_CONCRETE_CHECKS_H
#define ERF_CONCRETE_CHECKS_H

/**
 * The bending strength of a prestressed concrete pole's hollow round section, whole or after a fire, and the
 * strength check of its members.
 *
 * The ultimate moment is the one of the PCI guide for prestressed concrete poles (PCI Journal 42(6), 1997, Section
 * 5.5 and Appendices B and C): a strain of 0.003 at the compression face, plane sections, an equivalent stress block
 * of 0.85 f'c over the depth beta_1 c, and the strands' stresses from their strains, which include the prestress. Two
 * things are added for a heated section: each ring of the wall has its own fraction of f'c, and the strands their own
 * fraction of their strength. The strands are elastic up to 0.90 f_pu, the least load of low-relaxation strand at 1 %
 * extension over its breaking load (the guide's Table 3.2.1), and hold that stress beyond it.
 *
 * Conventions: SI units (m, N, Pa); temperatures in degrees Celsius; axial forces tension positive. Strengths are
 * nominal: the guide's capacity reduction factor (0.90 in flexure) is not applied, nor are load factors.
 */

#include <string>
#include <vector>

#include "ERF_MemberChecks.H"

namespace erf_towers {

/** The modulus of elasticity of prestressing strand (Pa): 28,600 ksi, the PCI guide's Fig. 3.2.1. */
inline constexpr double strand_modulus = 1.9719e11;
/** The stress a strand holds beyond its elastic range, over its breaking stress. */
inline constexpr double strand_yield_ratio = 0.90;
/** The concrete's strain at the compression face when the section fails. */
inline constexpr double concrete_crushing_strain = 0.003;

/** What a pole's shaft is made of. */
struct ConcreteMaterial
{
    double strength{0.0};         //!< f'c, the concrete's compressive strength (Pa)
    double modulus{0.0};          //!< its modulus of elasticity (Pa)
    int strands{0};               //!< the number of strands, equally spaced around the wall
    double strand_area{0.0};      //!< one strand's steel area (m^2)
    double strand_strength{0.0};  //!< f_pu (Pa)
    double prestress{0.0};        //!< the effective stress in the strands after losses (Pa)
    double strand_depth{0.0};     //!< from the shaft's outer face to the strands' centres (m)

    /** An empty string when every value is usable, else the first problem. */
    std::string validate () const;
};

/** A hollow round cross-section. */
struct ConcreteSection
{
    double diameter{0.0};   //!< outside (m)
    double wall{0.0};       //!< (m)
    double area () const;
    double inertia () const;
};

/**
 * What a fire has done to a section, by depth from the whole section's outer face: ring j lies between depth[j] and
 * depth[j+1] and keeps the fraction factor[j] of f'c. depth[0] is the depth that has spalled off. The last ring
 * reaches the inner face wherever that is. Empty: the whole section, cold.
 */
struct ConcreteDamage
{
    std::vector<double> depth;
    std::vector<double> factor;
    double strand_factor{1.0};    //!< the fraction of f_pu the strands have
    double strand_hottest{1.0};   //!< the lowest it was, at their highest temperature: they kept no more prestress than it let them hold
};

/** The stress block's depth over the neutral axis's: 0.85 up to 4000 psi, 0.05 less per 1000 psi above, at least 0.65. */
double concrete_block_ratio (double strength);

/**
 * The ultimate moment without axial force (N m): the smaller of the two with a strand at, and half a spacing from, the
 * compression face. At least 1e-6 f'c times the whole section's modulus, so that a
 * member with nothing left has a large utilisation and not an undefined one. neutral_axis, when given, returns that one's depth c from the compression face (m).
 */
double concrete_moment_capacity (const ConcreteMaterial& mat, const ConcreteSection& s, const ConcreteDamage& d, double* neutral_axis = nullptr);

/** The moment at which the whole, cold section cracks (N m): (f_r + P / A) I / y with f_r = 7.5 sqrt(f'c) psi (the guide's Section 5.6). */
double concrete_cracking_moment (const ConcreteMaterial& mat, const ConcreteSection& s);

/** The largest axial compression (N, > 0): 0.85 f'c on the rings left, less what the strands still pull at the crushing strain. */
double concrete_compression_capacity (const ConcreteMaterial& mat, const ConcreteSection& s, const ConcreteDamage& d);

/** The largest axial tension (N): the strands at the stress they hold. */
double strand_tension_capacity (const ConcreteMaterial& mat, double strand_factor);

/** The fraction of its 20 C strength high-strength concrete keeps at theta (NIST TN 1681, Fig. 4.13): 1 up to 50 C, 0.72 from 100 to 350 C, 0 from 778 C. */
double concrete_strength_factor (double theta);

/**
 * The fraction of its tensile strength cold-drawn prestressing steel (250 or 270 ksi) has while at theta: ACI 216.1-07's
 * curve as NIST TN 1681 plots it (Fig. 4.15), read from the figure at every 100 F to about 0.01 and linear between.
 * Above 760 C (1400 F), the curve's end, the value there.
 */
double strand_strength_factor (double theta);

/**
 * The fraction it has once cooled from the highest temperature peak: 0.25 + 0.75 / (1 + (peak / 550)^6.5), which MacLean
 * (2007) fitted to tests on wires of low-relaxation strand and to earlier data, as Eq. 1 of Myers and Bailey (2009). Their own tests, 260 to 704 C held for an
 * hour, are within 0.04 of it. 1 up to 93 C (200 F), where the hot curve starts to fall.
 */
double strand_residual_factor (double peak);

/** The fraction the strands have at theta after the highest temperature peak: the lower of the hot and the residual one. */
double strand_factor (double theta, double peak);

/** A concrete member's strengths at its two ends (N m), and as a column (N). */
struct ConcreteCapacity
{
    double moment{0.0};         //!< at the member's first end
    double moment_top{0.0};     //!< at its second, upper end
    double tension{0.0};
    double compression{0.0};
};

/** The capacities of a member whose ends have the sections below and above, with the same damage. */
ConcreteCapacity concrete_capacity (const ConcreteMaterial& mat, const ConcreteSection& below, const ConcreteSection& above,
                                    const ConcreteDamage& d);

/** The forces on one cross-section of a member. */
struct ConcreteForces
{
    double axial{0.0};    //!< N, tension positive
    double moment{0.0};   //!< the resultant bending moment (N m, >= 0)
};

/**
 * Check one shaft member: its utilisation is the largest M / M_n + N / N_n over sections (the ends of its elements, the
 * member's second end last), a straight line between the bending and the axial strength: on the safe side for
 * a cold section under a small compression, and up to some per cent on the other side for a heavily heated one. thin is set when a moment is over the cold section's cracking moment: the frame's stiffness is
 * then too high. heated, when not null, replaces the design's cold capacities. Shear and torsion are not checked.
 */
MemberCheck check_concrete_member (const MemberDesign& d, double length, double r, double E, const ConcreteCapacity* heated,
                                   const std::vector<ConcreteForces>& sections);

} // namespace erf_towers

#endif
