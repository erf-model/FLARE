#ifndef ERF_WIRE_COVER_H
#define ERF_WIRE_COVER_H

/**
 * @file ERF_WireCover.H
 * @brief The heat in a covered conductor (tree wire): the metal, its polymer cover and the cover's fire-facing surface
 *
 * A line with a cover (conductors.<line>.cover_thickness) has the metal at one temperature T_c and a cover that
 * conducts heat radially,
 *
 *   C_v dT/dt = (1/r) d/dr (k r dT/dr),     D/2 - delta < r < D/2,
 *   m c_p dT_c/dt = I^2 R(T_c) + [2 pi r k dT/dr] at r = D/2 - delta,
 *
 * with the outer surface exchanging heat with the sun, the fire, the air and the surroundings as IEEE Std 738-2023's
 * bare conductor does (heat_gain() at the surface temperature and the outer diameter D, without the Joule heating).
 * The cover is split into rings of equal thickness with the exact (logarithmic) conductances between their middles,
 * so the steady state is exact for any number of rings. A step is backward Euler: the rings are eliminated
 * from the metal outward, which leaves one equation for the surface temperature, solved by bisection.
 *
 * A fire heats one side of the wire. Two profiles are kept over the same metal:
 *
 *   round:  the heat the wire intercepts, alpha D E per unit length, spread over the circumference. It heats the metal.
 *   facing: the side toward the fire, whose surface takes the full alpha E. It gives the temperature the cover's
 *           damage is judged by. Its metal is the round profile's: heat does not flow around the cover, which a
 *           polymer's low conductivity makes small, and the metal is not heated twice.
 *
 * Without a fire the two are the same. All of the fire's sources count as being on the facing side, which is an upper
 * bound where the fire is on several sides of the wire.
 *
 * Not modelled: melting, charring, the heat the cover releases when it burns, contact resistance between the metal and
 * the cover, and a cover that has dropped off; after the damage temperature is passed the cover keeps its properties.
 */

#include "ERF_LineHeatBalance.H"

#include <string>
#include <vector>

namespace erf_conductors {

/** A covered conductor's temperatures at one node, besides the metal's [C]. */
struct CoverState
{
    std::vector<double> round;    //!< the rings' temperatures, from the metal outward: heat spread over the circumference
    std::vector<double> facing;   //!< the same on the side toward the fire
    double round_surface{0.0};    //!< the outer surface of each
    double facing_surface{0.0};
};

/** The cover's thermal resistance per unit length, ln(D / D_c) / (2 pi k) [K m/W]. */
double cover_resistance (const LineThermalProps& p);

/**
 * The steady state of a covered conductor without a fire-facing side (the two profiles equal): the metal's temperature
 * [C] is returned and the cover's set in c. E_fire is spread over the circumference. Aborts, naming `where`, when the
 * current heats the metal without limit (I^2 dR/dT times the cover's resistance at or above 1) or no balance is
 * found below 3000 C.
 */
double cover_steady_temperature (const LineThermalProps& p, const ThermalSettings& s, double T_a, double V, double phi, double E_fire,
                                 CoverState& c, const std::string& where = std::string());

/** steady_rating() of a covered conductor: the current that holds the metal at T_max. */
double cover_steady_rating (const LineThermalProps& p, const ThermalSettings& s, double T_max, double T_a, double T_s, double V,
                            double phi, double E_fire);

/**
 * One backward-Euler step of both profiles and the metal: takes the metal's temperature [C] and the cover's (in c) over dt and returns
 * the metal's new one. The arguments are implicit_step()'s.
 */
double cover_step (const LineThermalProps& p, const ThermalSettings& s, double T_metal, CoverState& c, double dt,
                   double T_a, double T_s, double V, double phi, double E_fire, const std::string& where = std::string());

/**
 * Read a line's cover: <prefix>cover_thickness and, with it, cover_conductivity, cover_heat_capacity,
 * cover_damage_temperature and cover_cells. Aborts when a needed key is missing; without cover_thickness the
 * line is bare, and a cover key that is set is named in the log as not used. With steady_only (ratings) the thickness
 * and the conductivity are read and the other keys are named as not used.
 */
CoverProps read_cover (const std::string& prefix, bool steady_only = false);

/** The first problem with a line's cover (the key and its range), or an empty string; prefix is "conductors.<line>.". */
std::string check_cover (const std::string& prefix, const CoverProps& c, double diameter, bool steady_only = false);

} // namespace erf_conductors

#endif
