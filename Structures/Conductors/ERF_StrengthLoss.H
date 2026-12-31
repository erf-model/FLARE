#ifndef ERF_STRENGTH_LOSS_H
#define ERF_STRENGTH_LOSS_H

/**
 * @file ERF_StrengthLoss.H
 * @brief The tensile strength a conductor's aluminium strands lose by annealing as the conductor is heated
 *
 * conductors.thermal.strength_loss = morgan or harvey (default none) lowers the capacity of every span whose
 * line has a rated_breaking_strength: the span's capacity is the rated strength times the fraction that its
 * weakest node has left. Each node follows its own temperature (LineThermal), and the loss stays when the
 * conductor cools: it is the strength at room temperature after the heating, which both sources measured.
 *
 * morgan: Morgan (1979), eqs (20b) and (21), for untensioned hard-drawn wires. The loss W of a strand's
 * strength, in per cent, after t hours at T [C], for a reduction in area R [%] in drawing, is
 *
 *   W = W_a [1 - exp(-exp(A_3 + B_3 T + n_1 ln t + K_13 ln(R / 80)))],   R = 100 [1 - (D / D_0)^2]
 *
 * with W_a the loss of the fully annealed wire, D the strand's diameter and D_0 the draw rod's. With
 * S = ln(1 / (1 - W / W_a)) this is S = (k(T) t)^n_1, k(T) = exp((A_3 + B_3 T + K_13 ln(R / 80)) / n_1) [1/h],
 * and Morgan's rule for a changing temperature (the time at the new temperature that gives the loss so far,
 * then the new time added) is Z = sum of k(T) dt with S = Z^n_1. The class holds Z per node.
 *
 * harvey: Harvey (1972), also IEEE Std 1283-2013 Annex C, for conductors under 10 to 20 % of their strength.
 * The strength remaining, in per cent, is
 *
 *   RS = m(T) t^(-n(T)),   m = min(100, a T + b),   n = (c T - e) (0.1 in / D)
 *
 * with RS at most 100 and no loss where n <= 0. For a changing temperature Harvey's rule is the same
 * equivalent time. Where the strength so far is above m(T) t^(-n) for every t that the formula does not cap
 * (a conductor without loss yet), the equivalent time is the longest one that gives that strength: the formula's
 * time without loss, at most 1 h, counts as spent. The class holds RS / 100 per node.
 *
 * The conductor: with f the share of the rated strength that the aluminium strands carry
 * (conductors.<line>.aluminum_strength_fraction, 1 for a conductor without a steel core; 0 leaves the line out
 * of the model, at its rated strength: a steel wire, or ACSS, whose aluminium is annealed already), the conductor has
 * f (1 - W / 100) + (1 - f) left with morgan (the steel core keeps its strength) and
 * min(1, f RS / 100 + 1.09 (1 - f)) with harvey (his factor 1.09 for the load the core takes over).
 *
 * Limits: Morgan's constants are for wires without tension and he calls them tentative; his data reach about
 * 250 C and start at 1 h. Harvey's tests cover 100 to 175 C, 1 to 500 h and losses up to about 20 %; his formula
 * has no lower bound and no strength at all where a T + b <= 0, so the class holds it at the fully annealed
 * strands' strength (1 - W_a / 100 with Morgan's W_a) and says so once. Neither covers the steel core, which
 * loses strength above about 200 to 250 C. The theory is in Docs/sphinx_doc/theory/Conductors.rst
 * ("Strength lost to heating"); the inputs in Docs/sphinx_doc/ConductorInputs.rst.
 */

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace erf_conductors {

class ConductorLine;
class LineThermal;

/** conductors.thermal.strength_loss */
enum class StrengthLossModel { None, Morgan, Harvey };
/** conductors.<line>.strand_alloy: 1350 (EC grade, hard drawn) or 6201 (aluminium alloy) */
enum class StrandAlloy { EC1350, A6201 };

/** The name of a model as the inputs and the checkpoint write it: none, morgan, harvey. */
const char* strength_loss_name (StrengthLossModel model);

/** One line's data: conductors.<line>.* */
struct StrengthLossProps
{
    bool   on{false};                       //!< the line has a rated_breaking_strength, so its spans' strength is followed
    bool   exempt{false};                   //!< aluminum_strength_fraction = 0 was given: the line keeps its rated strength
    double strand_diameter{0.0};            //!< D: the diameter of one aluminium strand [m]
    double draw_rod_diameter{9.5e-3};       //!< D_0: the rod the strands were drawn from [m] (morgan)
    double aluminum_strength_fraction{0.0}; //!< f: the aluminium strands' share of the rated strength [-]
    StrandAlloy alloy{StrandAlloy::EC1350};

    /** Morgan's reduction in area in drawing, R = 100 [1 - (D / D_0)^2] [%]. */
    double reduction_in_area () const;
};

// The two models without state, for the class below and for the tests. Temperatures in C, times in hours.

/** Morgan's k(T) [1/h]: Z grows by k(T) times the hours at T. */
double morgan_rate (double T, StrandAlloy alloy, double reduction_in_area);
/** The fraction of a strand's strength lost at Z (0 at Z = 0, at most W_a / 100). */
double morgan_loss (double Z, StrandAlloy alloy);
/** Morgan's eq (20b): the fraction lost after `hours` at T from a strand without loss. */
double morgan_loss_after (double T, double hours, StrandAlloy alloy, double reduction_in_area);
/** Harvey's formula: the fraction of the aluminium's strength left after `hours` at T, at most 1 [strand diameter in m]. */
double harvey_remaining (double T, double hours, StrandAlloy alloy, double strand_diameter);
/**
 * Harvey's rule for a changing temperature: the fraction left after `hours` more at T, from `remaining` so far.
 * Never above `remaining`, and not below harvey_floor() unless `remaining` is.
 */
double harvey_step (double remaining, double T, double hours, StrandAlloy alloy, double strand_diameter);
/** The fraction the fully annealed strands keep, 1 - W_a / 100 with Morgan's W_a: the floor of Harvey's formula here. */
double harvey_floor (StrandAlloy alloy);
/** The temperature [C] at and above which Harvey's first factor a T + b is not positive. */
double harvey_no_strength_temperature (StrandAlloy alloy);
/** The conductor's fraction left, from its aluminium's (aluminium_remaining) and the aluminium's share f. */
double conductor_remaining (StrengthLossModel model, double aluminium_remaining, double aluminum_strength_fraction);

/**
 * The strength the spans' conductors have left: created by Conductors when conductors.thermal.strength_loss is
 * morgan or harvey. It reads its inputs, holds every span node's state, steps it with the node temperatures of
 * LineThermal, writes <diagnostics_dir>/conductor_strength.dat (per span of a followed line and output step: the
 * fraction of the rated strength left, the aluminium's loss in per cent at the weakest node, that node's number
 * (0-based over the line's nodes) and its temperature) and its checkpoint <chk>/conductors/strength_loss.
 */
class StrengthLoss
{
public:
    /** conductors.thermal.strength_loss: none (the default), morgan or harvey; anything else aborts. */
    static StrengthLossModel selected ();

    /**
     * Read conductors.<line>.strand_diameter, aluminum_strength_fraction, strand_alloy and (morgan)
     * draw_rod_diameter for every line with a rated breaking strength (has_strength) and abort, naming the key,
     * on a missing or out-of-range value. A line without one is not followed; no line with one is an abort.
     * A line with aluminum_strength_fraction = 0 (a steel wire, ACSS) is not followed either and keeps its rated
     * strength: its other keys are not needed, and a run where every line with a rated strength has 0 is an abort.
     */
    StrengthLoss (StrengthLossModel model, const std::vector<std::string>& line_names, const std::vector<bool>& has_strength,
                  const std::string& diagnostics_dir);
    /** For tests: the data given directly, checked as the constructor above checks them. */
    StrengthLoss (StrengthLossModel model, const std::vector<std::string>& line_names, const std::vector<StrengthLossProps>& props,
                  const std::string& diagnostics_dir);

    /** The first problem with a followed line's data (the key and its range), or an empty string. */
    static std::string check (StrengthLossModel model, const std::string& line, const StrengthLossProps& p);

    StrengthLossModel model () const { return m_model; }
    const StrengthLossProps& props (std::size_t line) const { return m_p[line]; }

    /**
     * Step every followed span node over dt [s] at its temperature after LineThermal's step, and write the log's
     * rows at time + dt when write_row and at the first call. The first call of a fresh start begins every node
     * without loss. A span that has let go at an end, and the insulator strings' nodes, are not stepped.
     */
    void advance (double time, double dt, const std::vector<std::unique_ptr<ConductorLine>>& lines, const LineThermal& thermal,
                  bool write_row);
    /** The same with the temperatures given: node_T[i][m] [C] for every node of a followed line (an empty vector otherwise). */
    void advance (double time, double dt, const std::vector<std::unique_ptr<ConductorLine>>& lines,
                  const std::vector<std::vector<double>>& node_T, bool write_row);

    /** The fraction of its strength node m's aluminium of line i has left (1 before the first step and on a line not followed). */
    double aluminium_remaining (std::size_t i, unsigned m) const;
    /**
     * The fraction of the rated strength span k of line i has left: its weakest node's (1 before the first step
     * and on a line not followed). `node` receives that node (the span's first node when none has lost strength).
     */
    double span_remaining (std::size_t i, int k, const std::vector<std::unique_ptr<ConductorLine>>& lines, unsigned* node = nullptr) const;
    bool started () const { return m_started; }

    /** Save the model, each line's alloy and every node's state as <dir>/strength_loss (I/O rank; dir = <chk>/conductors). */
    void write_checkpoint (const std::string& dir) const;
    /**
     * Read them back on a restart. Aborts when the checkpoint's model, lines, nodes or alloys do not match this
     * run's. A checkpoint without the file (written without the strength loss) starts every node without loss.
     */
    void restore (const std::string& dir, const std::vector<std::unique_ptr<ConductorLine>>& lines);
    /** The log this class writes, for Conductors::log_files() (trimmed to the restart time on a restart). */
    std::string log_file () const { return m_dir + "/conductor_strength.dat"; }

private:
    void start (const std::vector<std::unique_ptr<ConductorLine>>& lines);
    void write_log (double time, const std::vector<std::unique_ptr<ConductorLine>>& lines, const std::vector<std::vector<double>>& node_T,
                    bool truncate) const;

    StrengthLossModel m_model;
    std::vector<std::string> m_names;
    std::vector<StrengthLossProps> m_p;
    std::string m_dir;
    bool m_started{false};
    bool m_restored{false};        //!< restore() ran: the log continues rather than starting afresh
    bool m_warned_range{false};    //!< the note that a node left the model's data was printed
    bool m_warned_floor{false};    //!< the note that Harvey's formula reached the fully annealed strength was printed
    bool m_warned_steel{false};    //!< the note that a steel-cored conductor passed 200 C was printed
    /** Per line, per node: Z [-] (morgan) or the fraction of the aluminium's strength left (harvey); empty on a line not followed. */
    std::vector<std::vector<double>> m_x;
};

} // namespace erf_conductors

#endif
