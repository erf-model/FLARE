#include "ERF_LogTrim.H"

#include <AMReX.H>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <vector>

using namespace amrex;

namespace erf_conductors {

void trim_log_after (const std::string& fname, double t, bool at_too)
{
    std::ifstream in(fname);
    if (!in) { return; }
    std::vector<std::string> kept;
    std::string line;
    bool dropped = false;
    // the logs print the time to ten significant digits
    const double tol = 1.0e-9 * std::max(1.0, std::abs(t));
    while (std::getline(in, line)) {
        std::istringstream ls(line);
        double row_t = 0.0;
        if ((ls >> row_t) && (row_t > t + tol || (at_too && row_t > t - tol))) { dropped = true; continue; }
        kept.push_back(line);
    }
    in.close();
    if (!dropped) { return; }
    std::ofstream out(fname, std::ios::trunc);
    if (!out) { Abort("cannot rewrite the conductor log '" + fname + "'"); }
    for (const auto& l : kept) { out << l << "\n"; }
}

} // namespace erf_conductors
