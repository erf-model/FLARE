#ifndef ERF_LOG_TRIM_H
#define ERF_LOG_TRIM_H

/** Cutting a diagnostics log back to a restart's time. */

#include <string>

namespace erf_conductors {

/**
 * Drop the data rows of a whitespace-separated log whose time (the first column) is later than t,
 * keeping the header and every other line: a run restarted from a checkpoint at t continues the
 * log from there, without the rows the run it continues wrote after the checkpoint. With at_too
 * the row at t goes as well, for a log whose rows carry the time a step starts at (the restarted
 * run writes that row again). A missing file is left alone. Call on one rank.
 */
void trim_log_after (const std::string& fname, double t, bool at_too = false);

} // namespace erf_conductors

#endif
