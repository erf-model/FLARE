#ifndef ERF_FILE_EXISTS_IO_H_
#define ERF_FILE_EXISTS_IO_H_

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Utility.H>

#include <string>

/**
 * Whether a checkpoint file exists, asked on the I/O rank and broadcast.
 *
 * A restart reads an optional field only when its file is there, and the read
 * (VisMF::Read, a particle Restart) is collective. Each rank asking the file
 * system itself can get different answers where the metadata lags (a parallel
 * file system right after the checkpoint was written); the ranks then part ways,
 * some reading and some not, and the run hangs. One answer for all ranks keeps
 * them together, and the file system sees one query instead of one per rank.
 * ERF's FireCoupler finds the checkpoint's levels the same way.
 *
 * Collective: every rank must call it.
 */
inline bool flare_file_exists_on_io (const std::string& path)
{
    int exists = 0;
    if (amrex::ParallelDescriptor::IOProcessor()) {
        exists = amrex::FileExists(path) ? 1 : 0;
    }
    amrex::ParallelDescriptor::Bcast(&exists, 1, amrex::ParallelDescriptor::IOProcessorNumber());
    return exists != 0;
}

#endif
