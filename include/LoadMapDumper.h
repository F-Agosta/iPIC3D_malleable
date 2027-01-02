/*! Minimal instrumentation: per-cell particle counts as parallel VTK.
 *
 * Opt-in via environment variables (no input-deck keys, no effect on
 * normal runs):
 *   IPIC_LOADMAP_CYCLES  comma-separated list of cycle numbers at which to
 *                        dump (e.g. "0,25,50,75,99"). Unset => disabled.
 *   IPIC_LOADMAP_DIR     output directory (default "loadmap"), relative to
 *                        the working directory of each rank.
 *   IPIC_LOADMAP_DEBUG   if set, each rank prints its particle total to the
 *                        log at every dump cycle (verification aid).
 *
 * At each configured cycle (called after that cycle's particle migration)
 * each rank writes loadmap/loadmap_c<cycle>_r<rank>.vtr: a VTK XML
 * RectilinearGrid piece covering only its own interior cells (no ghosts),
 * with cell-data arrays ParticleCount (all species summed) and Rank.
 * Rank 0 also writes loadmap/loadmap_c<cycle>.pvtr referencing all pieces.
 * No collective communication: one file per rank, plain sequential writes.
 */

#ifndef LoadMapDumper_H
#define LoadMapDumper_H

#include "Collective.h"
#include "VCtopology3D.h"
#include "Grid3DCU.h"
#include "Particles3D.h"

void write_load_map(
  int cycle,
  const Collective* col,
  const VCtopology3D* vct,
  const Grid3DCU* grid,
  Particles3D* part,
  int ns);

#endif
