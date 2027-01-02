/*! Minimal instrumentation: per-cell particle counts as parallel VTK.
 * See include/LoadMapDumper.h for the interface and configuration. */

#include "LoadMapDumper.h"
#include "MPIdata.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cassert>
#include <sys/stat.h>
#include <string>
#include <vector>
#include <algorithm>

namespace {

struct LoadMapConfig {
  bool enabled = false;
  std::vector<int> cycles;
  std::string dir = "loadmap";
  bool debug = false;

  LoadMapConfig() {
    const char* cyc = getenv("IPIC_LOADMAP_CYCLES");
    if (!cyc || !*cyc)
      return;
    const char* p = cyc;
    while (*p) {
      char* end = nullptr;
      const long v = strtol(p, &end, 10);
      if (end == p)
        break;
      cycles.push_back(static_cast<int>(v));
      p = end;
      while (*p == ',' || *p == ' ')
        ++p;
    }
    enabled = !cycles.empty();
    if (const char* d = getenv("IPIC_LOADMAP_DIR"))
      if (*d)
        dir = d;
    debug = getenv("IPIC_LOADMAP_DEBUG") != nullptr;
  }
};

const LoadMapConfig& config() {
  static LoadMapConfig c;
  return c;
}

void write_coord_array(FILE* f, const char* name, double start, double d, int n) {
  // n values: start, start+d, ..., start+(n-1)*d; fixed decimals so pieces align.
  fprintf(f, "  <DataArray type=\"Float64\" Name=\"%s\" format=\"ascii\">\n   ", name);
  for (int i = 0; i < n; i++) {
    fprintf(f, "%.6f ", start + i * d);
    if (i % 8 == 7)
      fprintf(f, "\n   ");
  }
  fprintf(f, "\n  </DataArray>\n");
}

} // namespace

void write_load_map(
  int cycle,
  const Collective* col,
  const VCtopology3D* vct,
  const Grid3DCU* grid,
  Particles3D* part,
  int ns) {
  const LoadMapConfig& cfg = config();
  if (!cfg.enabled)
    return;
  if (std::find(cfg.cycles.begin(), cfg.cycles.end(), cycle) == cfg.cycles.end())
    return;

  const int rank = MPIdata::get_rank();
  const int nprocs = vct->getXLEN() * vct->getYLEN() * vct->getZLEN();

  // Local interior cells from the subdomain boundaries (guarded arrays
  // include one ghost layer per side).
  const int cx = vct->getCoordinates(0);
  const int cy = vct->getCoordinates(1);
  const int cz = vct->getCoordinates(2);
  const int x0 = col->getXBoundary(cx);
  const int y0 = col->getYBoundary(cy);
  const int z0 = col->getZBoundary(cz);
  const int lxc = col->getXBoundary(cx+1) - x0;
  const int lyc = col->getYBoundary(cy+1) - y0;
  const int lzc = col->getZBoundary(cz+1) - z0;
  const int NXC = col->getNxc();
  const int NYC = col->getNyc();
  const int NZC = col->getNzc();
  const double dx = col->getDx();
  const double dy = col->getDy();
  const double dz = col->getDz();
  assert_eq(lxc, grid->getNXC() - 2);
  assert_eq(lyc, grid->getNYC() - 2);
  assert_eq(lzc, grid->getNZC() - 2);

  // Count particles per interior cell, all species summed. The cell a
  // particle belongs to is computed exactly as the rest of the code does
  // (Grid3DCU::get_safe_cell_coordinates), so the counts are consistent
  // with charge deposition and the migration ownership test.
  std::vector<int> counts(static_cast<size_t>(lxc) * lyc * lzc, 0);
  long long rank_total = 0;
  long long outside_interior = 0;
  for (int s = 0; s < ns; s++) {
    Particles3D& p = part[s];
    const int nop = p.getNOP();
    rank_total += nop;
    const bool isSoA = nop > 0 && p.particlesAreSoA();
    const double* X = isSoA ? p.getXall() : nullptr;
    const double* Y = isSoA ? p.getYall() : nullptr;
    const double* Z = isSoA ? p.getZall() : nullptr;
    for (int i = 0; i < nop; i++) {
      int cx, cy, cz;
      if (isSoA)
        grid->get_safe_cell_coordinates(cx, cy, cz, X[i], Y[i], Z[i]);
      else
        grid->get_safe_cell_coordinates(cx, cy, cz, p.getX(i), p.getY(i), p.getZ(i));
      if (cx < 1 || cx > lxc || cy < 1 || cy > lyc || cz < 1 || cz > lzc)
        ++outside_interior;
      else
        counts[(static_cast<size_t>(cz - 1) * lyc + (cy - 1)) * lxc + (cx - 1)]++;
    }
  }

  if (cfg.debug)
    printf("[loadmap] cycle=%d rank=%d particles=%lld outside_interior=%lld\n",
           cycle, rank, rank_total, outside_interior);

  // Create the output directory (plain mkdir; not a collective operation).
  mkdir(cfg.dir.c_str(), 0755);

  // --- per-rank piece: loadmap/loadmap_c<cycle>_r<rank>.vtr ---
  {
    char path[512];
    snprintf(path, sizeof(path), "%s/loadmap_c%d_r%d.vtr", cfg.dir.c_str(), cycle, rank);
    FILE* f = fopen(path, "w");
    if (!f) {
      fprintf(stderr, "[loadmap] rank %d: cannot open %s\n", rank, path);
      return;
    }
    fprintf(f, "<?xml version=\"1.0\"?>\n");
    fprintf(f, "<VTKFile type=\"RectilinearGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n");
    // Serial XML file: WholeExtent must equal this piece's own extent
    // (the global extent lives only in the .pvtr master). A global
    // WholeExtent here makes ParaView misplace/stretch the piece.
    fprintf(f, " <RectilinearGrid WholeExtent=\"%d %d %d %d %d %d\">\n",
            x0, x0 + lxc, y0, y0 + lyc, z0, z0 + lzc);
    fprintf(f, "  <Piece Extent=\"%d %d %d %d %d %d\">\n", x0, x0 + lxc, y0, y0 + lyc, z0, z0 + lzc);
    fprintf(f, "   <CellData>\n");
    for (const char* name : {"ParticleCount", "Rank"}) {
      fprintf(f, "    <DataArray type=\"Int32\" Name=\"%s\" format=\"ascii\">\n     ", name);
      const size_t n = counts.size();
      for (size_t i = 0; i < n; i++) {
        const int value = (name[0] == 'P') ? counts[i] : rank;
        fprintf(f, "%d ", value);
        if (i % 8 == 7)
          fprintf(f, "\n     ");
      }
      fprintf(f, "\n    </DataArray>\n");
    }
    fprintf(f, "   </CellData>\n");
    fprintf(f, "   <Coordinates>\n");
    write_coord_array(f, "xCoordinates", x0 * dx, dx, lxc + 1);
    write_coord_array(f, "yCoordinates", y0 * dy, dy, lyc + 1);
    write_coord_array(f, "zCoordinates", z0 * dz, dz, lzc + 1);
    fprintf(f, "   </Coordinates>\n");
    fprintf(f, "  </Piece>\n");
    fprintf(f, " </RectilinearGrid>\n");
    fprintf(f, "</VTKFile>\n");
    fclose(f);
  }

  // --- parallel master file (rank 0 only): loadmap/loadmap_c<cycle>.pvtr ---
  // Every rank knows the full process grid, so rank 0 computes all piece
  // extents locally: no communication.
  if (rank == 0) {
    char path[512];
    snprintf(path, sizeof(path), "%s/loadmap_c%d.pvtr", cfg.dir.c_str(), cycle);
    FILE* f = fopen(path, "w");
    if (!f) {
      fprintf(stderr, "[loadmap] rank 0: cannot open %s\n", path);
      return;
    }
    fprintf(f, "<?xml version=\"1.0\"?>\n");
    fprintf(f, "<VTKFile type=\"PRectilinearGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n");
    fprintf(f, " <PRectilinearGrid WholeExtent=\"0 %d 0 %d 0 %d\" GhostLevel=\"0\">\n", NXC, NYC, NZC);
    fprintf(f, "  <PCellData>\n");
    fprintf(f, "   <PDataArray type=\"Int32\" Name=\"ParticleCount\"/>\n");
    fprintf(f, "   <PDataArray type=\"Int32\" Name=\"Rank\"/>\n");
    fprintf(f, "  </PCellData>\n");
    fprintf(f, "  <PPointData/>\n");
    // Coordinate values live in each piece file; the master only declares
    // the arrays (the parallel format requires PCoordinates, not Coordinates).
    fprintf(f, "  <PCoordinates>\n");
    fprintf(f, "   <PDataArray type=\"Float64\" Name=\"xCoordinates\"/>\n");
    fprintf(f, "   <PDataArray type=\"Float64\" Name=\"yCoordinates\"/>\n");
    fprintf(f, "   <PDataArray type=\"Float64\" Name=\"zCoordinates\"/>\n");
    fprintf(f, "  </PCoordinates>\n");
    // MPI_Cart_create uses dims {XLEN, YLEN, ZLEN}, i.e. rank =
    // ix*(YLEN*ZLEN) + iy*ZLEN + iz (x slowest, z fastest).
    for (int r = 0; r < nprocs; r++) {
      const int ix = r / (vct->getYLEN() * vct->getZLEN());
      const int iy = (r / vct->getZLEN()) % vct->getYLEN();
      const int iz = r % vct->getZLEN();
      const int rx = col->getXBoundary(ix);
      const int ry = col->getYBoundary(iy);
      const int rz = col->getZBoundary(iz);
      fprintf(f, "  <Piece Extent=\"%d %d %d %d %d %d\" Source=\"loadmap_c%d_r%d.vtr\"/>\n",
              rx, col->getXBoundary(ix+1), ry, col->getYBoundary(iy+1),
              rz, col->getZBoundary(iz+1), cycle, r);
    }
    fprintf(f, " </PRectilinearGrid>\n");
    fprintf(f, "</VTKFile>\n");
    fclose(f);
  }
}
