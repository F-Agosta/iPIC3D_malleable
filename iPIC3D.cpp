/* iPIC3D was originally developed by Stefano Markidis and Giovanni Lapenta.
 * This release was contributed by Alec Johnson and Ivy Bo Peng.
 * Publications that use results from iPIC3D need to properly cite
 * 'S. Markidis, G. Lapenta, and Rizwan-uddin. "Multi-scale simulations of
 * plasma with iPIC3D." Mathematics and Computers in Simulation 80.7 (2010): 1509-1519.'
 *
 *        Copyright 2015 KTH Royal Institute of Technology
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *         http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */


#include "MPIdata.h"
#include "iPic3D.h"
#include "debug.h"
#include "TimeTasks.h"
#include <stdio.h>
#ifdef USE_DMR
#include "dmr.h"
#endif

using namespace iPic3D;

#ifdef USE_DMR

// Scripted resize policy: the input-file key DMRSchedule holds
// whitespace-separated "cycle@target" pairs (e.g. "20@4 40@8 60@4").
// The active target is the last entry with entry cycle <= current cycle;
// all ranks parse the same input file and therefore agree without any
// communication. Rank 0 additionally pins the exact process count so the
// test replays a deterministic resize chain.
static DMRSuggestion ipic_dmr_suggestion(c_Solver& solver, int cycle)
{
  const int nprocs = MPIdata::get_nprocs();
  int target = nprocs;
  for (const auto& entry : solver.getDMRSchedule())
    if (cycle >= entry.first) target = entry.second;

  if (target == nprocs) return SHOULD_STAY;
  // never resize out of the last cycle of the run
  if (cycle >= solver.LastCycle() - 1) return SHOULD_STAY;

  if (target < nprocs && target == 1) {
    // DMR shrinks by removing whole nodes; it cannot reduce the process
    // count on a retained node except through SHOULD_MINIMIZE, which sets
    // the surviving node to a single process. This is the only expressible
    // shrink when the whole run lives on one node.
    return SHOULD_MINIMIZE;
  }

  if (solver.get_myrank() == 0) {
    // pin the exact process delta once per target: re-pinning while an
    // expansion is already pending makes DMRlib complain, and the pin
    // persists in the controller until the reconfiguration happens
    static int pinned_target = -1;
    if (target != pinned_target) {
      if (target > nprocs) dmr_set_procs_next_expand(target - nprocs);
      else                  dmr_set_procs_next_shrink(nprocs - target);
      pinned_target = target;
    }
  }
  return (target > nprocs) ? SHOULD_EXPAND : SHOULD_SHRINK;
}

// Write the resize checkpoint of the current generation. The barrier
// guarantees every restart file is complete before any process proceeds
// towards the reconfiguration, so the next generation can never observe
// partial files.
static void ipic_checkpoint(c_Solver& solver, int cycle)
{
  solver.write_checkpoint(cycle);
  MPI_Barrier(MPIdata::get_PicGlobalComm());
}

#endif // USE_DMR

int main(int argc, char **argv) {

 MPIdata::init(&argc, &argv);

#ifdef USE_DMR
 // Program starting point of every generation (initial launch and every
 // reconfigured relaunch). dmr_init tells this generation whether it must
 // rebuild the simulation from the checkpoint files.
 DMRAction action = dmr_init(argc, argv);
 const bool restart_from_files =
     (action == RESTART || action == RESTART_RECONFIGURE);
#else
 const bool restart_from_files = false;
#endif

 bool resized = false;
 {
  iPic3D::c_Solver KCode;
  KCode.Init(argc, argv, restart_from_files);

#ifdef USE_DMR
  // children of an expansion must release the intercommunicator before
  // computing. The parent generation frees DMR_INTERCOMM inside
  // dmr_finalize(); freeing an intercommunicator is collective over BOTH
  // groups, so the children have to participate in that free - otherwise
  // the parent's one-sided free leaves dangling state in the children's
  // MPI layer (observed as late heap corruption / SIGSEGV in MPI-heavy code)
  if (action == RESTART_RECONFIGURE) {
    if (dmr_intercomm_available())
      MPI_Comm_free(&DMR_INTERCOMM);
    dmr_reconfigure();
  }
#endif

  timeTasks.resetCycle();
  KCode.CalculateMoments();
  KCode.dump_moments_diag("pre-loop");
  for (int i = KCode.FirstCycle(); i < KCode.LastCycle(); i++) {

    if (KCode.get_myrank() == 0)
      printf(" ======= Cycle %d ======= \n",i);

    timeTasks.resetCycle();
    KCode.CalculateField(i);
    KCode.dump_moments_diag("in-loop");
    KCode.ParticlesMover();
    KCode.CalculateB();
    KCode.CalculateMoments();
    KCode.WriteOutput(i);

#ifdef USE_DMR
    // end of cycle: suggest (or check on) a reconfiguration
    DMRAction check = dmr_check(ipic_dmr_suggestion(KCode, i));
    if (check == CHECKPOINT_FINALIZE) {
      // shrink: checkpoint this generation and hand over to the new one
      ipic_checkpoint(KCode, i);
      resized = true;
      break;
    }
    if (check == RECONFIGURE) {
      // expand: checkpoint BEFORE dmr_reconfigure() spawns the children
      ipic_checkpoint(KCode, i);
      if (dmr_reconfigure() == CHECKPOINT_FINALIZE) {
        // this is the old generation: hand over
        resized = true;
        break;
      }
      // the handover did not happen (e.g. the spawn failed): continuing to
      // compute would leave DMR in a state that expects dmr_finalize()
      if (KCode.get_myrank() == 0)
        fprintf(stderr, "DMR expand failed at cycle %d: aborting\n", i);
      MPI_Abort(MPIdata::get_PicGlobalComm(), 1);
    }
#endif
  }

  if (resized)
    // generation teardown for a reconfiguration: timers only, no finalize
    // checkpoint and no MPI finalize (dmr_finalize handles both)
    KCode.stop_timing();
  else
    KCode.Finalize();
 } // ~c_Solver: generation teardown

#ifdef USE_DMR
 // resized generations exit inside dmr_finalize(); for the final generation
 // it only cleans up DMR resources and returns
 dmr_finalize();
#endif

 // close MPI
 MPIdata::instance().finalize_mpi();

 return 0;
}
