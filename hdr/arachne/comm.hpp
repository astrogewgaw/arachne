#ifndef ARACHNE_COMM_HPP
#define ARACHNE_COMM_HPP

#ifdef ARACHNE_USE_MPI
#  include <mpi.h>
#endif

/**
 * The few collective operations arachne needs. Without MPI (ARACHNE_MPI=OFF), there is one
 * rank and they do nothing.
 */
namespace arachne::comm {
  inline void barrier() {
#ifdef ARACHNE_USE_MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif
  }

  /** True on every rank if `flag` is true on any rank. **/
  inline bool anyof(bool flag) {
#ifdef ARACHNE_USE_MPI
    int local = flag ? 1 : 0, global = 0;
    MPI_Allreduce(&local, &global, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    return global != 0;
#else
    return flag;
#endif
  }

  /** Rank `root`'s value, on every rank. **/
  inline double broadcast(double value, int root = 0) {
#ifdef ARACHNE_USE_MPI
    MPI_Bcast(&value, 1, MPI_DOUBLE, root, MPI_COMM_WORLD);
#else
    (void)root;
#endif
    return value;
  }
}  // namespace arachne::comm

#endif
