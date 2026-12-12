#include <stddef.h>
#include <mpi.h>

/* Run the entire loop in C so the timed batch crosses the Julia/C boundary once. */
void reduce_series(void *v, int n, int iters, int all, int complex_values) {
    const MPI_Datatype type = complex_values ? MPI_C_DOUBLE_COMPLEX : MPI_DOUBLE;
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    for (int i = 0; i < iters; ++i) {
        if (all) {
            MPI_Allreduce(MPI_IN_PLACE, v, n, type, MPI_SUM, MPI_COMM_WORLD);
        } else {
            MPI_Reduce(rank == 0 ? MPI_IN_PLACE : v, rank == 0 ? v : NULL,
                       n, type, MPI_SUM, 0, MPI_COMM_WORLD);
        }
    }
}
