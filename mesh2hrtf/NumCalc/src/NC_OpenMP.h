// OpenMP runtime calls for NumCalc. A build without OpenMP (make OPENMP_FLAGS=)
// ignores the pragmas and these stand-ins make it behave as one thread.
#ifndef NC_OPENMP_H
#define NC_OPENMP_H

#ifdef _OPENMP
#include <omp.h>
#else
#include <chrono>
inline int omp_get_max_threads() { return 1; }
inline int omp_get_num_threads() { return 1; }
inline int omp_get_thread_num() { return 0; }
inline double omp_get_wtime()
{
	return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
#endif

#endif
