// SPDX-License-Identifier: Apache-2.0
// Local macOS profiler for single-threaded MPI ranks in the EMI benchmark.
// Only load in a dedicated pilot process. No collectives in the probe.
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mpi.h>
#include <string>
#include <sys/resource.h>
#include <type_traits>
#include <vector>

namespace {
using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point t) {
  return std::chrono::duration<double>(Clock::now() - t).count();
}
double cpu() {
  rusage u{};
  getrusage(RUSAGE_SELF, &u);
  return u.ru_utime.tv_sec + 1.e-6 * u.ru_utime.tv_usec;
}
struct Timer {
  double waits = 0, collective = 0, point = 0;
  long waitCalls = 0, collCalls = 0, pointCalls = 0;
} mpi;
int depth = 0;
struct Span {
  double &counter;
  bool outer;
  Clock::time_point start;
  Span(double &c, long &calls) : counter(c), outer(depth++ == 0), start(Clock::now()) {
    if (outer)
      ++calls;
  }
  ~Span() {
    if (outer)
      counter += elapsed(start);
    --depth;
  }
};
FILE *output(const char *kind) {
  const char *path = std::getenv("EMI_PROFILE");
  if (!path)
    return nullptr;
  int r = 0;
  PMPI_Comm_rank(MPI_COMM_WORLD, &r);
  return std::fopen((std::string(path) + "/" + kind + "-" + std::to_string(r) + ".csv").c_str(),
                    "a");
}
#define BIND(original)                                                                             \
  static_assert(std::is_same_v<decltype(&probe_##original), decltype(&original)>);                 \
  __attribute__((used, section("__DATA,__interpose"))) static const struct {                       \
    decltype(&original) a, b;                                                                      \
  } slot_##original = {probe_##original, original};
#define MEASURE(name, params, args, field, calls)                                                  \
  int probe_MPI_##name params {                                                                    \
    Span span(mpi.field, mpi.calls);                                                               \
    return PMPI_##name args;                                                                       \
  }                                                                                                \
  BIND(MPI_##name)
MEASURE(Wait, (MPI_Request * r, MPI_Status *s), (r, s), waits, waitCalls)
MEASURE(Waitall, (int n, MPI_Request *r, MPI_Status *s), (n, r, s), waits, waitCalls)
MEASURE(Waitany, (int n, MPI_Request *r, int *i, MPI_Status *s), (n, r, i, s), waits, waitCalls)
MEASURE(Waitsome, (int n, MPI_Request *r, int *m, int *i, MPI_Status *s), (n, r, m, i, s), waits,
        waitCalls)
MEASURE(Allreduce, (const void *a, void *b, int n, MPI_Datatype d, MPI_Op op, MPI_Comm c),
        (a, b, n, d, op, c), collective, collCalls)
MEASURE(Reduce, (const void *a, void *b, int n, MPI_Datatype d, MPI_Op op, int r, MPI_Comm c),
        (a, b, n, d, op, r, c), collective, collCalls)
MEASURE(Barrier, (MPI_Comm c), (c), collective, collCalls)
MEASURE(Bcast, (void *a, int n, MPI_Datatype d, int r, MPI_Comm c), (a, n, d, r, c), collective,
        collCalls)
MEASURE(Alltoall,
        (const void *a, int n, MPI_Datatype d, void *b, int m, MPI_Datatype e, MPI_Comm c),
        (a, n, d, b, m, e, c), collective, collCalls)
MEASURE(Allgather,
        (const void *a, int n, MPI_Datatype d, void *b, int m, MPI_Datatype e, MPI_Comm c),
        (a, n, d, b, m, e, c), collective, collCalls)
MEASURE(Allgatherv,
        (const void *a, int n, MPI_Datatype d, void *b, const int *m, const int *i, MPI_Datatype e,
         MPI_Comm c),
        (a, n, d, b, m, i, e, c), collective, collCalls)
MEASURE(Alltoallv,
        (const void *a, const int *n, const int *i, MPI_Datatype d, void *b, const int *m,
         const int *j, MPI_Datatype e, MPI_Comm c),
        (a, n, i, d, b, m, j, e, c), collective, collCalls)
MEASURE(Irecv, (void *a, int n, MPI_Datatype d, int r, int t, MPI_Comm c, MPI_Request *q),
        (a, n, d, r, t, c, q), point, pointCalls)
MEASURE(Isend, (const void *a, int n, MPI_Datatype d, int r, int t, MPI_Comm c, MPI_Request *q),
        (a, n, d, r, t, c, q), point, pointCalls)
MEASURE(Recv, (void *a, int n, MPI_Datatype d, int r, int t, MPI_Comm c, MPI_Status *s),
        (a, n, d, r, t, c, s), point, pointCalls)
MEASURE(Send, (const void *a, int n, MPI_Datatype d, int r, int t, MPI_Comm c), (a, n, d, r, t, c),
        point, pointCalls)

void record(const char *name, int id, const Timer &before, double seconds, double user) {
  if (auto f = output("events")) {
    std::fprintf(f, "%s,%d,%.9g,%.9g,%.9g,%.9g,%.9g,%ld,%ld,%ld\n", name, id, seconds, user,
                 mpi.waits - before.waits, mpi.collective - before.collective,
                 mpi.point - before.point, mpi.waitCalls - before.waitCalls,
                 mpi.collCalls - before.collCalls, mpi.pointCalls - before.pointCalls);
    std::fclose(f);
  }
}
int probe_MPI_Finalize() {
  record("total", 0, {}, 0, cpu());
#ifdef EMI_MEASURE_LAYOUT
  rusage usage{};
  if (!getrusage(RUSAGE_SELF, &usage))
    if (auto f = output("rss")) {
      std::fprintf(f, "%ld\n", usage.ru_maxrss);
      std::fclose(f);
    }
#endif
  return PMPI_Finalize();
}
BIND(MPI_Finalize)
} // namespace
#include <petscksp.h>
namespace {
struct Matrix {
  long long rows = 0, nnz = 0, off = 0, ghosts = 0;
};
PetscErrorCode counts(Mat a, Matrix &m) {
  if (!a)
    return PETSC_SUCCESS;
  MatInfo info{};
  PetscInt rows;
  PetscCall(MatGetLocalSize(a, &rows, nullptr));
  m.rows = rows;
  PetscCall(MatGetInfo(a, MAT_LOCAL, &info));
  m.nnz = static_cast<long long>(info.nz_used);
  PetscBool isMPI = PETSC_FALSE;
  PetscCall(PetscObjectTypeCompare((PetscObject)a, MATMPIAIJ, &isMPI));
  if (isMPI) {
    Mat diag, off;
    PetscInt cols;
    PetscCall(MatMPIAIJGetSeqAIJ(a, &diag, &off, nullptr));
    PetscCall(MatGetInfo(off, MAT_LOCAL, &info));
    PetscCall(MatGetLocalSize(off, nullptr, &cols));
    m.off = static_cast<long long>(info.nz_used);
    m.ghosts = cols;
  }
  return PETSC_SUCCESS;
}
int setups = 0, solves = 0;
PC recorded = nullptr;
PetscErrorCode hierarchy(PC pc) {
  if (!pc || pc == recorded)
    return PETSC_SUCCESS;
  PCType name = nullptr;
  PetscCall(PCGetType(pc, &name));
  if (!name || std::strcmp(name, PCGAMG))
    return PETSC_SUCCESS;
  PetscInt levels = 0;
  PetscCall(PCMGGetLevels(pc, &levels));
  if (levels <= 0)
    return PETSC_SUCCESS;
  recorded = pc;
  ++setups;
  for (PetscInt l = 0; l < levels; l++) {
    KSP k = nullptr;
    // The Down accessor splits a shared smoother. The generic one only reads it.
    if (l) {
      PetscCall(PCMGGetSmoother(pc, l, &k));
    } else {
      PetscCall(PCMGGetCoarseSolve(pc, &k));
    }
    Mat a = nullptr, p = nullptr;
    if (k)
      PetscCall(KSPGetOperators(k, nullptr, &a));
    if (l)
      PetscCall(PCMGGetInterpolation(pc, l, &p));
    Matrix A, P;
    PetscCall(counts(a, A));
    PetscCall(counts(p, P));
    if (auto f = output("levels")) {
      std::fprintf(f, "%d,%d,%d,%lld,%lld,%lld,%lld,%lld,%lld\n", setups, int(l), int(levels),
                   A.rows, A.nnz, A.off, A.ghosts, P.nnz, P.off);
      std::fclose(f);
    }
  }
  return PETSC_SUCCESS;
}
PetscErrorCode probe_PCSetUp(PC pc) {
  PetscCall(PCSetUp(pc));
  return hierarchy(pc);
}
BIND(PCSetUp)
PetscErrorCode probe_KSPSolve(KSP k, Vec b, Vec x) {
  static bool nested = false;
  if (nested)
    return KSPSolve(k, b, x);
  nested = true;
  auto before = mpi;
  double startCPU = cpu();
  auto start = Clock::now();
  auto err = KSPSolve(k, b, x);
  nested = false;
  PetscCall(err);
  record("solve", ++solves, before, elapsed(start), cpu() - startCPU);
#ifdef EMI_MEASURE_LAYOUT
  PetscInt size = 0;
  PetscCall(VecGetLocalSize(x, &size));
  if (auto f = output("rows")) {
    std::fprintf(f, "%d,%lld\n", solves, static_cast<long long>(size));
    std::fclose(f);
  }
#endif
  PC pc = nullptr;
  PetscCall(KSPGetPC(k, &pc));
  return hierarchy(pc);
}
BIND(KSPSolve)
} // namespace
