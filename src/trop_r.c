/*
 * R interface for the fasttrop C core. Each entry point examines its inputs,
 * gives raw pointers to trop_core.c, and returns the time in the C code. Thus,
 * the caller can separate the cost of the C code from the cost of the R code.
 */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include "trop_core.h"

/* ---- helpers ---------------------------------------------------------- */

static void chk_fn(void *data) { (void) data; R_CheckUserInterrupt(); }
static int r_interrupt(void) { return !R_ToplevelExec(chk_fn, NULL); }

static void fail_rc(int rc) {
  if (rc == TROP_ERR_ALLOC) Rf_error("fasttrop: the C code could not get the necessary memory.");
  if (rc == TROP_ERR_INTERRUPT) Rf_error("fasttrop: the user stopped the calculation.");
  if (rc == TROP_ERR_INPUT) Rf_error("fasttrop: the C code got an incorrect input.");
  if (rc == TROP_ERR_NUMERIC) Rf_error("fasttrop: the singular value decomposition failed.");
  if (rc != TROP_OK) Rf_error("fasttrop: the C code stopped with error code %d.", rc);
}

static double list_num(SEXP lst, const char *name, double def) {
  SEXP nms = Rf_getAttrib(lst, R_NamesSymbol);
  for (R_xlen_t k = 0; k < XLENGTH(lst); k++) {
    if (strcmp(CHAR(STRING_ELT(nms, k)), name) == 0) return Rf_asReal(VECTOR_ELT(lst, k));
  }
  return def;
}

static trop_opts read_opts(SEXP control) {
  if (!Rf_isNewList(control)) Rf_error("`control` must be a list.");
  trop_opts o;
  o.max_iter = (int) list_num(control, "max_iter", 100);
  o.max_inner = (int) list_num(control, "max_inner", 10);
  o.tol = list_num(control, "tol", 1e-6);
  o.threads = (int) list_num(control, "threads", 1);
  o.warm = (int) list_num(control, "warm", 1);
  o.solver = (int) list_num(control, "solver", 0);
  o.full_svd = (int) list_num(control, "svd", 1);
  o.midpoint = (int) list_num(control, "time_center", 0);
  o.throttle = (int) list_num(control, "throttle", 0);
  o.fault = (int) list_num(control, "fault", 0);
  if (o.max_iter < 1 || o.max_inner < 1 || !(o.tol > 0)) Rf_error("The control options are not correct.");
  return o;
}

static void check_matrix(SEXP x, int type, int N, int T, const char *nm) {
  if (TYPEOF(x) != type) Rf_error("`%s` has the wrong storage type.", nm);
  if (XLENGTH(x) != (R_xlen_t) N * (R_xlen_t) T) Rf_error("`%s` must have N x T entries.", nm);
}

static trop_panel read_panel(SEXP Y, SEXP W, SEXP obs, SEXP X) {
  if (!Rf_isMatrix(Y) || TYPEOF(Y) != REALSXP) Rf_error("`Y` must be a double matrix.");
  SEXP dim = Rf_getAttrib(Y, R_DimSymbol);
  trop_panel p;
  p.N = INTEGER(dim)[0];
  p.T = INTEGER(dim)[1];
  check_matrix(W, INTSXP, p.N, p.T, "W");
  check_matrix(obs, INTSXP, p.N, p.T, "obs");
  p.Y = REAL(Y);
  p.W = INTEGER(W);
  p.obs = INTEGER(obs);
  p.X = NULL;
  p.p = 0;
  p.resid = 0;
  if (!Rf_isNull(X)) {
    R_xlen_t NT = (R_xlen_t) p.N * (R_xlen_t) p.T;
    if (TYPEOF(X) != REALSXP) Rf_error("`X` must be a double array.");
    if (NT < 1 || XLENGTH(X) % NT != 0) Rf_error("`X` must have N x T x p entries.");
    p.p = (int) (XLENGTH(X) / NT);
    p.X = p.p > 0 ? REAL(X) : NULL;
  }
  return p;
}

static SEXP phi_vec(int p) {
  SEXP out = Rf_allocVector(REALSXP, p);
  for (int m = 0; m < p; m++) REAL(out)[m] = NAN;
  return out;
}

static SEXP named_list(int n, const char **names) {
  SEXP out = PROTECT(Rf_allocVector(VECSXP, n));
  SEXP nm = PROTECT(Rf_allocVector(STRSXP, n));
  for (int k = 0; k < n; k++) SET_STRING_ELT(nm, k, Rf_mkChar(names[k]));
  Rf_setAttrib(out, R_NamesSymbol, nm);
  UNPROTECT(2);
  return out;
}

static SEXP lambda3(const double *v) {
  SEXP out = PROTECT(Rf_allocVector(REALSXP, 3));
  SEXP nm = PROTECT(Rf_allocVector(STRSXP, 3));
  REAL(out)[0] = v[0]; REAL(out)[1] = v[1]; REAL(out)[2] = v[2];
  SET_STRING_ELT(nm, 0, Rf_mkChar("time"));
  SET_STRING_ELT(nm, 1, Rf_mkChar("unit"));
  SET_STRING_ELT(nm, 2, Rf_mkChar("nn"));
  Rf_setAttrib(out, R_NamesSymbol, nm);
  UNPROTECT(2);
  return out;
}

static SEXP trace_matrix(const double *tr, int n, int max_trace) {
  int m = n < max_trace ? n : max_trace;
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, m, TROP_TRACE_COLS));
  for (int j = 0; j < TROP_TRACE_COLS; j++)
    for (int k = 0; k < m; k++) REAL(out)[k + (R_xlen_t) m * j] = tr[k + (R_xlen_t) max_trace * j];
  UNPROTECT(1);
  return out;
}

static void read_lambda(SEXP lambda, double *lt, double *lu, double *ln) {
  if (TYPEOF(lambda) != REALSXP || XLENGTH(lambda) != 3) Rf_error("`lambda` must be a double vector of length 3.");
  *lt = REAL(lambda)[0]; *lu = REAL(lambda)[1]; *ln = REAL(lambda)[2];
  if (!(*lt >= 0) || !(*lu >= 0) || !(*ln >= 0) || isinf(*lt) || isinf(*lu))
    Rf_error("`lambda` must have finite non-negative time and unit values and a non-negative nn value.");
}

/* ---- entry points ------------------------------------------------------ */

SEXP C_fit_weighted(SEXP Y, SEXP w, SEXP lambda_nn, SEXP control) {
  if (!Rf_isMatrix(Y) || TYPEOF(Y) != REALSXP) Rf_error("`Y` must be a double matrix.");
  SEXP dim = Rf_getAttrib(Y, R_DimSymbol);
  int N = INTEGER(dim)[0], T = INTEGER(dim)[1];
  check_matrix(w, REALSXP, N, T, "w");
  trop_opts o = read_opts(control);
  SEXP alpha = PROTECT(Rf_allocVector(REALSXP, N));
  SEXP beta = PROTECT(Rf_allocVector(REALSXP, T));
  SEXP L = PROTECT(Rf_allocMatrix(REALSXP, N, T));
  int iters = 0, conv = 0;
  trop_qos_enter(&o);
  int rc = trop_fit_weighted(N, T, REAL(Y), REAL(w), Rf_asReal(lambda_nn), &o,
                             REAL(alpha), REAL(beta), REAL(L), &iters, &conv);
  trop_qos_leave(&o);
  if (rc != TROP_OK) { UNPROTECT(3); fail_rc(rc); }
  const char *nm[] = {"alpha", "beta", "L", "iterations", "converged"};
  SEXP out = PROTECT(named_list(5, nm));
  SET_VECTOR_ELT(out, 0, alpha);
  SET_VECTOR_ELT(out, 1, beta);
  SET_VECTOR_ELT(out, 2, L);
  SET_VECTOR_ELT(out, 3, Rf_ScalarInteger(iters));
  SET_VECTOR_ELT(out, 4, Rf_ScalarLogical(conv));
  UNPROTECT(4);
  return out;
}

SEXP C_local_estimate(SEXP Y, SEXP W, SEXP obs, SEXP X, SEXP lambda, SEXP control) {
  trop_panel p = read_panel(Y, W, obs, X);
  trop_opts o = read_opts(control);
  double lt, lu, ln;
  read_lambda(lambda, &lt, &lu, &ln);
  SEXP tau = PROTECT(Rf_allocMatrix(REALSXP, p.N, p.T));
  SEXP phi = PROTECT(phi_vec(p.p));
  double att = NAN, t0 = trop_wtime();
  trop_counts cnt = {0, 0, 0, 0};
  trop_qos_enter(&o);
  int rc = trop_local_estimate(&p, lt, lu, ln, &o, REAL(tau), &att, &cnt,
                               p.p > 0 ? REAL(phi) : NULL);
  trop_qos_leave(&o);
  double el = trop_wtime() - t0;
  if (rc != TROP_OK) { UNPROTECT(2); fail_rc(rc); }
  const char *nm[] = {"att", "tau", "n_used", "n_skipped", "n_nonconverged", "n_failed",
                      "kernel_seconds", "phi"};
  SEXP out = PROTECT(named_list(8, nm));
  SET_VECTOR_ELT(out, 0, Rf_ScalarReal(att));
  SET_VECTOR_ELT(out, 1, tau);
  SET_VECTOR_ELT(out, 2, Rf_ScalarInteger(cnt.used));
  SET_VECTOR_ELT(out, 3, Rf_ScalarInteger(cnt.skipped));
  SET_VECTOR_ELT(out, 4, Rf_ScalarInteger(cnt.nonconv));
  SET_VECTOR_ELT(out, 5, Rf_ScalarInteger(cnt.failed));
  SET_VECTOR_ELT(out, 6, Rf_ScalarReal(el));
  SET_VECTOR_ELT(out, 7, phi);
  UNPROTECT(3);
  return out;
}

SEXP C_residualize(SEXP Y, SEXP W, SEXP obs, SEXP X, SEXP control) {
  trop_panel p = read_panel(Y, W, obs, X);
  trop_opts o = read_opts(control);
  if (p.p < 1) Rf_error("`X` must have at least one covariate.");
  SEXP phi = PROTECT(phi_vec(p.p));
  trop_qos_enter(&o);
  int rc = trop_residualize(&p, &o, REAL(phi));
  trop_qos_leave(&o);
  if (rc != TROP_OK) { UNPROTECT(1); fail_rc(rc); }
  UNPROTECT(1);
  return phi;
}

SEXP C_local_loocv(SEXP Y, SEXP W, SEXP obs, SEXP X, SEXP lambda, SEXP cells, SEXP control) {
  trop_panel p = read_panel(Y, W, obs, X);
  trop_opts o = read_opts(control);
  double lt, lu, ln;
  read_lambda(lambda, &lt, &lu, &ln);
  int n_cells = 0;
  const int *cp = NULL;
  if (!Rf_isNull(cells)) {
    if (TYPEOF(cells) != INTSXP) Rf_error("`cells` must be an integer vector.");
    n_cells = (int) XLENGTH(cells);
    cp = INTEGER(cells);
  }
  double Q = NAN, t0 = trop_wtime();
  trop_counts cnt = {0, 0, 0, 0};
  trop_qos_enter(&o);
  int rc = trop_local_loocv(&p, lt, lu, ln, cp, n_cells, &o, &Q, &cnt);
  trop_qos_leave(&o);
  double el = trop_wtime() - t0;
  fail_rc(rc);
  const char *nm[] = {"Q", "n_valid", "n_skipped", "n_nonconverged", "n_failed", "kernel_seconds"};
  SEXP out = PROTECT(named_list(6, nm));
  SET_VECTOR_ELT(out, 0, Rf_ScalarReal(Q));
  SET_VECTOR_ELT(out, 1, Rf_ScalarInteger(cnt.used));
  SET_VECTOR_ELT(out, 2, Rf_ScalarInteger(cnt.skipped));
  SET_VECTOR_ELT(out, 3, Rf_ScalarInteger(cnt.nonconv));
  SET_VECTOR_ELT(out, 4, Rf_ScalarInteger(cnt.failed));
  SET_VECTOR_ELT(out, 5, Rf_ScalarReal(el));
  UNPROTECT(1);
  return out;
}

SEXP C_local_search(SEXP Y, SEXP W, SEXP obs, SEXP X, SEXP g_time, SEXP g_unit, SEXP g_nn,
                    SEXP cells, SEXP max_cycles, SEXP control) {
  trop_panel p = read_panel(Y, W, obs, X);
  trop_opts o = read_opts(control);
  if (TYPEOF(g_time) != REALSXP || TYPEOF(g_unit) != REALSXP || TYPEOF(g_nn) != REALSXP)
    Rf_error("Grids must be double vectors.");
  int n_cells = 0;
  const int *cp = NULL;
  if (!Rf_isNull(cells)) {
    if (TYPEOF(cells) != INTSXP) Rf_error("`cells` must be an integer vector.");
    n_cells = (int) XLENGTH(cells);
    cp = INTEGER(cells);
  }
  int nt = (int) XLENGTH(g_time), nu = (int) XLENGTH(g_unit), nn = (int) XLENGTH(g_nn);
  int max_trace = 3 * (nt + nu + nn) * (Rf_asInteger(max_cycles) + 2) + 8;
  double *trace = (double *) R_alloc((size_t) max_trace * TROP_TRACE_COLS, sizeof(double));
  double best[3] = {NAN, NAN, NAN}, score = NAN, t0 = trop_wtime();
  int n_evals = 0;
  trop_qos_enter(&o);
  int rc = trop_local_search(&p, REAL(g_time), nt, REAL(g_unit), nu, REAL(g_nn), nn, cp, n_cells,
                             Rf_asInteger(max_cycles), &o, r_interrupt, best, &score, &n_evals,
                             trace, max_trace);
  trop_qos_leave(&o);
  double el = trop_wtime() - t0;
  fail_rc(rc);
  const char *nm[] = {"lambda", "score", "n_evals", "trace", "kernel_seconds"};
  SEXP out = PROTECT(named_list(5, nm));
  SET_VECTOR_ELT(out, 0, lambda3(best));
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal(score));
  SET_VECTOR_ELT(out, 2, Rf_ScalarInteger(n_evals));
  SET_VECTOR_ELT(out, 3, trace_matrix(trace, n_evals, max_trace));
  SET_VECTOR_ELT(out, 4, Rf_ScalarReal(el));
  UNPROTECT(1);
  return out;
}

SEXP C_global_estimate(SEXP Y, SEXP W, SEXP obs, SEXP X, SEXP treated, SEXP k, SEXP lambda,
                       SEXP control) {
  trop_panel p = read_panel(Y, W, obs, X);
  trop_opts o = read_opts(control);
  double lt, lu, ln;
  read_lambda(lambda, &lt, &lu, &ln);
  if (TYPEOF(treated) != INTSXP || XLENGTH(treated) < 1) Rf_error("`treated` must be a non-empty integer vector.");
  SEXP tau = PROTECT(Rf_allocMatrix(REALSXP, p.N, p.T));
  SEXP phi = PROTECT(phi_vec(p.p));
  double att = NAN, t0 = trop_wtime();
  trop_counts cnt = {0, 0, 0, 0};
  trop_qos_enter(&o);
  int rc = trop_global_estimate(&p, INTEGER(treated), (int) XLENGTH(treated), Rf_asInteger(k),
                                lt, lu, ln, &o, REAL(tau), &att, &cnt,
                                p.p > 0 ? REAL(phi) : NULL);
  trop_qos_leave(&o);
  double el = trop_wtime() - t0;
  if (rc != TROP_OK) { UNPROTECT(2); fail_rc(rc); }
  const char *nm[] = {"att", "tau", "converged", "n_skipped", "n_failed", "kernel_seconds", "phi"};
  SEXP out = PROTECT(named_list(7, nm));
  SET_VECTOR_ELT(out, 0, Rf_ScalarReal(att));
  SET_VECTOR_ELT(out, 1, tau);
  SET_VECTOR_ELT(out, 2, Rf_ScalarLogical(cnt.nonconv == 0 && cnt.failed == 0));
  SET_VECTOR_ELT(out, 3, Rf_ScalarInteger(cnt.skipped));
  SET_VECTOR_ELT(out, 4, Rf_ScalarInteger(cnt.failed));
  SET_VECTOR_ELT(out, 5, Rf_ScalarReal(el));
  SET_VECTOR_ELT(out, 6, phi);
  UNPROTECT(3);
  return out;
}

static trop_panel control_panel(SEXP Yc, SEXP obs_c, SEXP Wzero, SEXP Xc) {
  return read_panel(Yc, Wzero, obs_c, Xc);
}

/* R keeps a matrix by columns. The C code reads each placebo set as one row
 * in row-major order. Thus, the sets matrix of R is copied in that order. */
static const int *sets_by_row(SEXP sets) {
  SEXP sd = Rf_getAttrib(sets, R_DimSymbol);
  int n = INTEGER(sd)[0], m = INTEGER(sd)[1];
  int *out = (int *) R_alloc((n > 0 && m > 0) ? (size_t) n * (size_t) m : 1, sizeof(int));
  const int *x = INTEGER(sets);
  for (int r = 0; r < n; r++)
    for (int c = 0; c < m; c++) out[(size_t) r * (size_t) m + c] = x[r + (size_t) n * c];
  return out;
}

SEXP C_global_placebo(SEXP Yc, SEXP obs_c, SEXP Wzero, SEXP Xc, SEXP k, SEXP sets, SEXP lambda,
                      SEXP control) {
  trop_panel pc = control_panel(Yc, obs_c, Wzero, Xc);
  trop_opts o = read_opts(control);
  double lt, lu, ln;
  read_lambda(lambda, &lt, &lu, &ln);
  if (!Rf_isMatrix(sets) || TYPEOF(sets) != INTSXP) Rf_error("`sets` must be an integer matrix.");
  SEXP sd = Rf_getAttrib(sets, R_DimSymbol);
  double rmse = NAN, t0 = trop_wtime();
  trop_counts cnt = {0, 0, 0, 0};
  trop_qos_enter(&o);
  int rc = trop_global_placebo(&pc, Rf_asInteger(k), sets_by_row(sets), INTEGER(sd)[0], INTEGER(sd)[1],
                               lt, lu, ln, &o, &rmse, &cnt);
  trop_qos_leave(&o);
  double el = trop_wtime() - t0;
  fail_rc(rc);
  const char *nm[] = {"rmse", "n_valid", "n_skipped", "n_nonconverged", "n_failed",
                      "kernel_seconds"};
  SEXP out = PROTECT(named_list(6, nm));
  SET_VECTOR_ELT(out, 0, Rf_ScalarReal(rmse));
  SET_VECTOR_ELT(out, 1, Rf_ScalarInteger(cnt.used));
  SET_VECTOR_ELT(out, 2, Rf_ScalarInteger(cnt.skipped));
  SET_VECTOR_ELT(out, 3, Rf_ScalarInteger(cnt.nonconv));
  SET_VECTOR_ELT(out, 4, Rf_ScalarInteger(cnt.failed));
  SET_VECTOR_ELT(out, 5, Rf_ScalarReal(el));
  UNPROTECT(1);
  return out;
}

SEXP C_global_search(SEXP Yc, SEXP obs_c, SEXP Wzero, SEXP Xc, SEXP k, SEXP sets, SEXP g_time,
                     SEXP g_unit, SEXP g_nn, SEXP init, SEXP max_cycles, SEXP control) {
  trop_panel pc = control_panel(Yc, obs_c, Wzero, Xc);
  trop_opts o = read_opts(control);
  if (!Rf_isMatrix(sets) || TYPEOF(sets) != INTSXP) Rf_error("`sets` must be an integer matrix.");
  if (TYPEOF(init) != REALSXP || XLENGTH(init) != 3) Rf_error("`init` must be a double vector of length 3.");
  SEXP sd = Rf_getAttrib(sets, R_DimSymbol);
  int nt = (int) XLENGTH(g_time), nu = (int) XLENGTH(g_unit), nn = (int) XLENGTH(g_nn);
  int mc = Rf_asInteger(max_cycles);
  int max_trace = (nt + nu + nn) * (mc + 1) + 8;
  double *trace = (double *) R_alloc((size_t) max_trace * TROP_TRACE_COLS, sizeof(double));
  double best[3] = {NAN, NAN, NAN}, score = NAN, t0 = trop_wtime();
  int n_evals = 0, fixed_point = 0;
  trop_qos_enter(&o);
  int rc = trop_global_search(&pc, Rf_asInteger(k), sets_by_row(sets), INTEGER(sd)[0], INTEGER(sd)[1],
                              REAL(g_time), nt, REAL(g_unit), nu, REAL(g_nn), nn, REAL(init), mc, &o,
                              r_interrupt, best, &score, &n_evals, trace, max_trace, &fixed_point);
  trop_qos_leave(&o);
  double el = trop_wtime() - t0;
  fail_rc(rc);
  const char *nm[] = {"lambda", "score", "n_evals", "trace", "fixed_point", "kernel_seconds"};
  SEXP out = PROTECT(named_list(6, nm));
  SET_VECTOR_ELT(out, 0, lambda3(best));
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal(score));
  SET_VECTOR_ELT(out, 2, Rf_ScalarInteger(n_evals));
  SET_VECTOR_ELT(out, 3, trace_matrix(trace, n_evals, max_trace));
  SET_VECTOR_ELT(out, 4, Rf_ScalarLogical(fixed_point));
  SET_VECTOR_ELT(out, 5, Rf_ScalarReal(el));
  UNPROTECT(1);
  return out;
}

SEXP C_bootstrap(SEXP Y, SEXP W, SEXP obs, SEXP X, SEXP resid, SEXP method, SEXP k, SEXP lambda,
                 SEXP rows, SEXP control, SEXP eligible, SEXP gid, SEXP n_groups, SEXP uweights,
                 SEXP per_unit, SEXP original) {
  trop_panel p = read_panel(Y, W, obs, X);
  p.resid = Rf_asLogical(resid) == 1;
  trop_opts o = read_opts(control);
  double lt, lu, ln;
  read_lambda(lambda, &lt, &lu, &ln);
  if (!Rf_isMatrix(rows) || TYPEOF(rows) != INTSXP) Rf_error("`rows` must be an integer matrix.");
  SEXP rd = Rf_getAttrib(rows, R_DimSymbol);
  int B = INTEGER(rd)[0];
  if (INTEGER(rd)[1] != p.N) Rf_error("`rows` must have N columns.");
  /* rows is an R matrix, B x N and column-major. The core uses row-major order. */
  int *rm = (int *) R_alloc((size_t) B * (size_t) p.N + 1, sizeof(int));
  const int *ri = INTEGER(rows);
  for (int b = 0; b < B; b++)
    for (int i = 0; i < p.N; i++) {
      int v = ri[b + (R_xlen_t) B * i];
      if (v < 0 || v >= p.N) Rf_error("`rows` contains a unit index that is out of range.");
      rm[(size_t) b * (size_t) p.N + (size_t) i] = v;
    }
  /* gid is NULL or an integer array of N x T x layers group numbers, with -1
   * for no group. The result has a B x n_groups matrix of group means. */
  int G = 0, L = 0;
  const int *gp = NULL;
  if (!Rf_isNull(gid)) {
    R_xlen_t NT = (R_xlen_t) p.N * (R_xlen_t) p.T;
    if (TYPEOF(gid) != INTSXP || XLENGTH(gid) % NT != 0) Rf_error("`gid` must have N x T x layers integers.");
    G = Rf_asInteger(n_groups);
    if (G < 1) Rf_error("`n_groups` must be positive.");
    L = (int) (XLENGTH(gid) / NT);
    gp = INTEGER(gid);
  }
  const double *uw = NULL;
  if (!Rf_isNull(uweights)) {
    if (TYPEOF(uweights) != REALSXP || XLENGTH(uweights) != p.N)
      Rf_error("`uweights` must be a double vector with one value for each unit.");
    uw = REAL(uweights);
    for (int i = 0; i < p.N; i++)
      if (!(uw[i] >= 0) || !isfinite(uw[i])) Rf_error("`uweights` must be finite and 0 or more.");
  }
  int pu = Rf_asLogical(per_unit) == 1;
  const int *elig = NULL;
  if (!Rf_isNull(eligible)) {
    if (TYPEOF(eligible) != INTSXP || XLENGTH(eligible) != (R_xlen_t) p.N * (R_xlen_t) p.T)
      Rf_error("`eligible` must be an integer matrix with N x T values.");
    elig = INTEGER(eligible);
  }
  if (!Rf_isNull(original)) check_matrix(original, REALSXP, p.N, p.T, "original");
  SEXP observed = PROTECT(!Rf_isNull(original) && G > 0 ?
                          Rf_allocMatrix(REALSXP, B, G) :
                          Rf_allocVector(REALSXP, Rf_isNull(original) ? 0 : B));
  SEXP draws = PROTECT(Rf_allocVector(REALSXP, B));
  SEXP diag = PROTECT(Rf_allocMatrix(INTSXP, B, 5));
  SEXP gdraws = PROTECT(Rf_allocMatrix(REALSXP, G > 0 ? B : 0, G));
  double t0 = trop_wtime();
  trop_qos_enter(&o);
  int rc = trop_bootstrap(&p, Rf_asInteger(method), Rf_asInteger(k), lt, lu, ln, rm, B, &o,
                          r_interrupt, REAL(draws), INTEGER(diag), elig, gp, L, G, uw, pu,
                          G > 0 ? REAL(gdraws) : NULL,
                          Rf_isNull(original) ? NULL : REAL(original), REAL(observed));
  trop_qos_leave(&o);
  double el = trop_wtime() - t0;
  if (rc != TROP_OK) { UNPROTECT(4); fail_rc(rc); }
  const char *nm[] = {"draws", "diagnostics", "kernel_seconds", "group_draws", "observed"};
  SEXP out = PROTECT(named_list(5, nm));
  SET_VECTOR_ELT(out, 0, draws);
  SET_VECTOR_ELT(out, 1, diag);
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal(el));
  SET_VECTOR_ELT(out, 3, gdraws);
  SET_VECTOR_ELT(out, 4, observed);
  UNPROTECT(5);
  return out;
}

/* ---- fingerprint ---------------------------------------------------------- */

/* 64-bit FNV-1a hash of the bytes of an R object. The hash uses the type, the
 * length, the dimensions, and the values. It is for the checkpoint files of
 * trop_effects(), not for security. */
static uint64_t fnv(uint64_t h, const void *data, size_t n) {
  const unsigned char *b = (const unsigned char *) data;
  for (size_t i = 0; i < n; i++) {
    h ^= (uint64_t) b[i];
    h *= 1099511628211ULL;
  }
  return h;
}

static uint64_t fp_sexp(uint64_t h, SEXP x) {
  int type = TYPEOF(x);
  long long n = Rf_isNull(x) ? 0 : (long long) XLENGTH(x);
  h = fnv(h, &type, sizeof(type));
  h = fnv(h, &n, sizeof(n));
  switch (type) {
  case NILSXP:
    break;
  case REALSXP:
    h = fnv(h, REAL(x), (size_t) n * sizeof(double));
    break;
  case INTSXP:
    h = fnv(h, INTEGER(x), (size_t) n * sizeof(int));
    break;
  case LGLSXP:
    h = fnv(h, LOGICAL(x), (size_t) n * sizeof(int));
    break;
  case STRSXP:
    for (R_xlen_t i = 0; i < (R_xlen_t) n; i++) {
      SEXP e = STRING_ELT(x, i);
      int na = (e == NA_STRING);
      h = fnv(h, &na, sizeof(na));
      if (!na) {
        const char *c = CHAR(e);
        size_t len = strlen(c);
        h = fnv(h, &len, sizeof(len));
        h = fnv(h, c, len);
      }
    }
    break;
  case VECSXP:
    for (R_xlen_t i = 0; i < (R_xlen_t) n; i++) h = fp_sexp(h, VECTOR_ELT(x, i));
    break;
  default:
    Rf_error("The fingerprint is only for NULL, numeric, logical, character, and list values.");
  }
  SEXP dim = Rf_getAttrib(x, R_DimSymbol);
  if (!Rf_isNull(dim)) h = fp_sexp(h, dim);
  return h;
}

SEXP C_fingerprint(SEXP x) {
  uint64_t h = fp_sexp(1469598103934665603ULL, x);
  char buf[17];
  snprintf(buf, sizeof(buf), "%08x%08x", (unsigned int) (h >> 32), (unsigned int) (h & 0xffffffffULL));
  return Rf_mkString(buf);
}

SEXP C_openmp_threads(void) {
#ifdef _OPENMP
  return Rf_ScalarLogical(1);
#else
  return Rf_ScalarLogical(0);
#endif
}

static const R_CallMethodDef call_methods[] = {
  {"C_fit_weighted", (DL_FUNC) &C_fit_weighted, 4},
  {"C_local_estimate", (DL_FUNC) &C_local_estimate, 6},
  {"C_residualize", (DL_FUNC) &C_residualize, 5},
  {"C_local_loocv", (DL_FUNC) &C_local_loocv, 7},
  {"C_local_search", (DL_FUNC) &C_local_search, 10},
  {"C_global_estimate", (DL_FUNC) &C_global_estimate, 8},
  {"C_global_placebo", (DL_FUNC) &C_global_placebo, 8},
  {"C_global_search", (DL_FUNC) &C_global_search, 12},
  {"C_bootstrap", (DL_FUNC) &C_bootstrap, 16},
  {"C_fingerprint", (DL_FUNC) &C_fingerprint, 1},
  {"C_openmp_threads", (DL_FUNC) &C_openmp_threads, 0},
  {NULL, NULL, 0}
};

void R_init_fasttrop(DllInfo *dll) {
  R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
