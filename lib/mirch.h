#ifndef MIRCH_H
#define MIRCH_H
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif
#ifdef _WIN32
#ifdef MIRCH_BUILD_DLL
#define MIRCH_API __declspec(dllexport)
#else
#define MIRCH_API __declspec(dllimport)
#endif
#else
#define MIRCH_API __attribute__((visibility("default")))
#endif
#define MIRCH_ABI_VERSION 1

typedef struct mirch_session mirch_session;
MIRCH_API int mirch_abi_version(void);

/* All names are NUL-terminated. The input is frozen at open. Supply explicit
 * trusted OSDI library paths. A zero count permits a null pointer. Parameters
 * and observations keep the order given here. Measurements must be declared.
 * Pass NULL for experiment on a single-experiment or SPICE deck. Checked .mi
 * parameters use the deck's SI dimensions. Native parameters use deck units. */
MIRCH_API mirch_session *mirch_open(const char *deck, const char *experiment,
    size_t n, const char *const *parameters, size_t m, const char *const *outputs,
    size_t module_count, const char *const *modules);
MIRCH_API void mirch_close(mirch_session *session);

/* n, m and nj are buffer lengths in doubles. With nj=m*n return a Jacobian
 * J[i*n+j] = d(y[i])/d(x[j]). Pass 0,NULL for a forward evaluation. Supply
 * disjoint writable arrays. On error both buffers are untouched. */
MIRCH_API int mirch_eval(mirch_session *session, size_t n, const double *x,
    size_t m, double *y, size_t nj, double *jacobian);

/* Valid after successful evaluation until the next call on this handle.
 * A bare SPICE .param has unit "native" (untyped). */
MIRCH_API const char *mirch_output_unit(const mirch_session *session, size_t i);
MIRCH_API const char *mirch_parameter_unit(const mirch_session *session, size_t j);
MIRCH_API const char *mirch_derivative_scope(const mirch_session *session);

/* Return a separately owned matrix of physical transient samples. Each
 * row is time in seconds, then count primitive signals in caller order.
 * Pass NULL or a pair [start, stop] in seconds for the inclusive window.
 * A failed solve or exceeded row limit yields NULL and no partial trace.
 * A missed crossing leaves a valid trace. Check each scalar status.
 * The pointer from mirch_wave_data remains valid after session close,
 * until the caller invokes mirch_wave_free once on the parent wave. */
typedef struct mirch_wave mirch_wave;
MIRCH_API mirch_wave *mirch_trace(mirch_session *session, size_t n, const double *x,
    size_t count, const char *const *probes, const double *window, size_t max_rows);
/* Sample a continuous extracted RC trajectory at exactly points >= 2
 * evenly spaced times including the window endpoints. Same ownership
 * as mirch_trace. An unsupported circuit or measurement returns NULL. */
MIRCH_API mirch_wave *mirch_trace_grid(mirch_session *session, size_t n, const double *x,
    size_t count, const char *const *probes, const double *window, size_t points);
MIRCH_API size_t mirch_wave_rows(const mirch_wave *wave);
MIRCH_API const double *mirch_wave_data(const mirch_wave *wave);
MIRCH_API const char *mirch_wave_unit(const mirch_wave *wave, size_t i);
MIRCH_API const char *mirch_wave_status(const mirch_wave *wave, size_t i);
MIRCH_API const char *mirch_wave_method(const mirch_wave *wave);
MIRCH_API void mirch_wave_free(mirch_wave *wave);

/* NULL from mirch_open or mirch_trace or nonzero from mirch_eval sets an error on this
 * thread until its next open, evaluation or trace. Serialize use and disposal of
 * each handle. Different handles can be called from different threads. */
MIRCH_API const char *mirch_error_code(void);
MIRCH_API const char *mirch_error_message(void);
#undef MIRCH_API
#ifdef __cplusplus
}
#endif
#endif
