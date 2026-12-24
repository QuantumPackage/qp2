/* qp_json_shim.c -- JSON result logging for Quantum Package (qp3).
 *
 * Owns the yyjson document, the path language, the document envelope,
 * the throttle and the writer thread.  Fortran never sees JSON state:
 * it passes a value and an absolute path, and the two entry points of
 * src/json/json.irp.f choose the file and the run kind.
 *
 * The file is rewritten whole, atomically (temp file + fsync + rename),
 * at most once per QP_JSON_MIN_INTERVAL seconds (default 1.0) and once
 * more at exit.  No signal handler is installed, so validity on disk
 * never depends on the process reaching an orderly exit.
 *
 * The complete public API is the block of prototypes below; it is
 * mirrored one-to-one by the bind(C) interfaces of src/json/qp_json.f90.
 * Not named qp_json.c on purpose: object names come from the file stem
 * and qp_json.f90 already produces qp_json.o.
 */

#define _POSIX_C_SOURCE 200809L

#include <errno.h>
#include <limits.h>
#include <pthread.h>
#ifdef QP_JSON_TEST_HOOKS
#include <signal.h>
#endif
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#include "yyjson.h"

/* ------------------------------------------------------------------ */
/* Public API                                                          */
/* ------------------------------------------------------------------ */

void qp_json_begin(const char *kind, const char *filename,
                   const char *ezfio_file, int master);
void qp_json_add_int(const char *path, long long v);
void qp_json_add_real(const char *path, double v);
void qp_json_add_bool(const char *path, int v);
void qp_json_add_str(const char *path, const char *v);
void qp_json_add_arr_int(const char *path, const long long *v, int n);
void qp_json_add_arr_real(const char *path, const double *v, int n);
int qp_json_txn_begin(void);
int qp_json_txn_commit(const char *base, long long iteration,
                       long long history_length, int complete);
int qp_json_txn_abort(void);
int qp_json_run_status(const char *status, const char *reason);
int qp_json_finalize(const char *status, const char *reason);

#ifdef QP_JSON_TEST_HOOKS
void qp_json_test_fail_init_put(const char *path);
void qp_json_test_fail_write(int enabled);
void qp_json_test_fail_rename(int enabled);
void qp_json_test_kill_before_rename(int enabled);
void qp_json_test_block_write(int enabled);
int qp_json_test_wait_write(void);
void qp_json_test_release_write(int fail);
int qp_json_test_exiting(void);
void qp_json_test_on_exit(void);
#endif

/* ------------------------------------------------------------------ */
/* State                                                               */
/* ------------------------------------------------------------------ */

#define QP_JSON_PATH_MAX 4096
#define QP_JSON_KEY_MAX  256
#define QP_JSON_TICK_NS  100000000LL      /* 100 ms */

#define QP_JSON_WRITE_FLAGS \
  (YYJSON_WRITE_PRETTY_TWO_SPACES | YYJSON_WRITE_NEWLINE_AT_END | \
   YYJSON_WRITE_INF_AND_NAN_AS_NULL)

enum {
  T_INT,
  T_REAL,
  T_BOOL,
  T_STR,
  T_ARR_INT,
  T_ARR_REAL,
  T_OBJ
};

/* Lock order, everywhere: io_mu then mu.  The document is only touched
 * under mu, the file only under io_mu, and mu is never held across a
 * read/write/fsync/rename. */
static pthread_mutex_t mu    = PTHREAD_MUTEX_INITIALIZER;
static pthread_mutex_t io_mu = PTHREAD_MUTEX_INITIALIZER;

static yyjson_mut_doc *doc;                  /* published document         */
static yyjson_mut_doc *staging;              /* outermost transaction copy */
static long long commit_seq;                 /* last published generation  */
static long long txn_seq;                    /* pending generation         */
static int txn_depth;                        /* zero outside a transaction */
static int txn_failed;                       /* doomed until outer abort  */
static int exiting;                          /* no new mutations at exit   */
static int init_failed;                      /* incomplete init is doomed  */
static char     out_path[QP_JSON_PATH_MAX];  /* empty until qp_json_begin  */
static char     run_kind[64];
static char     ezfio_file[QP_JSON_PATH_MAX];
static char     host[256];
static int      enabled = 1;                 /* 0 on non-master ranks      */
static int      dirty;                       /* document newer than file   */
static int      stop_thread;
static int      thread_started;
static int      atexit_done;
static double   min_interval = -1.0;         /* <0: not read from env yet  */
static double   t_last_write = -1e18;        /* CLOCK_MONOTONIC seconds    */
static struct timespec t_start;
static pthread_t writer_tid;

#ifdef QP_JSON_TEST_HOOKS
static int test_fail_write;
static int test_fail_rename;
static int test_kill_before_rename;
static int test_block_write;
static int test_write_entered;
static int test_fail_once;
static const char *test_fail_init_path;
static pthread_mutex_t test_hook_mu = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t test_hook_cv = PTHREAD_COND_INITIALIZER;
#endif

/* ------------------------------------------------------------------ */
/* Small helpers                                                       */
/* ------------------------------------------------------------------ */

static void warn_msg(const char *msg, const char *detail)
{
  if (detail != NULL && detail[0] != '\0')
    fprintf(stderr, "qp_json: %s (%s)\n", msg, detail);
  else
    fprintf(stderr, "qp_json: %s\n", msg);
}

static double now_monotonic(void)
{
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static double since_start(void)
{
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)(ts.tv_sec - t_start.tv_sec)
       + 1e-9 * (double)(ts.tv_nsec - t_start.tv_nsec);
}

static void utc_now(char *buf, size_t n)
{
  struct timespec ts;
  struct tm tm;
  time_t sec;

  clock_gettime(CLOCK_REALTIME, &ts);
  sec = ts.tv_sec;
  gmtime_r(&sec, &tm);
  strftime(buf, n, "%Y-%m-%dT%H:%M:%SZ", &tm);
}

/* Copies at most n-1 bytes and always terminates. */
static void copy_str(char *dst, size_t n, const char *src)
{
  if (n == 0) return;
  if (src == NULL) {
    dst[0] = '\0';
    return;
  }
  strncpy(dst, src, n - 1);
  dst[n - 1] = '\0';
}

#ifdef QP_JSON_TEST_HOOKS
void qp_json_test_fail_init_put(const char *path)
{
  pthread_mutex_lock(&test_hook_mu);
  test_fail_init_path = path;
  pthread_mutex_unlock(&test_hook_mu);
}

void qp_json_test_fail_write(int enabled)
{
  pthread_mutex_lock(&test_hook_mu);
  test_fail_write = enabled;
  pthread_mutex_unlock(&test_hook_mu);
}

void qp_json_test_fail_rename(int enabled)
{
  pthread_mutex_lock(&test_hook_mu);
  test_fail_rename = enabled;
  pthread_mutex_unlock(&test_hook_mu);
}

void qp_json_test_kill_before_rename(int enabled)
{
  pthread_mutex_lock(&test_hook_mu);
  test_kill_before_rename = enabled;
  pthread_mutex_unlock(&test_hook_mu);
}

void qp_json_test_block_write(int enabled)
{
  pthread_mutex_lock(&test_hook_mu);
  test_block_write = enabled;
  test_write_entered = 0;
  pthread_mutex_unlock(&test_hook_mu);
}

int qp_json_test_wait_write(void)
{
  struct timespec deadline;
  int rc = 0;

  clock_gettime(CLOCK_REALTIME, &deadline);
  deadline.tv_sec += 5;
  pthread_mutex_lock(&test_hook_mu);
  while (!test_write_entered) {
    rc = pthread_cond_timedwait(&test_hook_cv, &test_hook_mu, &deadline);
    if (rc != 0) break;
  }
  pthread_mutex_unlock(&test_hook_mu);
  return test_write_entered ? 0 : -1;
}

void qp_json_test_release_write(int fail)
{
  pthread_mutex_lock(&test_hook_mu);
  if (fail) test_fail_once = 1;
  test_block_write = 0;
  pthread_cond_broadcast(&test_hook_cv);
  pthread_mutex_unlock(&test_hook_mu);
}

int qp_json_test_exiting(void)
{
  int value;

  pthread_mutex_lock(&mu);
  value = exiting;
  pthread_mutex_unlock(&mu);
  return value;
}
#endif

/* Return one for paths reserved for the run/status/transaction APIs. */
static int path_component_equal(const char *start, size_t len,
                                const char *component)
{
  return strlen(component) == len
      && memcmp(start, component, len) == 0;
}

static int reserved_run_field(const char *key, size_t len)
{
  return path_component_equal(key, len, "status")
      || path_component_equal(key, len, "stop_reason")
      || path_component_equal(key, len, "commit_seq")
      || path_component_equal(key, len, "kind")
      || path_component_equal(key, len, "timestamp")
      || path_component_equal(key, len, "elapsed");
}

static int reserved_path(const char *path)
{
  const char *p = path;
  size_t index = 0;
  int run_root = 0;

  while (*p != '\0') {
    const char *q;
    size_t len;

    while (*p == '/') p++;
    if (*p == '\0') break;
    q = strchr(p, '/');
    len = q == NULL ? strlen(p) : (size_t)(q - p);
    if (index == 0 && path_component_equal(p, len, "run")) {
      run_root = 1;
    } else if (run_root && index == 1 && reserved_run_field(p, len)) {
      return 1;
    }
    /* A commit object and everything below it belong to the transaction
     * API, at the root and in every nested results block. */
    if (path_component_equal(p, len, "commit")) return 1;
    index++;
    if (q == NULL) break;
    p = q + 1;
  }
  return 0;
}

/* Return one when an object contains a reserved field or commit subtree.
 * `run_object` is true only for the root run object, where run fields
 * are reserved directly; nested objects use the commit rule alone. */
static int object_has_reserved_metadata(yyjson_mut_val *obj, int run_object)
{
  yyjson_mut_obj_iter iter;
  yyjson_mut_val *key;

  if (!yyjson_mut_is_obj(obj)) return 0;
  iter = yyjson_mut_obj_iter_with(obj);
  while ((key = yyjson_mut_obj_iter_next(&iter)) != NULL) {
    const char *name = yyjson_mut_get_str(key);
    yyjson_mut_val *value = yyjson_mut_obj_iter_get_val(key);

    if (name != NULL) {
      if (strcmp(name, "commit") == 0) return 1;
      if (run_object && reserved_run_field(name, strlen(name))) return 1;
    }
    if (object_has_reserved_metadata(value, 0)) return 1;
  }
  return 0;
}

/* A scalar put at an ancestor path replaces the whole existing object.
 * Reject that operation when it would erase reserved descendants. */
static int reserved_ancestor_write(yyjson_mut_doc *target, const char *path)
{
  yyjson_mut_val *root = yyjson_mut_doc_get_root(target);
  yyjson_mut_val *obj = root;
  const char *p = path;

  if (obj == NULL || !yyjson_mut_is_obj(obj)) return 0;
  for (;;) {
    const char *q;
    size_t len;
    yyjson_mut_val *child;

    while (*p == '/') p++;
    if (*p == '\0') return 0;
    q = strchr(p, '/');
    len = q == NULL ? strlen(p) : (size_t)(q - p);
    child = yyjson_mut_obj_getn(obj, p, len);
    if (q == NULL) {
      int run_object = obj == root && path_component_equal(p, len, "run");
      return child != NULL && object_has_reserved_metadata(child, run_object);
    }
    if (child == NULL || !yyjson_mut_is_obj(child)) return 0;
    obj = child;
    p = q + 1;
  }
}

/* Commit metadata is written by the transaction API, but its base must not
 * name the run tree or an already reserved commit subtree. */
static int valid_commit_base(const char *base)
{
  const char *root = (base == NULL || base[0] == '\0') ? "" : base;
  const char *p = root;
  size_t index = 0;

  if (strcmp(root, "/") == 0) root = p = "";
  if ((root[0] != '\0' && root[0] != '/') || strchr(root, ' ') != NULL
      || strlen(root) > QP_JSON_PATH_MAX - 16 || reserved_path(root))
    return 0;
  while (*p != '\0') {
    const char *q;
    size_t len;

    while (*p == '/') p++;
    if (*p == '\0') break;
    q = strchr(p, '/');
    len = q == NULL ? strlen(p) : (size_t)(q - p);
    if (len == 0 || len >= QP_JSON_KEY_MAX) return 0;
    if (index == 0 && path_component_equal(p, len, "run")) return 0;
    index++;
    if (q == NULL) break;
    p = q + 1;
  }
  return 1;
}

/* ------------------------------------------------------------------ */
/* Document building.  All of this runs with mu held.                  */
/* ------------------------------------------------------------------ */

static yyjson_mut_doc *ensure_doc(void)
{
  yyjson_mut_val *root;

  if (doc == NULL) {
    doc = yyjson_mut_doc_new(NULL);
    if (doc == NULL) return NULL;
    root = yyjson_mut_obj(doc);
    if (root == NULL) {
      yyjson_mut_doc_free(doc);
      doc = NULL;
      return NULL;
    }
    yyjson_mut_doc_set_root(doc, root);
  }
  return doc;
}

static yyjson_mut_val *make_value(yyjson_mut_doc *target, int type,
                                  long long iv, double dv, const char *sv,
                                  const void *data, int n)
{
  yyjson_mut_val *arr;
  const long long *ai;
  const double *ad;
  int i;

  switch (type) {
  case T_INT:
    return yyjson_mut_int(target, (int64_t)iv);
  case T_REAL:
    return yyjson_mut_real(target, dv);
  case T_BOOL:
    return yyjson_mut_bool(target, iv != 0);
  case T_STR:
    return yyjson_mut_strcpy(target, sv == NULL ? "" : sv);
  case T_ARR_INT:
    if (n < 0 || (n > 0 && data == NULL)) return NULL;
    arr = yyjson_mut_arr(target);
    if (arr == NULL) return NULL;
    ai = (const long long *)data;
    for (i = 0; i < n; i++) {
      if (!yyjson_mut_arr_add_int(target, arr, (int64_t)ai[i]))
        return NULL;
    }
    return arr;
  case T_ARR_REAL:
    if (n < 0 || (n > 0 && data == NULL)) return NULL;
    arr = yyjson_mut_arr(target);
    if (arr == NULL) return NULL;
    ad = (const double *)data;
    for (i = 0; i < n; i++) {
      if (!yyjson_mut_arr_add_real(target, arr, ad[i])) return NULL;
    }
    return arr;
  case T_OBJ:
    return yyjson_mut_obj(target);
  default:
    return NULL;
  }
}

/* Inserts one value at an absolute path.  mu held, target created.
 * Returns 0 on success, -1 on a violation or allocation failure. */
static int put_locked_in(yyjson_mut_doc *target, const char *path, int type,
                         long long iv, double dv, const char *sv,
                         const void *data, int n)
{
  yyjson_mut_val *obj, *child, *val, *key_val;
  const char *p, *q;
  char key[QP_JSON_KEY_MAX];
  size_t len;

  obj = yyjson_mut_doc_get_root(target);
  if (obj == NULL || !yyjson_mut_is_obj(obj)) return -1;

  p = path;
  for (;;) {
    while (*p == '/') p++;
    if (*p == '\0') {
      warn_msg("ignoring a path without a final key", path);
      return -1;
    }
    q = strchr(p, '/');
    len = (q == NULL) ? strlen(p) : (size_t)(q - p);
    if (len == 0 || len >= sizeof key) {
      warn_msg("ignoring a path with an empty or oversized component", path);
      return -1;
    }
    memcpy(key, p, len);
    key[len] = '\0';

    if (q == NULL) {                    /* last component: the key */
      val = make_value(target, type, iv, dv, sv, data, n);
      key_val = yyjson_mut_strcpy(target, key);
      if (val == NULL || key_val == NULL) {
        warn_msg("could not allocate a JSON value", path);
        return -1;
      }
      /* put, not add: re-logging a path replaces its value.  The key
       * string is copied into the document by yyjson_mut_strcpy. */
      if (!yyjson_mut_obj_put(obj, key_val, val)) {
        warn_msg("could not insert a JSON value", path);
        return -1;
      }
      return 0;
    }

    child = yyjson_mut_obj_get(obj, key);
    if (child != NULL && !yyjson_mut_is_obj(child)) {
      warn_msg("replacing a non-object node by an object", path);
      child = NULL;
    }
    if (child == NULL) {
      child = yyjson_mut_obj(target);
      key_val = yyjson_mut_strcpy(target, key);
      if (child == NULL || key_val == NULL
          || !yyjson_mut_obj_put(obj, key_val, child)) {
        warn_msg("could not allocate an intermediate object", path);
        return -1;
      }
    }
    obj = child;
    p = q + 1;
  }
}

static int put_locked(const char *path, int type, long long iv, double dv,
                      const char *sv, const void *data, int n)
{
#ifdef QP_JSON_TEST_HOOKS
  int fail;

  pthread_mutex_lock(&test_hook_mu);
  fail = test_fail_init_path != NULL && path != NULL
      && strcmp(path, test_fail_init_path) == 0;
  if (fail) test_fail_init_path = NULL;
  pthread_mutex_unlock(&test_hook_mu);
  if (fail) return -1;
#endif
  return put_locked_in(doc, path, type, iv, dv, sv, data, n);
}

/* Adds an empty object under a root key when the key is absent. */
static int ensure_empty_obj(const char *key)
{
  yyjson_mut_val *root = yyjson_mut_doc_get_root(doc);
  yyjson_mut_val *child, *key_val;

  if (root == NULL || !yyjson_mut_is_obj(root)) return -1;
  if (yyjson_mut_obj_get(root, key) != NULL) return 0;
  child = yyjson_mut_obj(doc);
  key_val = yyjson_mut_strcpy(doc, key);
  if (child == NULL || key_val == NULL
      || !yyjson_mut_obj_put(root, key_val, child))
    return -1;
  return 0;
}

/* run.timestamp and run.elapsed advance once per actual write, never
 * per json_add.  mu held. */
static int stamp_run_in(yyjson_mut_doc *target)
{
  char ts[32];

  utc_now(ts, sizeof ts);
  if (put_locked_in(target, "/run/timestamp", T_STR, 0, 0.0, ts,
                    NULL, 0) != 0)
    return -1;
  if (put_locked_in(target, "/run/elapsed", T_REAL, 0, since_start(),
                    NULL, NULL, 0) != 0)
    return -1;
  return 0;
}

static int stamp_run(void)
{
  return stamp_run_in(doc);
}

/* ------------------------------------------------------------------ */
/* File writing.  Runs with io_mu held.                                */
/* ------------------------------------------------------------------ */

/* Returns 0 on success, an errno value otherwise. */
static int write_file(const char *text, size_t len)
{
  char tmp[QP_JSON_PATH_MAX + 64];
  FILE *f;
  int err = 0;

  if (snprintf(tmp, sizeof tmp, "%s.tmp.%ld", out_path, (long)getpid())
      >= (int)sizeof tmp)
    return ENAMETOOLONG;

  f = fopen(tmp, "wb");
  if (f == NULL) return errno;
#ifdef QP_JSON_TEST_HOOKS
  {
    int fail;

    pthread_mutex_lock(&test_hook_mu);
    if (test_block_write) {
      test_write_entered = 1;
      pthread_cond_broadcast(&test_hook_cv);
      while (test_block_write)
        (void)pthread_cond_wait(&test_hook_cv, &test_hook_mu);
    }
    fail = test_fail_write || test_fail_once;
    test_fail_once = 0;
    pthread_mutex_unlock(&test_hook_mu);
    if (fail) {
      (void)fclose(f);
      (void)unlink(tmp);
      return EIO;
    }
  }
#endif
  if (len > 0 && fwrite(text, 1, len, f) != len) err = errno ? errno : EIO;
  if (err == 0 && fflush(f) != 0) err = errno ? errno : EIO;
  if (err == 0 && fsync(fileno(f)) != 0) err = errno ? errno : EIO;
  if (fclose(f) != 0 && err == 0) err = errno ? errno : EIO;
  if (err != 0) {
    (void)unlink(tmp);
    return err;
  }
#ifdef QP_JSON_TEST_HOOKS
  {
    int kill_before_rename;
    int fail_rename;

    pthread_mutex_lock(&test_hook_mu);
    kill_before_rename = test_kill_before_rename;
    fail_rename = test_fail_rename;
    pthread_mutex_unlock(&test_hook_mu);
    if (kill_before_rename) {
      (void)kill(getpid(), SIGKILL);
      _exit(2);
    }
    if (fail_rename) {
      (void)unlink(tmp);
      return EIO;
    }
  }
#endif
  if (rename(tmp, out_path) != 0) {
    err = errno;
    (void)unlink(tmp);
    return err;
  }
  return 0;
}

/* Writes an already serialised document.  io_mu is held, but mu is not
 * held across file I/O.  Takes ownership of text. */
static int write_text(char *text, size_t len)
{
  int err = write_file(text, len);

  free(text);
  pthread_mutex_lock(&mu);
  t_last_write = now_monotonic();
  if (err != 0) dirty = 1;
  pthread_mutex_unlock(&mu);

  if (err != 0)
    warn_msg("could not write the JSON file; previous version intact",
             strerror(err));
  return (err == 0) ? 0 : -1;
}

/* Snapshot writer.  io_mu is held; mu is only held for the snapshot. */
static int write_snapshot(int force)
{
  char *text;
  size_t len = 0;

  pthread_mutex_lock(&mu);
  if (enabled == 0 || init_failed || doc == NULL || out_path[0] == '\0') {
    pthread_mutex_unlock(&mu);
    return 0;
  }
  if (!dirty && !force) {
    pthread_mutex_unlock(&mu);
    return 0;
  }
  if (!force && now_monotonic() - t_last_write < min_interval) {
    pthread_mutex_unlock(&mu);
    return 0;
  }
  /* Clear before the snapshot: a mutation that arrives while the file
   * is being written re-dirties the document and is picked up next tick. */
  dirty = 0;
  if (stamp_run() != 0) {
    dirty = 1;
    pthread_mutex_unlock(&mu);
    warn_msg("could not stamp the JSON document", NULL);
    return -1;
  }
  text = yyjson_mut_write(doc, QP_JSON_WRITE_FLAGS, &len);
  pthread_mutex_unlock(&mu);

  if (text == NULL) {
    pthread_mutex_lock(&mu);
    dirty = 1;
    pthread_mutex_unlock(&mu);
    warn_msg("could not serialise the document", NULL);
    return -1;
  }
  return write_text(text, len);
}

/* The public writer entry point.  Lock order is io_mu then mu. */
static int do_write(int force)
{
  int rc;

  pthread_mutex_lock(&io_mu);
  rc = write_snapshot(force);
  pthread_mutex_unlock(&io_mu);
  return rc;
}

/* ------------------------------------------------------------------ */
/* Mutation entry point                                                */
/* ------------------------------------------------------------------ */

static void put_item(const char *path, int type, long long iv, double dv,
                     const char *sv, const void *data, int n)
{
  yyjson_mut_doc *target = NULL;
  yyjson_mut_doc *copy = NULL;
  yyjson_mut_doc *old;
  size_t plen;
  int staged = 0;
  int write_now = 0;
  int failed = 0;

  if (enabled == 0) return;             /* non-master rank: no work */

  /* io_mu serializes mutations with commits and file writes.  The copy
   * makes even a legacy allocation failure leave the old document intact. */
  pthread_mutex_lock(&io_mu);
  pthread_mutex_lock(&mu);
  if (enabled == 0 || exiting || init_failed) goto out;
  staged = txn_depth > 0 || staging != NULL;
  if (path == NULL) {
    warn_msg("ignoring a null path", NULL);
    failed = 1;
    goto out;
  }
  plen = strlen(path);
  if (plen == 0 || path[0] != '/' || plen >= QP_JSON_PATH_MAX) {
    warn_msg("ignoring a path that is not absolute or is too long", path);
    failed = 1;
    goto out;
  }
  if (strchr(path, ' ') != NULL) {
    warn_msg("ignoring a path that contains a space", path);
    failed = 1;
    goto out;
  }
  if (reserved_path(path)) {
    warn_msg("ignoring a reserved JSON path", path);
    if (staged) txn_failed = 1;
    goto out;
  }
  if (staged) {
    if (txn_depth <= 0 || staging == NULL || txn_failed) {
      warn_msg("ignoring an add in a doomed JSON transaction", path);
      txn_failed = 1;
      goto out;
    }
    target = staging;
  } else {
    if (ensure_doc() == NULL) {
      warn_msg("out of memory", NULL);
      goto out;
    }
    target = doc;
  }
  if (target == NULL) {
    failed = 1;
    goto out;
  }
  if (reserved_ancestor_write(target, path)) {
    warn_msg("ignoring a reserved JSON path", path);
    if (staged) txn_failed = 1;
    goto out;
  }
  copy = yyjson_mut_doc_mut_copy(target, NULL);
  if (copy == NULL
      || put_locked_in(copy, path, type, iv, dv, sv, data, n) != 0) {
    failed = 1;
    goto out;
  }
  old = target;
  if (staged) staging = copy;
  else doc = copy;
  copy = NULL;                          /* ownership moved to the document */
  yyjson_mut_doc_free(old);
  if (!staged) {
    dirty = 1;
    write_now = min_interval == 0.0;
  }
  goto out;

out:
  if (failed && staged) txn_failed = 1;
  if (copy != NULL) yyjson_mut_doc_free(copy);
  pthread_mutex_unlock(&mu);
  /* A staged update must not trigger the legacy synchronous writer. */
  if (write_now) (void)write_snapshot(0);
  pthread_mutex_unlock(&io_mu);
}

/* Discard only unpublished work.  The published document and its dirty
 * flag are deliberately untouched.  mu held. */
static void discard_staging_locked(void)
{
  if (staging != NULL) yyjson_mut_doc_free(staging);
  staging = NULL;
  txn_depth = 0;
  txn_failed = 0;
  txn_seq = 0;
}

/* An incomplete initialization must not become a legacy publication later. */
static void abort_init_locked(void)
{
  init_failed = 1;
  dirty = 0;
  out_path[0] = '\0';
  discard_staging_locked();
}

/* A non-master rank may have released a document which a later master call
 * reuses in the same process.  Reset all per-run state, but leave the writer
 * thread alive: qp_json_begin reuses it instead of starting a second one. */
static void reset_run_locked(void)
{
  discard_staging_locked();
  if (doc != NULL) {
    yyjson_mut_doc_free(doc);
    doc = NULL;
  }
  commit_seq = 0;
  dirty = 0;
  init_failed = 0;
  out_path[0] = '\0';
  run_kind[0] = '\0';
  ezfio_file[0] = '\0';
  host[0] = '\0';
  t_start.tv_sec = 0;
  t_start.tv_nsec = 0;
  t_last_write = -1e18;
}

static int valid_run_status(const char *status)
{
  return status != NULL
    && (strcmp(status, "running") == 0
        || strcmp(status, "completed") == 0
        || strcmp(status, "stopped") == 0
        || strcmp(status, "failed") == 0);
}

static int valid_final_status(const char *status)
{
  return status != NULL
    && (strcmp(status, "completed") == 0
        || strcmp(status, "stopped") == 0
        || strcmp(status, "failed") == 0);
}

/* Return one when the current document already has a final status. */
static int final_status_in_doc(yyjson_mut_doc *target)
{
  yyjson_mut_val *root, *run, *status;
  const char *value;

  root = yyjson_mut_doc_get_root(target);
  if (root == NULL || !yyjson_mut_is_obj(root)) return 0;
  run = yyjson_mut_obj_get(root, "run");
  if (run == NULL || !yyjson_mut_is_obj(run)) return 0;
  status = yyjson_mut_obj_get(run, "status");
  if (status == NULL || !yyjson_mut_is_str(status)) return 0;
  value = yyjson_mut_get_str(status);
  return value != NULL
    && (strcmp(value, "completed") == 0
        || strcmp(value, "stopped") == 0
        || strcmp(value, "failed") == 0);
}

/* Return 0 after an update, 1 when a final status already wins, -1 on
 * allocation or path failure.  Build both fields in a deep copy so an
 * allocation failure cannot leave a partially updated document.  mu held. */
static int set_status_locked(yyjson_mut_doc **target_ptr, const char *status,
                             const char *reason)
{
  yyjson_mut_doc *target = *target_ptr;
  yyjson_mut_doc *copy;

  if (final_status_in_doc(target)) return 1;
  copy = yyjson_mut_doc_mut_copy(target, NULL);
  if (copy == NULL) return -1;
  if (put_locked_in(copy, "/run/status", T_STR, 0, 0.0, status,
                    NULL, 0) != 0
      || put_locked_in(copy, "/run/stop_reason", T_STR, 0, 0.0,
                       reason == NULL ? "" : reason, NULL, 0) != 0) {
    yyjson_mut_doc_free(copy);
    return -1;
  }
  yyjson_mut_doc_free(target);
  *target_ptr = copy;
  return 0;
}

/* ------------------------------------------------------------------ */
/* Initialisation, throttle, exit path                                 */
/* ------------------------------------------------------------------ */

/* Accepts only a plain non-negative decimal number; rejects nan, inf,
 * a negative value and trailing garbage without relying on isfinite(),
 * which fast-math folds away. */
static double parse_interval(const char *s)
{
  char *end = NULL;
  double v;

  if (s == NULL) return 1.0;
  while (*s == ' ' || *s == '\t') s++;
  if (!((*s >= '0' && *s <= '9') || *s == '.' || *s == '+')) return 1.0;
  v = strtod(s, &end);
  if (end == s || *end != '\0') return 1.0;
  if (!(v >= 0.0 && v <= 1.0e9)) return 1.0;
  return v;
}

static void *writer_main(void *arg)
{
  (void)arg;
  for (;;) {
    struct timespec tick;
    int stop;

    tick.tv_sec = 0;
    tick.tv_nsec = QP_JSON_TICK_NS;
    nanosleep(&tick, NULL);
    pthread_mutex_lock(&mu);
    stop = stop_thread;
    pthread_mutex_unlock(&mu);
    if (stop) return NULL;
    (void)do_write(0);
  }
}

static void on_exit(void)
{
  int had_txn;
  int skip_force;
  int join_writer;

  /* Stop admissions first.  A mutation which already owns io_mu finishes;
   * later mutations observe exiting and cannot fall back to legacy writes. */
  pthread_mutex_lock(&mu);
  exiting = 1;
  stop_thread = 1;
  join_writer = thread_started;
  pthread_mutex_unlock(&mu);
  if (join_writer) {
    pthread_join(writer_tid, NULL);     /* at most one 100 ms tick */
    pthread_mutex_lock(&mu);
    thread_started = 0;
    pthread_mutex_unlock(&mu);
  }

  /* Waiting for io_mu also waits for an already-running commit.  Only then
   * discard staging and inspect dirty: a writer may have failed after the
   * first inspection and have set dirty while we were joining it. */
  pthread_mutex_lock(&io_mu);
  pthread_mutex_lock(&mu);
  if (init_failed) {
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    return;
  }
  had_txn = txn_depth > 0 || staging != NULL;
  if (had_txn) discard_staging_locked();
  if (enabled == 0 || doc == NULL || out_path[0] == '\0') {
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    if (enabled != 0 && out_path[0] == '\0')
      fprintf(stderr, "qp_json: qp_json_begin was never called; "
                      "the collected values are discarded\n");
    return;
  }
  /* This decision is deliberately after pthread_join and under mu. */
  skip_force = had_txn && !dirty;
  pthread_mutex_unlock(&mu);
  if (!skip_force) (void)write_snapshot(1); /* force, ignore throttle */
  pthread_mutex_unlock(&io_mu);
}

#ifdef QP_JSON_TEST_HOOKS
void qp_json_test_on_exit(void)
{
  on_exit();
}
#endif

void qp_json_begin(const char *kind, const char *filename,
                   const char *ezfio_file_in, int master)
{
  char started[32];
  int have_path;

  if (master == 0) {
    pthread_mutex_lock(&io_mu);
    pthread_mutex_lock(&mu);
    enabled = 0;
    reset_run_locked();
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    return;
  }

  if (min_interval < 0.0)               /* read the environment once */
    min_interval = parse_interval(getenv("QP_JSON_MIN_INTERVAL"));

  pthread_mutex_lock(&io_mu);
  pthread_mutex_lock(&mu);
  if (exiting) {
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    return;
  }
  enabled = 1;
  /* A non-master call in the same process may have released the document. */
  if (doc == NULL && out_path[0] != '\0') out_path[0] = '\0';

  /* A repeated initialisation is a no-op.  In particular, it must not
   * reset the run status or the generation sequence. */
  if (out_path[0] != '\0') {
    if (filename != NULL && strcmp(out_path, filename) == 0) {
      pthread_mutex_unlock(&mu);
      pthread_mutex_unlock(&io_mu);
      return;
    }
    warn_msg("qp_json_begin called twice with different files; "
             "keeping the first one", out_path);
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    return;
  }

  if (ensure_doc() == NULL) {
    abort_init_locked();
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    warn_msg("out of memory", NULL);
    return;
  }

  if (t_start.tv_sec == 0 && t_start.tv_nsec == 0)
    clock_gettime(CLOCK_MONOTONIC, &t_start);
  if (host[0] == '\0') {
    if (gethostname(host, sizeof host - 1) != 0) host[0] = '\0';
    host[sizeof host - 1] = '\0';
  }
  if (ezfio_file[0] == '\0')
    copy_str(ezfio_file, sizeof ezfio_file, ezfio_file_in);
  copy_str(run_kind, sizeof run_kind, kind);
  utc_now(started, sizeof started);

  if (put_locked("/schema", T_STR, 0, 0.0, "qp3/1", NULL, 0) != 0
      || put_locked("/creator/name", T_STR, 0, 0.0, "Quantum Package",
                    NULL, 0) != 0
      || put_locked("/creator/version", T_STR, 0, 0.0, "unknown",
                    NULL, 0) != 0
      || put_locked("/provenance/ezfio_file", T_STR, 0, 0.0, ezfio_file,
                    NULL, 0) != 0
      || put_locked("/provenance/host", T_STR, 0, 0.0, host, NULL, 0) != 0
      || put_locked("/provenance/pid", T_INT, (long long)getpid(), 0.0,
                    NULL, NULL, 0) != 0
      || put_locked("/provenance/started", T_STR, 0, 0.0, started,
                    NULL, 0) != 0
      || put_locked("/units/energy", T_STR, 0, 0.0, "hartree", NULL, 0) != 0
      || put_locked("/units/length", T_STR, 0, 0.0, "bohr", NULL, 0) != 0
      || put_locked("/units/time", T_STR, 0, 0.0, "second", NULL, 0) != 0
      || put_locked("/units/memory", T_STR, 0, 0.0, "gibibyte", NULL, 0) != 0
      || put_locked("/units/epoch", T_STR, 0, 0.0, "unix second (UTC)",
                    NULL, 0) != 0
      || ensure_empty_obj("input") != 0
      || ensure_empty_obj("results") != 0
      || put_locked("/run/kind", T_STR, 0, 0.0, run_kind, NULL, 0) != 0
      || put_locked("/run/status", T_STR, 0, 0.0, "running", NULL, 0) != 0
      || put_locked("/run/stop_reason", T_STR, 0, 0.0, "", NULL, 0) != 0
      || put_locked("/run/commit_seq", T_INT, 0, 0.0, NULL, NULL, 0) != 0) {
    abort_init_locked();
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    warn_msg("could not initialise the JSON document", NULL);
    return;
  }
  /* A retry stays doomed until the complete envelope has been built. */
  init_failed = 0;

  if (filename == NULL || filename[0] == '\0')
    warn_msg("qp_json_begin called without a file name", NULL);
  else
    copy_str(out_path, sizeof out_path, filename);
  have_path = out_path[0] != '\0';
  pthread_mutex_unlock(&mu);

  if (!have_path) {
    pthread_mutex_unlock(&io_mu);
    return;
  }

  if (!atexit_done) {
    (void)atexit(on_exit);
    atexit_done = 1;
  }
  {
    int writer_error = 0;

    /* Create and mark the thread while holding mu.  on_exit either sees the
     * exiting flag before creation, or joins the newly marked thread. */
    pthread_mutex_lock(&mu);
    if (exiting) {
      pthread_mutex_unlock(&mu);
      pthread_mutex_unlock(&io_mu);
      return;
    }
    if (min_interval > 0.0 && !thread_started) {
      if (pthread_create(&writer_tid, NULL, writer_main, NULL) == 0) {
        thread_started = 1;
      } else {
        min_interval = 0.0;
        writer_error = 1;
      }
    }
    pthread_mutex_unlock(&mu);
    if (writer_error)
      warn_msg("could not start the writer thread; writing synchronously",
               NULL);
  }
  /* The file exists, and is valid, from the first millisecond.  io_mu is
   * still held, so use the snapshot entry point directly. */
  (void)write_snapshot(1);
  pthread_mutex_unlock(&io_mu);
}

/* ------------------------------------------------------------------ */
/* Public setters                                                      */
/* ------------------------------------------------------------------ */

void qp_json_add_int(const char *path, long long v)
{
  put_item(path, T_INT, v, 0.0, NULL, NULL, 0);
}

void qp_json_add_real(const char *path, double v)
{
  put_item(path, T_REAL, 0, v, NULL, NULL, 0);
}

void qp_json_add_bool(const char *path, int v)
{
  put_item(path, T_BOOL, v, 0.0, NULL, NULL, 0);
}

void qp_json_add_str(const char *path, const char *v)
{
  put_item(path, T_STR, 0, 0.0, v, NULL, 0);
}

void qp_json_add_arr_int(const char *path, const long long *v, int n)
{
  put_item(path, T_ARR_INT, 0, 0.0, NULL, v, n < 0 ? 0 : n);
}

void qp_json_add_arr_real(const char *path, const double *v, int n)
{
  put_item(path, T_ARR_REAL, 0, 0.0, NULL, v, n < 0 ? 0 : n);
}

/* ------------------------------------------------------------------ */
/* Transactions and run status                                         */
/* ------------------------------------------------------------------ */

/* Write <base>/commit in target.  All scopes of one outer transaction
 * use txn_seq, so nested commits describe the same future generation. */
static int put_commit_metadata(yyjson_mut_doc *target, const char *base,
                               long long seq, long long iteration,
                               long long history_length, int complete)
{
  const char *root = (base == NULL || base[0] == '\0') ? "" : base;
  char path[QP_JSON_PATH_MAX];

  if (!valid_commit_base(base)) return -1;
  if (strcmp(root, "/") == 0) root = "";

  if (snprintf(path, sizeof path, "%s/commit", root)
      >= (int)sizeof path)
    return -1;
  if (put_locked_in(target, path, T_OBJ, 0, 0.0, NULL, NULL, 0) != 0)
    return -1;

  if (snprintf(path, sizeof path, "%s/commit/seq", root)
      >= (int)sizeof path)
    return -1;
  if (put_locked_in(target, path, T_INT, seq, 0.0, NULL, NULL, 0) != 0)
    return -1;

  if (iteration >= 0) {
    if (snprintf(path, sizeof path, "%s/commit/iteration", root)
        >= (int)sizeof path)
      return -1;
    if (put_locked_in(target, path, T_INT, iteration, 0.0,
                      NULL, NULL, 0) != 0)
      return -1;
  }

  if (history_length >= 0) {
    if (snprintf(path, sizeof path, "%s/commit/history_length", root)
        >= (int)sizeof path)
      return -1;
    if (put_locked_in(target, path, T_INT, history_length, 0.0,
                      NULL, NULL, 0) != 0)
      return -1;
  }

  if (snprintf(path, sizeof path, "%s/commit/complete", root)
      >= (int)sizeof path)
    return -1;
  if (put_locked_in(target, path, T_BOOL, complete != 0, 0.0,
                    NULL, NULL, 0) != 0)
    return -1;
  return 0;
}

int qp_json_txn_begin(void)
{
  int rc = 0;

  pthread_mutex_lock(&io_mu);
  pthread_mutex_lock(&mu);
  if (enabled == 0) {
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    return 0;                           /* non-master rank: no-op */
  }
  if (exiting || init_failed) {
    rc = -1;
  } else if (txn_depth > 0 || staging != NULL) {
    if (txn_failed || staging == NULL || txn_depth == INT_MAX) rc = -1;
    else txn_depth++;
  } else {
    if (doc == NULL || out_path[0] == '\0' || commit_seq == LLONG_MAX) {
      rc = -1;
    } else {
      staging = yyjson_mut_doc_mut_copy(doc, NULL);
      if (staging == NULL) {
        rc = -1;
      } else {
        txn_depth = 1;
        txn_failed = 0;
        txn_seq = commit_seq + 1;
      }
    }
  }
  pthread_mutex_unlock(&mu);
  pthread_mutex_unlock(&io_mu);

  if (rc != 0) warn_msg("could not begin a JSON transaction", NULL);
  return rc;
}

int qp_json_txn_commit(const char *base, long long iteration,
                       long long history_length, int complete)
{
  yyjson_mut_doc *old_doc;
  char *text = NULL;
  size_t len = 0;
  int err;

  /* The outer commit holds io_mu through the rename.  Mutations and the
   * background writer therefore cannot change either document meanwhile. */
  pthread_mutex_lock(&io_mu);
  pthread_mutex_lock(&mu);
  if (enabled == 0) {
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    return 0;                           /* non-master rank: no-op */
  }
  if (exiting || init_failed || txn_depth <= 0 || staging == NULL) {
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    warn_msg("JSON transaction commit without a begin", NULL);
    return -1;
  }
  if (txn_failed) {
    /* Keep the staging document and depth: only an outer abort can clear
     * a doomed transaction, so a later add cannot become a legacy write. */
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    warn_msg("JSON transaction is doomed; abort it before committing", NULL);
    return -1;
  }

  if (put_commit_metadata(staging, base, txn_seq, iteration,
                          history_length, complete) != 0)
    goto fail;

  if (txn_depth > 1) {                  /* nested commit: stage only */
    txn_depth--;
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    return 0;
  }

  if (put_locked_in(staging, "/run/commit_seq", T_INT, txn_seq, 0.0,
                    NULL, NULL, 0) != 0
      || stamp_run_in(staging) != 0)
    goto fail;
  text = yyjson_mut_write(staging, QP_JSON_WRITE_FLAGS, &len);
  if (text == NULL) goto fail;

  /* Write the complete staged generation before installing it in memory.
   * If any file operation fails, doc and the old published file remain
   * unchanged and the transaction stays doomed until an outer abort. */
  pthread_mutex_unlock(&mu);
  err = write_file(text, len);           /* io_mu remains held */
  free(text);
  text = NULL;
  pthread_mutex_lock(&mu);
  t_last_write = now_monotonic();
  if (err != 0) {
    txn_failed = 1;
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    warn_msg("could not write the JSON transaction; previous version intact",
             strerror(err));
    return -1;
  }

  old_doc = doc;
  doc = staging;
  staging = NULL;
  commit_seq = txn_seq;
  txn_depth = 0;
  txn_failed = 0;
  txn_seq = 0;
  dirty = 0;                            /* this text is now on disk */
  yyjson_mut_doc_free(old_doc);
  pthread_mutex_unlock(&mu);
  pthread_mutex_unlock(&io_mu);
  return 0;

fail:
  free(text);
  txn_failed = 1;                       /* retain staging until outer abort */
  pthread_mutex_unlock(&mu);
  pthread_mutex_unlock(&io_mu);
  warn_msg("could not commit the JSON transaction", NULL);
  return -1;
}

int qp_json_txn_abort(void)
{
  pthread_mutex_lock(&io_mu);
  pthread_mutex_lock(&mu);
  if (enabled == 0) {
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    return 0;                           /* non-master rank: no-op */
  }
  if (exiting || init_failed || (txn_depth == 0 && staging == NULL)) {
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    warn_msg("JSON transaction abort without a begin", NULL);
    return -1;
  }
  if (txn_depth > 1) {
    /* Keep the outer scope alive so its commit can report the failure. */
    txn_failed = 1;
    txn_depth--;
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    warn_msg("nested JSON transaction aborted; outer commit will fail",
             NULL);
    return 0;
  }
  discard_staging_locked();
  pthread_mutex_unlock(&mu);
  pthread_mutex_unlock(&io_mu);
  return 0;
}

int qp_json_run_status(const char *status, const char *reason)
{
  yyjson_mut_doc **target;
  int rc, staged, write_now = 0, write_force = 0, write_rc = 0;

  if (enabled == 0) return 0;           /* non-master rank: no-op */
  if (!valid_run_status(status)) {
    warn_msg("invalid JSON run status", status);
    return -1;
  }
  pthread_mutex_lock(&io_mu);
  pthread_mutex_lock(&mu);
  if (enabled == 0) {
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    return 0;                           /* non-master rank: no-op */
  }
  if (exiting || init_failed
      || ((txn_depth > 0 || staging != NULL) && txn_failed)) {
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    warn_msg("JSON run status requested in a doomed or exiting transaction",
             NULL);
    return -1;
  }
  staged = txn_depth > 0 || staging != NULL;
  target = staged ? &staging : &doc;
  if (*target == NULL || out_path[0] == '\0'
      || (staged && txn_depth <= 0)) {
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    warn_msg("JSON run status requested before initialisation", NULL);
    return -1;
  }
  rc = set_status_locked(target, status, reason);
  if (!staged && rc >= 0) {
    if (rc == 0) dirty = 1;
    /* A repeated final status must still retry a dirty publication. */
    write_now = rc == 0 || dirty;
    write_force = final_status_in_doc(doc);
  }
  if (rc < 0 && staged) txn_failed = 1;
  pthread_mutex_unlock(&mu);

  if (write_now) write_rc = write_snapshot(write_force);
  pthread_mutex_unlock(&io_mu);
  if (rc < 0) {
    warn_msg("could not update the JSON run status", NULL);
    return -1;
  }
  return write_rc;                      /* final status already wins */
}

int qp_json_finalize(const char *status, const char *reason)
{
  int rc, write_needed, write_rc = 0;

  if (enabled == 0) return 0;           /* non-master rank: no-op */
  if (!valid_final_status(status)) {
    warn_msg("invalid JSON finalization status", status);
    return -1;
  }
  pthread_mutex_lock(&io_mu);
  pthread_mutex_lock(&mu);
  if (enabled == 0) {
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    return 0;                           /* non-master rank: no-op */
  }
  if (exiting || init_failed) {
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    return -1;
  }
  if (doc == NULL || out_path[0] == '\0') {
    pthread_mutex_unlock(&mu);
    pthread_mutex_unlock(&io_mu);
    warn_msg("JSON finalization requested before initialisation", NULL);
    return -1;
  }
  /* Finalization never publishes staging.  It does discard that staging
   * even when the published document already has a final status. */
  if (txn_depth > 0 || staging != NULL) discard_staging_locked();
  rc = set_status_locked(&doc, status, reason);
  if (rc == 0) dirty = 1;
  /* An existing final status still needs a forced retry when the published
   * document is dirty.  A clean document needs no timestamp-only rewrite. */
  write_needed = dirty;
  pthread_mutex_unlock(&mu);
  if (write_needed) write_rc = write_snapshot(1);
  pthread_mutex_unlock(&io_mu);

  if (rc < 0) {
    warn_msg("could not finalize the JSON run status", NULL);
    return -1;
  }
  return write_rc;                      /* first final status already wins */
}

/* ------------------------------------------------------------------ */
/* End                                                                 */
/* ------------------------------------------------------------------ */
