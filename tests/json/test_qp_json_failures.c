#define _POSIX_C_SOURCE 200809L

#include <errno.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

#include "yyjson.h"

void qp_json_begin(const char *, const char *, const char *, int);
void qp_json_add_int(const char *, long long);
int qp_json_txn_begin(void);
int qp_json_txn_commit(const char *, long long, long long, int);
int qp_json_txn_abort(void);
int qp_json_run_status(const char *, const char *);
int qp_json_finalize(const char *, const char *);
void qp_json_test_fail_init_put(const char *);
void qp_json_test_fail_write(int);
void qp_json_test_fail_rename(int);
void qp_json_test_kill_before_rename(int);

#define CHECK(condition) do {                                                \
  if (!(condition)) {                                                        \
    fprintf(stderr, "check failed at line %d: %s\n", __LINE__, #condition); \
    exit(1);                                                                 \
  }                                                                          \
} while (0)

/* The test link wraps these two allocation entry points.  Leaving the flag
 * clear is the normal path; setting it makes yyjson allocation fail cleanly. */
static int allocation_failure;
void *__real_malloc(size_t);
void *__real_realloc(void *, size_t);

void *__wrap_malloc(size_t size)
{
  if (allocation_failure) return NULL;
  return __real_malloc(size);
}

void *__wrap_realloc(void *ptr, size_t size)
{
  if (allocation_failure) return NULL;
  return __real_realloc(ptr, size);
}

static void fail_allocations(int enabled)
{
  allocation_failure = enabled;
}

static char *read_bytes(const char *path, size_t *length)
{
  FILE *file = fopen(path, "rb");
  char *data;
  long size;

  CHECK(file != NULL);
  CHECK(fseek(file, 0, SEEK_END) == 0);
  size = ftell(file);
  CHECK(size >= 0);
  CHECK(fseek(file, 0, SEEK_SET) == 0);
  data = malloc((size_t)size + 1);
  CHECK(data != NULL);
  CHECK(fread(data, 1, (size_t)size, file) == (size_t)size);
  CHECK(fclose(file) == 0);
  data[size] = '\0';
  *length = (size_t)size;
  return data;
}

static void check_unchanged(const char *path, const char *expected,
                            size_t expected_length)
{
  size_t length;
  char *actual = read_bytes(path, &length);

  CHECK(length == expected_length);
  CHECK(memcmp(actual, expected, length) == 0);
  free(actual);
}

static yyjson_doc *load_document(const char *path)
{
  yyjson_doc *document = yyjson_read_file(path, 0, NULL, NULL);

  CHECK(document != NULL);
  return document;
}

static yyjson_val *child(yyjson_val *object, const char *key)
{
  CHECK(object != NULL);
  CHECK(yyjson_is_obj(object));
  return yyjson_obj_get(object, key);
}

static yyjson_val *test_block(yyjson_doc *document)
{
  yyjson_val *root = yyjson_doc_get_root(document);
  yyjson_val *results = child(root, "results");

  return child(results, "test");
}

static void check_int(yyjson_val *object, const char *key, long long expected)
{
  yyjson_val *value = child(object, key);

  CHECK(value != NULL);
  CHECK(yyjson_is_int(value));
  CHECK(yyjson_get_int(value) == expected);
}

static void check_string(yyjson_val *object, const char *key,
                         const char *expected)
{
  yyjson_val *value = child(object, key);

  CHECK(value != NULL);
  CHECK(yyjson_is_str(value));
  CHECK(strcmp(yyjson_get_str(value), expected) == 0);
}

static void check_kill_during_rename(const char *path, const char *expected,
                                     size_t expected_length)
{
  pid_t pid = fork();
  int status;

  CHECK(pid >= 0);
  if (pid == 0) {
    if (qp_json_txn_begin() != 0) _exit(2);
    qp_json_add_int("/results/test/killed_during_rename", 1);
    qp_json_test_kill_before_rename(1);
    (void)qp_json_txn_commit("/results/test", 1, 1, 1);
    _exit(3);
  }
  CHECK(waitpid(pid, &status, 0) == pid);
  CHECK(WIFSIGNALED(status));
  CHECK(WTERMSIG(status) == SIGKILL);
  check_unchanged(path, expected, expected_length);
}

static void check_init_failure(const char *path)
{
  char init_path[4112];
  pid_t pid;
  int status;
  int path_length;
  yyjson_doc *document;
  yyjson_val *root, *results, *block, *run;

  path_length = snprintf(init_path, sizeof init_path, "%s.init", path);
  CHECK(path_length > 0 && (size_t)path_length < sizeof init_path);
  pid = fork();
  CHECK(pid >= 0);
  if (pid == 0) {
    qp_json_add_int("/results/init_failure/preexisting", 7);
    qp_json_test_fail_init_put("/run/kind");
    qp_json_begin("init_failure", init_path, "/example.ezfio", 1);
    qp_json_add_int("/results/init_failure/value", 1);
    if (access(init_path, F_OK) == 0) _exit(2);
    if (qp_json_txn_begin() == 0) _exit(3);
    qp_json_begin("init_failure_retry", init_path, "/example.ezfio", 1);
    _exit(0);
  }
  CHECK(waitpid(pid, &status, 0) == pid);
  CHECK(WIFEXITED(status));
  CHECK(WEXITSTATUS(status) == 0);

  document = load_document(init_path);
  root = yyjson_doc_get_root(document);
  results = child(root, "results");
  block = child(results, "init_failure");
  check_int(block, "preexisting", 7);
  CHECK(child(block, "value") == NULL);
  run = child(root, "run");
  check_string(run, "kind", "init_failure_retry");
  check_string(root, "schema", "qp3/1");
  CHECK(child(root, "input") != NULL);
  yyjson_doc_free(document);
}

int main(int argc, char **argv)
{
  static const char *reserved_run[] = {
    "/run/kind", "/run/timestamp", "/run/elapsed",
    "/run/kind/nested", "/run/timestamp/nested", "/run/elapsed/nested"
  };
  static const char *reserved[] = {
    "/run/status", "/run/stop_reason", "/run/commit_seq",
    "/run/kind", "/run/timestamp", "/run/elapsed",
    "/run/status/nested", "/run/stop_reason/nested",
    "/run/commit_seq/nested", "/run/kind/nested",
    "/run/timestamp/nested", "/run/elapsed/nested",
    "/commit", "/commit/seq",
    "/commit/iteration", "/commit/history_length", "/commit/complete",
    "/results/test/commit", "/results/test/commit/seq",
    "/results/test/commit/iteration",
    "/results/test/inner/commit/history_length",
    "/results/test/inner/deep/commit/complete"
  };
  static const char *bad_bases[] = {
    "/run", "/run/status", "/results/test/commit"
  };
  const char *path;
  char second_path[4112];
  char *snapshot;
  size_t snapshot_length;
  yyjson_doc *document;
  yyjson_val *block;
  yyjson_val *run;
  yyjson_val *results;
  yyjson_val *provenance;
  size_t i;
  int path_length;

  CHECK(argc == 2);
  path = argv[1];
  CHECK(setenv("QP_JSON_MIN_INTERVAL", "0", 1) == 0);
  check_init_failure(path);

  /* Legacy adds may create an in-memory document, but without an output
   * path status and finalization must fail instead of reporting a write. */
  qp_json_add_int("/results/preinit/value", 1);
  CHECK(qp_json_run_status("completed", "preinit") != 0);
  CHECK(qp_json_finalize("stopped", "preinit") != 0);

  qp_json_begin("failures", path, "/example.ezfio", 1);
  snapshot = read_bytes(path, &snapshot_length);

  CHECK(qp_json_finalize("running", "not-final") != 0);
  check_unchanged(path, snapshot, snapshot_length);
  document = load_document(path);
  run = child(yyjson_doc_get_root(document), "run");
  check_string(run, "status", "running");
  check_string(run, "stop_reason", "");
  yyjson_doc_free(document);

  /* Every direct write to a run field or any commit subtree is rejected. */
  for (i = 0; i < sizeof reserved / sizeof reserved[0]; i++) {
    qp_json_add_int(reserved[i], 123);
    check_unchanged(path, snapshot, snapshot_length);
  }

  /* A reserved staged write dooms the outer transaction.  Neither that
   * write nor a later add can become a legacy publication. */
  CHECK(qp_json_txn_begin() == 0);
  qp_json_add_int("/results/test/staged", 1);
  qp_json_add_int("/results/test/commit/seq", 99);
  CHECK(qp_json_txn_commit("/results/test", 1, 1, 1) != 0);
  check_unchanged(path, snapshot, snapshot_length);
  qp_json_add_int("/results/test/after_reserved_failure", 2);
  check_unchanged(path, snapshot, snapshot_length);
  CHECK(qp_json_txn_abort() == 0);
  check_unchanged(path, snapshot, snapshot_length);

  for (i = 0; i < sizeof reserved_run / sizeof reserved_run[0]; i++) {
    CHECK(qp_json_txn_begin() == 0);
    qp_json_add_int(reserved_run[i], 123);
    CHECK(qp_json_txn_commit("/results/test", 1, 1, 1) != 0);
    check_unchanged(path, snapshot, snapshot_length);
    qp_json_add_int("/results/test/after_reserved_run", 999);
    check_unchanged(path, snapshot, snapshot_length);
    CHECK(qp_json_txn_abort() == 0);
    check_unchanged(path, snapshot, snapshot_length);
  }

  /* Path validation happens under the transaction lock and also dooms the
   * outer scope; a malformed add cannot be silently dropped. */
  CHECK(qp_json_txn_begin() == 0);
  qp_json_add_int("relative", 2);
  CHECK(qp_json_txn_commit("/results/test", 1, 1, 1) != 0);
  check_unchanged(path, snapshot, snapshot_length);
  qp_json_add_int("/results/test/after_bad_path", 3);
  check_unchanged(path, snapshot, snapshot_length);
  CHECK(qp_json_txn_abort() == 0);
  check_unchanged(path, snapshot, snapshot_length);

  /* Publish one generation, then verify that ancestor writes cannot erase
   * its reserved run fields or commit metadata. */
  CHECK(qp_json_txn_begin() == 0);
  qp_json_add_int("/results/test/metadata", 1);
  CHECK(qp_json_txn_commit("/results/test", 1, 1, 1) == 0);
  free(snapshot);
  snapshot = read_bytes(path, &snapshot_length);
  qp_json_add_int("/run", 123);
  check_unchanged(path, snapshot, snapshot_length);
  qp_json_add_int("/results/test", 123);
  check_unchanged(path, snapshot, snapshot_length);
  qp_json_add_int("/results", 123);
  check_unchanged(path, snapshot, snapshot_length);

  /* The transaction API cannot use a reserved base to bypass the guards. */
  for (i = 0; i < sizeof bad_bases / sizeof bad_bases[0]; i++) {
    CHECK(qp_json_txn_begin() == 0);
    CHECK(qp_json_txn_commit(bad_bases[i], 1, 1, 1) != 0);
    check_unchanged(path, snapshot, snapshot_length);
    qp_json_add_int("/results/test/after_bad_base", 999);
    check_unchanged(path, snapshot, snapshot_length);
    CHECK(qp_json_txn_abort() == 0);
    check_unchanged(path, snapshot, snapshot_length);
  }

  /* Failure to allocate the initial staging copy leaves no transaction. */
  fail_allocations(1);
  CHECK(qp_json_txn_begin() != 0);
  fail_allocations(0);
  check_unchanged(path, snapshot, snapshot_length);

  /* An allocation failure during commit also leaves a doomed transaction. */
  CHECK(qp_json_txn_begin() == 0);
  qp_json_add_int("/results/test/allocation_staged", 3);
  fail_allocations(1);
  CHECK(qp_json_txn_commit("/results/test", 2, 2, 1) != 0);
  fail_allocations(0);
  check_unchanged(path, snapshot, snapshot_length);
  qp_json_add_int("/results/test/after_allocation_failure", 4);
  check_unchanged(path, snapshot, snapshot_length);
  CHECK(qp_json_txn_abort() == 0);
  check_unchanged(path, snapshot, snapshot_length);

  /* Legacy adds are copy-on-write too: allocation failure is atomic. */
  fail_allocations(1);
  qp_json_add_int("/results/test/legacy_allocation_failure", 5);
  fail_allocations(0);
  check_unchanged(path, snapshot, snapshot_length);

  /* A write failure before rename preserves the old file and the transaction. */
  CHECK(qp_json_txn_begin() == 0);
  qp_json_add_int("/results/test/write_staged", 6);
  qp_json_test_fail_write(1);
  CHECK(qp_json_txn_commit("/results/test", 3, 3, 1) != 0);
  qp_json_test_fail_write(0);
  check_unchanged(path, snapshot, snapshot_length);
  qp_json_add_int("/results/test/after_write_failure", 7);
  check_unchanged(path, snapshot, snapshot_length);
  CHECK(qp_json_txn_abort() == 0);
  check_unchanged(path, snapshot, snapshot_length);

  /* The rename failure hook exercises the other side of the atomic write. */
  CHECK(qp_json_txn_begin() == 0);
  qp_json_add_int("/results/test/rename_staged", 8);
  qp_json_test_fail_rename(1);
  CHECK(qp_json_txn_commit("/results/test", 4, 4, 1) != 0);
  qp_json_test_fail_rename(0);
  check_unchanged(path, snapshot, snapshot_length);
  qp_json_add_int("/results/test/after_rename_failure", 9);
  check_unchanged(path, snapshot, snapshot_length);
  CHECK(qp_json_txn_abort() == 0);
  check_unchanged(path, snapshot, snapshot_length);

  /* A legacy write failure leaves a dirty published document which a later
   * status write can retry without losing the accepted legacy update. */
  qp_json_test_fail_write(1);
  qp_json_add_int("/results/test/legacy_write_failure", 10);
  qp_json_test_fail_write(0);
  check_unchanged(path, snapshot, snapshot_length);
  CHECK(qp_json_run_status("running", "retry") == 0);
  document = load_document(path);
  block = test_block(document);
  check_int(block, "legacy_write_failure", 10);
  run = child(yyjson_doc_get_root(document), "run");
  check_string(run, "status", "running");
  check_string(run, "stop_reason", "retry");
  yyjson_doc_free(document);

  /* A failed final-status write is dirty.  Repeating the same final status
   * must retry the write and must not replace its first reason. */
  free(snapshot);
  snapshot = read_bytes(path, &snapshot_length);
  qp_json_test_fail_write(1);
  CHECK(qp_json_run_status("completed", "final") != 0);
  qp_json_test_fail_write(0);
  check_unchanged(path, snapshot, snapshot_length);
  CHECK(qp_json_run_status("completed", "ignored") == 0);
  document = load_document(path);
  block = test_block(document);
  check_int(block, "legacy_write_failure", 10);
  run = child(yyjson_doc_get_root(document), "run");
  check_string(run, "status", "completed");
  check_string(run, "stop_reason", "final");
  yyjson_doc_free(document);

  free(snapshot);
  snapshot = read_bytes(path, &snapshot_length);
  check_kill_during_rename(path, snapshot, snapshot_length);

  /* The parent was not poisoned by the child's killed transaction. */
  qp_json_add_int("/results/test/after_kill", 11);
  document = load_document(path);
  block = test_block(document);
  check_int(block, "after_kill", 11);
  CHECK(child(block, "killed_during_rename") == NULL);
  yyjson_doc_free(document);

  /* Early finalization discards staging only.  The dirty published update
   * is forced to disk, while the first final status and reason still win. */
  free(snapshot);
  snapshot = read_bytes(path, &snapshot_length);
  qp_json_test_fail_write(1);
  qp_json_add_int("/results/test/dirty_published", 42);
  qp_json_test_fail_write(0);
  check_unchanged(path, snapshot, snapshot_length);
  CHECK(qp_json_txn_begin() == 0);
  qp_json_add_int("/results/test/staged_final", 99);
  CHECK(qp_json_finalize("stopped", "second") == 0);
  document = load_document(path);
  block = test_block(document);
  check_int(block, "dirty_published", 42);
  CHECK(child(block, "staged_final") == NULL);
  run = child(yyjson_doc_get_root(document), "run");
  check_string(run, "status", "completed");
  check_string(run, "stop_reason", "final");
  yyjson_doc_free(document);

  /* Teardown on a non-master rank followed by a new master run starts a
   * fresh document, rather than retaining the old sequence and provenance. */
  qp_json_begin("ignored", NULL, "/ignored.ezfio", 0);

  path_length = snprintf(second_path, sizeof second_path, "%s.second", path);
  CHECK(path_length > 0 && (size_t)path_length < sizeof second_path);
  qp_json_begin("second", second_path, "/second.ezfio", 1);
  document = load_document(second_path);
  run = child(yyjson_doc_get_root(document), "run");
  check_string(run, "status", "running");
  check_string(run, "stop_reason", "");
  yyjson_doc_free(document);

  CHECK(qp_json_txn_begin() == 0);
  qp_json_add_int("/results/second/value", 12);
  CHECK(qp_json_txn_commit("/results/second", 1, 1, 1) == 0);
  document = load_document(second_path);
  results = child(yyjson_doc_get_root(document), "results");
  CHECK(child(results, "test") == NULL);
  block = child(results, "second");
  check_int(block, "value", 12);
  run = child(yyjson_doc_get_root(document), "run");
  check_int(run, "commit_seq", 1);
  check_string(run, "kind", "second");
  provenance = child(yyjson_doc_get_root(document), "provenance");
  check_string(provenance, "ezfio_file", "/second.ezfio");
  yyjson_doc_free(document);
  CHECK(qp_json_finalize("completed", "done") == 0);

  free(snapshot);
  puts("JSON failure-injection tests passed");
  return 0;
}
