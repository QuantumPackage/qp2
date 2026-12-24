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
void qp_json_add_real(const char *, double);
void qp_json_add_bool(const char *, int);
void qp_json_add_str(const char *, const char *);
void qp_json_add_arr_int(const char *, const long long *, int);
void qp_json_add_arr_real(const char *, const double *, int);
int qp_json_txn_begin(void);
int qp_json_txn_commit(const char *, long long, long long, int);
int qp_json_txn_abort(void);
int qp_json_run_status(const char *, const char *);
int qp_json_finalize(const char *, const char *);

#define CHECK(condition) do {                                                \
  if (!(condition)) {                                                        \
    fprintf(stderr, "check failed at line %d: %s\n", __LINE__, #condition); \
    exit(1);                                                                 \
  }                                                                          \
} while (0)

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

static void check_run(const char *path, const char *status,
                      const char *reason, long long sequence)
{
  yyjson_doc *document = load_document(path);
  yyjson_val *root = yyjson_doc_get_root(document);
  yyjson_val *run = child(root, "run");

  check_string(run, "status", status);
  check_string(run, "stop_reason", reason);
  check_int(run, "commit_seq", sequence);
  yyjson_doc_free(document);
}

static void check_kill_leaves_file(const char *path, const char *expected,
                                   size_t expected_length)
{
  pid_t pid = fork();
  int status;

  CHECK(pid >= 0);
  if (pid == 0) {
    CHECK(qp_json_txn_begin() == 0);
    qp_json_add_int("/results/test/killed", 1);
    kill(getpid(), SIGKILL);
    _exit(2);
  }
  CHECK(waitpid(pid, &status, 0) == pid);
  CHECK(WIFSIGNALED(status));
  CHECK(WTERMSIG(status) == SIGKILL);
  check_unchanged(path, expected, expected_length);
}

static void check_exit_leaves_file(const char *path, const char *expected,
                                   size_t expected_length)
{
  pid_t pid = fork();
  int status;

  CHECK(pid >= 0);
  if (pid == 0) {
    CHECK(qp_json_txn_begin() == 0);
    qp_json_add_int("/results/test/exit_staged", 1);
    exit(0);                         /* run the inherited atexit handler */
  }
  CHECK(waitpid(pid, &status, 0) == pid);
  CHECK(WIFEXITED(status));
  CHECK(WEXITSTATUS(status) == 0);
  check_unchanged(path, expected, expected_length);
}

int main(int argc, char **argv)
{
  const char *path;
  char *snapshot;
  size_t snapshot_length;
  yyjson_doc *document;
  yyjson_val *block;
  yyjson_val *commit;
  long long integers[] = { 2, 4, 6 };
  double reals[] = { 0.5, -1.25 };

  CHECK(argc == 2);
  path = argv[1];
  CHECK(setenv("QP_JSON_MIN_INTERVAL", "0", 1) == 0);
  qp_json_begin("test", path, "/example.ezfio", 1);

  /* Legacy updates still write synchronously when the interval is zero. */
  qp_json_add_int("/results/test/value", 1);
  qp_json_add_real("/results/test/real", 1.0 / 3.0);
  qp_json_add_bool("/results/test/boolean", 1);
  qp_json_add_str("/results/test/string", "legacy");
  qp_json_add_arr_int("/results/test/integers", integers, 3);
  qp_json_add_arr_real("/results/test/reals", reals, 2);
  document = load_document(path);
  block = test_block(document);
  check_int(block, "value", 1);
  check_string(block, "string", "legacy");
  CHECK(yyjson_is_true(child(block, "boolean")));
  CHECK(yyjson_arr_size(child(block, "integers")) == 3);
  CHECK(yyjson_arr_size(child(block, "reals")) == 2);
  check_string(yyjson_doc_get_root(document), "schema", "qp3/1");
  yyjson_doc_free(document);
  check_run(path, "running", "", 0);

  snapshot = read_bytes(path, &snapshot_length);

  /* No staged or nested-commit update reaches the file before the outer
   * commit.  Both blocks share sequence 1. */
  CHECK(qp_json_txn_begin() == 0);
  qp_json_add_int("/results/test/value", 2);
  check_unchanged(path, snapshot, snapshot_length);
  CHECK(qp_json_txn_begin() == 0);
  qp_json_add_int("/results/test/nested", 3);
  CHECK(qp_json_txn_commit("/results/test/inner", 4, -1, 1) == 0);
  check_unchanged(path, snapshot, snapshot_length);
  CHECK(qp_json_txn_commit("/results/test", 5, 2, 1) == 0);

  document = load_document(path);
  block = test_block(document);
  check_int(block, "value", 2);
  check_int(block, "nested", 3);
  commit = child(block, "commit");
  check_int(commit, "seq", 1);
  check_int(commit, "iteration", 5);
  check_int(commit, "history_length", 2);
  CHECK(yyjson_is_true(child(commit, "complete")));
  commit = child(child(block, "inner"), "commit");
  check_int(commit, "seq", 1);
  check_int(commit, "iteration", 4);
  CHECK(child(commit, "history_length") == NULL);
  yyjson_doc_free(document);
  check_run(path, "running", "", 1);

  /* Reinitialising the same file is a no-op, including its timestamps. */
  free(snapshot);
  snapshot = read_bytes(path, &snapshot_length);
  qp_json_begin("different-kind", path, "/other.ezfio", 1);
  check_unchanged(path, snapshot, snapshot_length);

  /* A nested abort poisons the outer transaction and publishes nothing. */
  CHECK(qp_json_txn_begin() == 0);
  qp_json_add_int("/results/test/value", 99);
  CHECK(qp_json_txn_begin() == 0);
  CHECK(qp_json_txn_abort() == 0);
  CHECK(qp_json_txn_commit("/results/test", 6, 0, 1) != 0);
  check_unchanged(path, snapshot, snapshot_length);
  qp_json_add_int("/results/test/after_failed_commit", 999);
  check_unchanged(path, snapshot, snapshot_length);
  CHECK(qp_json_txn_abort() == 0);
  check_unchanged(path, snapshot, snapshot_length);

  /* A plain abort also leaves the previous generation byte-identical. */
  CHECK(qp_json_txn_begin() == 0);
  qp_json_add_int("/results/test/value", 100);
  CHECK(qp_json_txn_abort() == 0);
  check_unchanged(path, snapshot, snapshot_length);

  /* The first final status and its reason win over later requests. */
  CHECK(qp_json_run_status("completed", "first") == 0);
  free(snapshot);
  snapshot = read_bytes(path, &snapshot_length);
  CHECK(qp_json_run_status("failed", "second") == 0);
  CHECK(qp_json_finalize("stopped", "third") == 0);
  check_unchanged(path, snapshot, snapshot_length);
  check_run(path, "completed", "first", 1);
  CHECK(qp_json_run_status("not-a-status", "bad") != 0);

  /* Negative metadata is omitted, and a malformed base aborts cleanly. */
  CHECK(qp_json_txn_begin() == 0);
  CHECK(qp_json_txn_commit("/results/test/negative", -1, -1, 0) == 0);
  document = load_document(path);
  block = test_block(document);
  commit = child(child(block, "negative"), "commit");
  check_int(commit, "seq", 2);
  CHECK(child(commit, "iteration") == NULL);
  CHECK(child(commit, "history_length") == NULL);
  CHECK(yyjson_is_false(child(commit, "complete")));
  yyjson_doc_free(document);
  check_run(path, "completed", "first", 2);

  free(snapshot);
  snapshot = read_bytes(path, &snapshot_length);
  CHECK(qp_json_txn_begin() == 0);
  qp_json_add_int("/results/test/value", 101);
  CHECK(qp_json_txn_commit("relative", 1, 1, 1) != 0);
  check_unchanged(path, snapshot, snapshot_length);
  qp_json_add_int("/results/test/after_bad_base", 999);
  check_unchanged(path, snapshot, snapshot_length);
  CHECK(qp_json_txn_abort() == 0);
  check_unchanged(path, snapshot, snapshot_length);

  /* SIGKILL and a normal exit with open staging both preserve the file. */
  check_kill_leaves_file(path, snapshot, snapshot_length);
  check_exit_leaves_file(path, snapshot, snapshot_length);

  free(snapshot);
  puts("C JSON transaction tests passed");
  return 0;
}
