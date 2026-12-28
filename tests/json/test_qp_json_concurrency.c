#define _POSIX_C_SOURCE 200809L

#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "yyjson.h"

void qp_json_begin(const char *, const char *, const char *, int);
void qp_json_add_int(const char *, long long);
int qp_json_finalize(const char *, const char *);
void qp_json_test_block_write(int);
int qp_json_test_wait_write(void);
void qp_json_test_release_write(int);
void qp_json_test_on_exit(void);

#define CHECK(condition) do {                                                \
  if (!(condition)) {                                                        \
    fprintf(stderr, "check failed at line %d: %s\n", __LINE__, #condition); \
    exit(1);                                                                 \
  }                                                                          \
} while (0)

static pthread_mutex_t sync_mu = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t sync_cv = PTHREAD_COND_INITIALIZER;
static int reader_stop;
static int reader_error;
static int adder_started;
static int adder_done;
static const char *reader_path;

static void set_flag(int *flag)
{
  pthread_mutex_lock(&sync_mu);
  *flag = 1;
  pthread_cond_broadcast(&sync_cv);
  pthread_mutex_unlock(&sync_mu);
}

static int get_flag(int *flag)
{
  int value;

  pthread_mutex_lock(&sync_mu);
  value = *flag;
  pthread_mutex_unlock(&sync_mu);
  return value;
}

static void wait_flag(int *flag)
{
  struct timespec deadline;
  int rc = 0;
  int value;

  clock_gettime(CLOCK_REALTIME, &deadline);
  deadline.tv_sec += 10;
  pthread_mutex_lock(&sync_mu);
  while (!*flag && rc == 0)
    rc = pthread_cond_timedwait(&sync_cv, &sync_mu, &deadline);
  value = *flag;
  pthread_mutex_unlock(&sync_mu);
  CHECK(value);
}

static void *reader_main(void *arg)
{
  (void)arg;
  for (;;) {
    yyjson_doc *document;

    if (get_flag(&reader_stop)) break;
    document = yyjson_read_file(reader_path, 0, NULL, NULL);
    if (document == NULL) {
      set_flag(&reader_error);
      break;
    }
    yyjson_doc_free(document);
  }
  return NULL;
}

static void *adder_main(void *arg)
{
  (void)arg;
  set_flag(&adder_started);
  qp_json_add_int("/results/concurrent/after", 2);
  set_flag(&adder_done);
  return NULL;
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

static yyjson_val *concurrent_block(yyjson_doc *document)
{
  yyjson_val *root = yyjson_doc_get_root(document);
  yyjson_val *results = child(root, "results");

  return yyjson_obj_get(results, "concurrent");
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

int main(int argc, char **argv)
{
  const char *path;
  pthread_t reader;
  pthread_t adder;
  yyjson_doc *document;
  yyjson_val *block;
  yyjson_val *run;

  CHECK(argc == 2);
  path = argv[1];
  reader_path = path;
  /* Leave QP_JSON_MIN_INTERVAL unset: exercise the default 1 s throttle
   * and its background writer, not synchronous test mode. */
  CHECK(unsetenv("QP_JSON_MIN_INTERVAL") == 0);
  qp_json_begin("concurrency", path, "/example.ezfio", 1);
  qp_json_test_block_write(1);
  CHECK(pthread_create(&reader, NULL, reader_main, NULL) == 0);

  qp_json_add_int("/results/concurrent/before", 1);
  CHECK(qp_json_test_wait_write() == 0);

  /* The writer owns io_mu while blocked.  The adder must not publish a
   * second generation or fall back to a legacy synchronous write. */
  CHECK(pthread_create(&adder, NULL, adder_main, NULL) == 0);
  wait_flag(&adder_started);
  CHECK(!get_flag(&adder_done));
  document = load_document(path);
  block = concurrent_block(document);
  CHECK(block == NULL || child(block, "before") == NULL);
  yyjson_doc_free(document);

  qp_json_test_release_write(0);
  CHECK(pthread_join(adder, NULL) == 0);
  CHECK(get_flag(&adder_done));

  /* Finalization flushes the accepted adder update and preserves the first
   * final status.  The reader validates every file observed meanwhile. */
  CHECK(qp_json_finalize("completed", "done") == 0);
  set_flag(&reader_stop);
  CHECK(pthread_join(reader, NULL) == 0);
  CHECK(!get_flag(&reader_error));

  document = load_document(path);
  block = concurrent_block(document);
  CHECK(block != NULL);
  check_int(block, "before", 1);
  check_int(block, "after", 2);
  run = child(yyjson_doc_get_root(document), "run");
  check_string(run, "status", "completed");
  check_string(run, "stop_reason", "done");
  yyjson_doc_free(document);

  qp_json_test_on_exit();
  puts("JSON default-throttle concurrency tests passed");
  return 0;
}
