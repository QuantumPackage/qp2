#define _POSIX_C_SOURCE 200809L

#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "yyjson.h"

void qp_json_begin(const char *, const char *, const char *, int);
void qp_json_add_int(const char *, long long);
int qp_json_txn_begin(void);
void qp_json_test_block_write(int);
int qp_json_test_wait_write(void);
void qp_json_test_release_write(int);
int qp_json_test_exiting(void);
void qp_json_test_on_exit(void);

#define CHECK(condition) do {                                                \
  if (!(condition)) {                                                        \
    fprintf(stderr, "check failed at line %d: %s\n", __LINE__, #condition); \
    exit(1);                                                                 \
  }                                                                          \
} while (0)

static pthread_mutex_t sync_mu = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t sync_cv = PTHREAD_COND_INITIALIZER;
static int exit_started;
static int exit_done;
static int adder_started;
static int adder_done;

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

static void wait_exiting(void)
{
  struct timespec deadline;
  struct timespec pause = { 0, 1000000 };

  clock_gettime(CLOCK_REALTIME, &deadline);
  deadline.tv_sec += 10;
  while (!qp_json_test_exiting()) {
    struct timespec now;

    clock_gettime(CLOCK_REALTIME, &now);
    CHECK(now.tv_sec < deadline.tv_sec
          || (now.tv_sec == deadline.tv_sec
              && now.tv_nsec < deadline.tv_nsec));
    nanosleep(&pause, NULL);
  }
}

static void *exit_main(void *arg)
{
  (void)arg;
  set_flag(&exit_started);
  qp_json_test_on_exit();
  set_flag(&exit_done);
  return NULL;
}

static void *adder_main(void *arg)
{
  (void)arg;
  set_flag(&adder_started);
  qp_json_add_int("/results/exit/after_exit", 3);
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

static yyjson_val *exit_block(yyjson_doc *document)
{
  yyjson_val *root = yyjson_doc_get_root(document);
  yyjson_val *results = child(root, "results");
  yyjson_val *block = yyjson_obj_get(results, "exit");

  CHECK(block != NULL);
  return block;
}

static void check_int(yyjson_val *object, const char *key, long long expected)
{
  yyjson_val *value = child(object, key);

  CHECK(value != NULL);
  CHECK(yyjson_is_int(value));
  CHECK(yyjson_get_int(value) == expected);
}

int main(int argc, char **argv)
{
  const char *path;
  pthread_t exit_thread;
  pthread_t adder;
  yyjson_doc *document;
  yyjson_val *block;

  CHECK(argc == 2);
  path = argv[1];
  CHECK(unsetenv("QP_JSON_MIN_INTERVAL") == 0);
  qp_json_begin("exit", path, "/example.ezfio", 1);

  /* Make the published document dirty, then fail the first throttled write.
   * The transaction is opened only after that writer has released io_mu. */
  qp_json_test_block_write(1);
  qp_json_add_int("/results/exit/published", 1);
  CHECK(qp_json_test_wait_write() == 0);
  qp_json_test_release_write(1);
  CHECK(qp_json_txn_begin() == 0);
  qp_json_add_int("/results/exit/staged", 2);

  /* Leave another dirty published write blocked in the background writer.
   * Exit joins it; its failure must make the final dirty flush necessary. */
  qp_json_test_block_write(1);
  CHECK(qp_json_test_wait_write() == 0);
  CHECK(pthread_create(&exit_thread, NULL, exit_main, NULL) == 0);
  wait_flag(&exit_started);
  wait_exiting();
  CHECK(pthread_create(&adder, NULL, adder_main, NULL) == 0);
  wait_flag(&adder_started);
  CHECK(!get_flag(&adder_done));

  qp_json_test_release_write(1);
  CHECK(pthread_join(adder, NULL) == 0);
  CHECK(pthread_join(exit_thread, NULL) == 0);
  CHECK(get_flag(&adder_done));
  CHECK(get_flag(&exit_done));
  CHECK(qp_json_test_exiting());

  /* Only the dirty published generation is flushed.  Open staging and the
   * adder which arrived after exiting began are both absent. */
  document = load_document(path);
  block = exit_block(document);
  check_int(block, "published", 1);
  CHECK(child(block, "staged") == NULL);
  CHECK(child(block, "after_exit") == NULL);
  yyjson_doc_free(document);

  puts("JSON exit synchronization tests passed");
  return 0;
}
