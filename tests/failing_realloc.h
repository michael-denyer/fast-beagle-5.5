/* Fails one string allocation at a time in the source files that a test
 * includes after this header, and requires each failure to end the run as
 * util_oom does. Include it first: htslib's appends are inline in kstring.h,
 * so they call the realloc that is defined when that header is read. */
#ifndef TESTS_FAILING_REALLOC_H
#define TESTS_FAILING_REALLOC_H

/* fork and waitpid are POSIX, which glibc hides under -std=c11. */
#ifndef __APPLE__
#define _POSIX_C_SOURCE 200809L
#endif
#include <assert.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

static int allocations_left;

static bool allocation_fails(void) {
    return --allocations_left == 0;
}

static void *failing_realloc(void *p, size_t size) {
    return allocation_fails() ? NULL : realloc(p, size);
}

#define realloc failing_realloc
#include <htslib/kstring.h>
/* ksprintf allocates inside the library, out of failing_realloc's reach. */
#define ksprintf(...) (allocation_fails() ? -1 : ksprintf(__VA_ARGS__))

/* Runs append in a child process once per allocation it makes, failing that
 * one. Returns the number of checks that failed, 0 or 1. */
static int check_failed_allocations(const char *name, void (*append)(void)) {
    enum { COMPLETED = 2, CONTINUED = 3 };
    for (int k = 1;; ++k) {
        int fds[2];
        assert(pipe(fds) == 0);
        fflush(stdout);
        pid_t child = fork();
        assert(child >= 0);
        if (child == 0) {
            dup2(fds[1], STDERR_FILENO);
            allocations_left = k;
            append();
            _exit(allocations_left > 0 ? COMPLETED : CONTINUED);
        }
        close(fds[1]);
        char message[256] = {0};
        size_t n = 0;
        ssize_t got;
        while (n < sizeof message - 1 && (got = read(fds[0], message + n, sizeof message - 1 - n)) > 0) n += (size_t)got;
        close(fds[0]);
        int status;
        assert(waitpid(child, &status, 0) == child);
        int code = WIFEXITED(status) ? WEXITSTATUS(status) : -1;
        if (code == COMPLETED && k > 1) {
            printf("PASS %s: each of %d failed allocations ends the run\n", name, k - 1);
            return 0;
        }
        if (code != 1 || strcmp(message, "ERROR: out of memory\n") != 0) {
            printf("FAIL %s: %s failed allocation %d (exit %d, \"%s\")\n", name,
                    code == CONTINUED ? "continued after" : "wrong exit on", k, code, message);
            return 1;
        }
    }
}

#endif
