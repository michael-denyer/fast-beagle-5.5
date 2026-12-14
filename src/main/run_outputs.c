/* SPDX-License-Identifier: GPL-3.0-or-later */
#define _POSIX_C_SOURCE 200809L
#ifdef __APPLE__
#define _DARWIN_C_SOURCE  /* mkdtemp */
#endif
#include "main/run_outputs.h"

#include <errno.h>
#include <fcntl.h>
#include <pthread.h>
#include <signal.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

#include <htslib/hfile.h>
#include <htslib/hts.h>

#include "blbutil/utilities.h"

/* Also the preflight order, which determines the first collision reported. */
static const char *const suffixes[RUN_OUTPUT_COUNT] = {
    ".vcf.gz", ".log", ".bgen", ".info", ".sample", ".vcf.gz.tbi"
};

typedef struct {
    char *work, *backup;
    struct stat prior;
    bool existed;
} replacement;

struct run_outputs {
    char *staging_dir;
    replacement files[RUN_OUTPUT_COUNT];
    bool write_index;
    char *paths[RUN_OUTPUT_COUNT];
    const char *inputs[7];
};

static bool enabled(const par *p, run_output_file file) {
    if (file == RUN_OUTPUT_TBI) return p->tbi;
    if (file == RUN_OUTPUT_BGEN || file == RUN_OUTPUT_INFO || file == RUN_OUTPUT_SAMPLE)
        return p->bgen != BGEN_NONE;
    return true;
}

static char *destination(const par *p, run_output_file file) {
    size_t size = strlen(p->out) + strlen(suffixes[file]) + 1;
    char *path = util_malloc(size);
    snprintf(path, size, "%s%s", p->out, suffixes[file]);
    return path;
}

/* java.io.File normalization applies only to comparison copies. Writers use
 * the original spelling, including repeated and trailing slashes. */
static char *file_path(char *s) {
    size_t k = 0;
    for (size_t j = 0; s[j] != '\0'; ++j) {
        if (s[j] != '/' || k == 0 || s[k - 1] != '/') s[k++] = s[j];
    }
    if (k > 1 && s[k - 1] == '/') --k;
    s[k] = '\0';
    return s;
}

static bool same_inode(const char *path, dev_t dev, ino_t ino) {
    struct stat other;
    return path && stat(path, &other) == 0 && dev == other.st_dev && ino == other.st_ino;
}

static void check_file(const run_outputs *out, run_output_file file) {
    const char *path = out->paths[file];
    char *output = file_path(util_strndup(path, strlen(path)));
    struct stat st;
    bool exists = stat(path, &st) == 0;
    for (size_t j = 0; j < sizeof out->inputs / sizeof *out->inputs; ++j) {
        if (out->inputs[j] == NULL) continue;
        char *input = file_path(util_strndup(out->inputs[j], strlen(out->inputs[j])));
        bool same_path = strcmp(output, input) == 0;
        if (file == RUN_OUTPUT_VCF && j < 2 && same_path)
            util_exit("ERROR: VCF output file equals input file: %s", input);
        if (same_path || (exists && same_inode(input, st.st_dev, st.st_ino)))
            util_exit(PROGRAM ": output file %s equals input file %s", output, input);
        free(input);
    }
    free(output);
}

/* A disabled index path may hold an unrelated file (even a declared input).
 * Only a recognizable tabix index needs invalidating on a VCF-only rerun. */
static bool existing_tbi(const char *path) {
    struct stat st;
    if (stat(path, &st) != 0) {
        if (errno == ENOENT || errno == ENOTDIR) return false;
        util_exit("Error checking %s", path);
    }
    if (!S_ISREG(st.st_mode)) return false;
    hFILE *fp = hopen(path, "r");
    if (fp == NULL) util_exit("Error reading %s", path);
    htsFormat fmt;
    int rc = hts_detect_format(fp, &fmt);
    if (hclose(fp) != 0 || rc < 0) util_exit("Error reading %s", path);
    return fmt.format == tbi;
}

run_outputs *run_outputs_new(const par *p) {
    struct stat st;
    if (stat(p->out, &st) == 0 && S_ISDIR(st.st_mode))
        util_exit("ERROR: \"out\" parameter cannot be a directory: \"%s\"", p->out);
    run_outputs *out = util_malloc(sizeof *out);
    *out = (run_outputs){.inputs = {p->ref, p->gt, p->map, p->excludesamples, p->excludemarkers, p->ped, p->truth}};
    for (run_output_file file = 0; file < RUN_OUTPUT_COUNT; ++file) {
        if (enabled(p, file)) out->paths[file] = destination(p, file);
        else if (file == RUN_OUTPUT_TBI) {
            char *path = destination(p, file);
            if (existing_tbi(path)) out->paths[file] = path;
            else free(path);
        }
    }
    for (run_output_file file = 0; file < RUN_OUTPUT_COUNT; ++file)
        if (out->paths[file]) check_file(out, file);
    for (run_output_file a = 0; a < RUN_OUTPUT_COUNT; ++a) {
        if (!out->paths[a] || stat(out->paths[a], &st) != 0 || !S_ISREG(st.st_mode)) continue;
        for (run_output_file b = a + 1; b < RUN_OUTPUT_COUNT; ++b)
            if (same_inode(out->paths[b], st.st_dev, st.st_ino))
                util_exit(PROGRAM ": output file %s equals output file %s", out->paths[a], out->paths[b]);
    }
    return out;
}

const char *run_outputs_path(const run_outputs *out, run_output_file file) {
    return out->paths[file];
}

const char *run_outputs_work_path(const run_outputs *out, run_output_file file) {
    return out->files[file].work ? out->files[file].work : out->paths[file];
}

/* Like the BGEN cleanup, armed before starting workers. Only private files
 * may be removed on exit. Backups survive a failed rollback. The copies are
 * never freed, so a signal handler on any thread can read them once armed. */
enum {
    CLEANUP_NONE,
    CLEANUP_ARMED,
    CLEANUP_DISCARDING, /* a signal handler or exit() is removing the work files */
    CLEANUP_CLAIMING,   /* main is deciding whether to publish */
    CLEANUP_PUBLISHING  /* a work file can hold the only copy of a new output */
};
static struct {
    atomic_int state;
    char *dir, *work[RUN_OUTPUT_COUNT];
} cleanup;

/* Interrupts that end a batch job. */
static const int signals[] = {SIGHUP, SIGINT, SIGTERM};
#define N_SIGNALS (sizeof signals / sizeof *signals)

static void interrupts(sigset_t *set) {
    sigemptyset(set);
    for (size_t j = 0; j < N_SIGNALS; ++j) sigaddset(set, signals[j]);
}

/* Main may create a work file while a handler on another thread removes them.
 * It creates each at most once, so the passes end. */
static void remove_work(void) {
    for (int pass = 0; pass <= RUN_OUTPUT_COUNT; ++pass) {
        for (int f = 0; f < RUN_OUTPUT_COUNT; ++f) {
            if (cleanup.work[f]) unlink(cleanup.work[f]);
        }
        if (rmdir(cleanup.dir) == 0 || (errno != ENOTEMPTY && errno != EEXIST)) return;
    }
}

/* A signal handler or exit() ends the process. */
_Noreturn static void await_end(void) {
    for (;;) pause();
}

/* exit() takes the work files only from the armed state, waiting while main
 * decides whether to publish: once publication starts they stay, as an
 * interrupted publication leaves them. A handler that finds them taken waits
 * for NONE, so none may run on this thread meanwhile. */
static void discard_work(void) {
    sigset_t set;
    interrupts(&set);
    pthread_sigmask(SIG_BLOCK, &set, NULL);
    int state = CLEANUP_ARMED;
    while (!atomic_compare_exchange_strong(&cleanup.state, &state, CLEANUP_DISCARDING) && state == CLEANUP_CLAIMING) {
        nanosleep(&(struct timespec){.tv_nsec = 1000000}, NULL);
        state = CLEANUP_ARMED;
    }
    if (state == CLEANUP_ARMED) {
        remove_work();
        atomic_store(&cleanup.state, CLEANUP_NONE);
    } else if (state == CLEANUP_DISCARDING) {
        await_end();
    }
}

/* Async-signal-safe. A handler that finds the files taken, or main deciding,
 * waits: another handler ends the process, exit() stores NONE, and main
 * publishes or gives the files back. */
static void discard_on_signal(int sig) {
    int state = CLEANUP_ARMED;
    while (!atomic_compare_exchange_strong(&cleanup.state, &state, CLEANUP_DISCARDING)
            && (state == CLEANUP_DISCARDING || state == CLEANUP_CLAIMING)) {
        nanosleep(&(struct timespec){.tv_nsec = 1000000}, NULL);
        state = CLEANUP_ARMED;
    }
    if (state == CLEANUP_ARMED) remove_work();
    signal(sig, SIG_DFL);
    raise(sig);  /* delivered with the default action once the handler returns */
}

/* Keep an inherited SIG_IGN, as from nohup. */
static void discard_on_interrupt(void) {
    size_t n = N_SIGNALS;
    struct sigaction act;
    memset(&act, 0, sizeof act);
    act.sa_handler = discard_on_signal;
    /* Not interrupted by another of these on its own thread. */
    interrupts(&act.sa_mask);
    for (size_t j = 0; j < n; ++j) {
        struct sigaction old;
        if (sigaction(signals[j], NULL, &old) == 0 && old.sa_handler != SIG_IGN)
            sigaction(signals[j], &act, NULL);
    }
}

static bool may_assign_group(gid_t gid) {
    if (gid == getegid()) return true;
    int n = getgroups(0, NULL);
    if (n <= 0) return false;
    gid_t *groups = util_malloc((size_t)n * sizeof *groups);
    n = getgroups(n, groups);
    bool found = false;
    for (int j = 0; j < n && !found; ++j) found = groups[j] == gid;
    free(groups);
    return found;
}

/* Renaming a new file over this one keeps its owner only when this process owns it. */
static bool own_file(const struct stat *st) {
    return S_ISREG(st->st_mode) && st->st_nlink == 1 && st->st_uid == geteuid();
}

/* The group too, when files in the staging directory already get it. */
static bool replaceable(const struct stat *st, gid_t staged_gid) {
    return own_file(st) && (st->st_gid == staged_gid || may_assign_group(st->st_gid));
}

static char *staged_path(const char *dir, const char *stem, int file) {
    size_t n = strlen(dir) + strlen(stem) + strlen(suffixes[file]) + 2;
    char *path = util_malloc(n);
    snprintf(path, n, "%s/%s%s", dir, stem, suffixes[file]);
    return path;
}

/* Only reruns need a second generation. Keep logs live and the existing
 * direct-write semantics for devices, links, files a rename could not
 * recreate and directories that refuse new entries. The index follows its VCF. */
void run_outputs_stage(run_outputs *out, const par *p) {
    bool replacing = false;
    for (int f = 0; f < RUN_OUTPUT_COUNT; ++f) {
        if (!out->paths[f] || f == RUN_OUTPUT_LOG) continue;
        replacement *r = &out->files[f];
        r->existed = lstat(out->paths[f], &r->prior) == 0;
        if (!r->existed && errno != ENOENT) util_exit("Error opening %s", out->paths[f]);
        if (f != RUN_OUTPUT_TBI && r->existed && own_file(&r->prior)) replacing = true;
    }
    if (!replacing) return;

    size_t len = strlen(p->out) + sizeof ".tmp.XXXXXX";
    out->staging_dir = util_malloc(len);
    snprintf(out->staging_dir, len, "%s.tmp.XXXXXX", p->out);
    /* Main is the only thread: until the handlers are in place, hold back an
     * interrupt that would leave the directory. */
    sigset_t set, mask;
    interrupts(&set);
    pthread_sigmask(SIG_BLOCK, &set, &mask);
    if (!mkdtemp(out->staging_dir)) {
        if (errno != EACCES && errno != EPERM) util_exit("Error staging %s: %s", p->out, strerror(errno));
        /* Direct writes recreate the index and create any missing output after
         * rewriting the others. Unless the directory takes files, refuse those
         * now, before the old files change. */
        bool creates = p->tbi;
        for (int f = 0; f < RUN_OUTPUT_COUNT; ++f)
            creates |= out->paths[f] && f != RUN_OUTPUT_LOG && !out->files[f].existed;
        if (creates) {
            snprintf(out->staging_dir, len, "%s.tmp.XXXXXX", p->out);
            int fd = mkstemp(out->staging_dir);
            if (fd < 0) util_exit("Error staging %s: %s", p->out, strerror(errno));
            close(fd);
            unlink(out->staging_dir);
        }
        free(out->staging_dir);
        out->staging_dir = NULL;
        pthread_sigmask(SIG_SETMASK, &mask, NULL);
        return;
    }
    cleanup.dir = util_strndup(out->staging_dir, len);
    atomic_store(&cleanup.state, CLEANUP_ARMED);
    struct stat dir;
    if (atexit(discard_work) != 0 || stat(out->staging_dir, &dir) != 0) {
        discard_work();
        util_exit("Error staging %s", p->out);
    }
    out->write_index = p->tbi;
    for (int f = 0; f < RUN_OUTPUT_COUNT; ++f) {
        if (!out->paths[f] || f == RUN_OUTPUT_LOG) continue;
        replacement *r = &out->files[f];
        if (f == RUN_OUTPUT_TBI) {
            if (!out->files[RUN_OUTPUT_VCF].work) continue;
            if (r->existed && S_ISDIR(r->prior.st_mode)) util_exit("Error removing %s", out->paths[f]);
        } else if (r->existed) {
            if (!replaceable(&r->prior, dir.st_gid)) continue;
            if (access(out->paths[f], W_OK) != 0) util_exit("Error opening %s", out->paths[f]);
        }
        r->work = staged_path(out->staging_dir, "new", f);
        cleanup.work[f] = util_strndup(r->work, strlen(r->work));
        if (r->existed) r->backup = staged_path(out->staging_dir, "old", f);
    }
    discard_on_interrupt();
    pthread_sigmask(SIG_SETMASK, &mask, NULL);
}

/* Verify all destinations before moving any of them. Move the old index
 * away first and install the new one last. Each successful step is reversible. */
void run_outputs_publish(run_outputs *out) {
    if (!out->staging_dir) return;
    for (int f = 0; f < RUN_OUTPUT_COUNT; ++f) {
        replacement *r = &out->files[f];
        if (!r->work) continue;
        struct stat st;
        bool exists = lstat(out->paths[f], &st) == 0;
        if ((!exists && errno != ENOENT) || exists != r->existed ||
                (exists && (st.st_dev != r->prior.st_dev || st.st_ino != r->prior.st_ino)))
            util_exit("Output changed during run: %s", out->paths[f]);
        if (!exists || !S_ISREG(st.st_mode) || (f == RUN_OUTPUT_TBI && !out->write_index)) continue;
        /* Staging kept only data files whose group a staged file can take. */
        struct stat staged;
        if (stat(r->work, &staged) != 0) util_exit("Error writing %s", out->paths[f]);
        bool regroup = staged.st_gid != st.st_gid && (f != RUN_OUTPUT_TBI || may_assign_group(st.st_gid));
        if ((regroup && chown(r->work, (uid_t)-1, st.st_gid) != 0) || chmod(r->work, st.st_mode & 0777) != 0)
            util_exit("Error writing %s", out->paths[f]);
    }
    static const run_output_file order[] = {RUN_OUTPUT_TBI, RUN_OUTPUT_VCF, RUN_OUTPUT_BGEN,
            RUN_OUTPUT_INFO, RUN_OUTPUT_SAMPLE};
    /* A handler or exit() takes the work files from the armed state, and waits
     * while main holds the claim, so main holds back interrupts until it
     * decides. After an error reported on another thread, main gives the files
     * back and moves nothing. */
    sigset_t set, mask;
    interrupts(&set);
    pthread_sigmask(SIG_BLOCK, &set, &mask);
    int armed = CLEANUP_ARMED;
    bool claimed = atomic_compare_exchange_strong(&cleanup.state, &armed, CLEANUP_CLAIMING);
    bool publish = claimed && !util_exiting();
    if (claimed) atomic_store(&cleanup.state, publish ? CLEANUP_PUBLISHING : CLEANUP_ARMED);
    pthread_sigmask(SIG_SETMASK, &mask, NULL);
    if (!publish) await_end();
    bool saved[RUN_OUTPUT_COUNT] = {false}, installed[RUN_OUTPUT_COUNT] = {false}, restored = true;
    int n = (int)(sizeof order / sizeof *order);
    int f = RUN_OUTPUT_TBI;
    for (int j = 0; j < n; ++j) {
        f = order[j];
        replacement *r = &out->files[f];
        if (!r->work) continue;
        if (r->existed) {
            if (rename(out->paths[f], r->backup) != 0) goto rollback;
            saved[f] = true;
        }
        if (f != RUN_OUTPUT_TBI) {
            if (rename(r->work, out->paths[f]) != 0) goto rollback;
            installed[f] = true;
        }
    }
    f = RUN_OUTPUT_TBI;
    if (out->write_index && out->files[f].work && rename(out->files[f].work, out->paths[f]) != 0) goto rollback;
    for (int j = 0; j < RUN_OUTPUT_COUNT; ++j) {
        if (saved[j] && unlink(out->files[j].backup) != 0)
            util_exit("Error removing previous output %s", out->files[j].backup);
    }
    atomic_store(&cleanup.state, CLEANUP_NONE);
    remove_work();
    return;

rollback:
    for (int j = n - 1; j >= 0; --j) {
        int k = order[j];
        if (saved[k]) {
            if (rename(out->files[k].backup, out->paths[k]) != 0) {
                fprintf(stderr, "Previous output preserved at %s\n", out->files[k].backup);
                restored = false;
            }
        } else if (installed[k] && unlink(out->paths[k]) != 0) {
            fprintf(stderr, "Could not remove new output %s\n", out->paths[k]);
        }
    }
    /* With every old file back, exit() discards the work files as before
     * publication. Otherwise they stay beside the backups. */
    if (restored) atomic_store(&cleanup.state, CLEANUP_ARMED);
    util_exit("Error replacing %s", out->paths[f]);
}

/* Opening without O_TRUNC gives a previously dangling link an inode. Check
 * that inode before either writer can change its contents. A trace seam
 * has no fixed output slot and must be checked against every destination. */
static int open_fd(const run_outputs *out, const char *path, run_output_file self, const char **conflict, struct stat *st) {
    *conflict = NULL;
    int fd = open(path, O_WRONLY | O_CREAT, 0666);
    if (fd < 0) return -1;
    if (fstat(fd, st) != 0) goto fail;
    for (size_t j = 0; j < sizeof out->inputs / sizeof *out->inputs; ++j) {
        if (same_inode(out->inputs[j], st->st_dev, st->st_ino)) {
            *conflict = out->inputs[j];
            goto fail;
        }
    }
    if (S_ISREG(st->st_mode)) {
        for (run_output_file file = 0; file < RUN_OUTPUT_COUNT; ++file) {
            if (file != self && (same_inode(out->paths[file], st->st_dev, st->st_ino) ||
                    same_inode(out->files[file].work, st->st_dev, st->st_ino))) {
                *conflict = out->paths[file];
                goto fail;
            }
        }
    }
    return fd;

fail:
    close(fd);
    return -1;
}

static int truncate_output(int fd, const struct stat *st) {
    if (fd >= 0 && S_ISREG(st->st_mode) && ftruncate(fd, 0) != 0) {
        close(fd);
        return -1;
    }
    return fd;
}

int run_outputs_open_vcf(const run_outputs *out) {
    const char *path = out->paths[RUN_OUTPUT_VCF], *conflict;
    struct stat st;
    int fd = open_fd(out, run_outputs_work_path(out, RUN_OUTPUT_VCF), RUN_OUTPUT_VCF, &conflict, &st);
    if (conflict) util_exit(PROGRAM ": output file %s aliases %s", path, conflict);
    if (fd < 0) util_exit("Error opening %s", path);
    /* Direct writes invalidate the index here. Staged replacements move
     * it aside only when publishing the new VCF. */
    const char *index = out->paths[RUN_OUTPUT_TBI];
    if (!out->files[RUN_OUTPUT_VCF].work && index && unlink(index) != 0 && errno != ENOENT) {
        close(fd);
        util_exit("Error removing %s", index);
    }
    if (truncate_output(fd, &st) < 0) util_exit("Error opening %s", path);
    return fd;
}

static FILE *open_stream(const run_outputs *out, const char *path, run_output_file self, const char **conflict) {
    struct stat st;
    int fd = open_fd(out, path, self, conflict, &st);
    if (truncate_output(fd, &st) < 0) return NULL;
    FILE *fp = fdopen(fd, "wb");
    if (fp == NULL) close(fd);
    return fp;
}

FILE *run_outputs_open_stream(const run_outputs *out, run_output_file file, const char **conflict) {
    return open_stream(out, run_outputs_work_path(out, file), file, conflict);
}

FILE *run_outputs_open_trace(const run_outputs *out, const char *path, const char **conflict) {
    return open_stream(out, path, RUN_OUTPUT_COUNT, conflict);
}

void run_outputs_free(run_outputs *out) {
    for (int f = 0; f < RUN_OUTPUT_COUNT; ++f) {
        free(out->files[f].work);
        free(out->files[f].backup);
        free(out->paths[f]);
    }
    free(out->staging_dir);
    free(out);
}
