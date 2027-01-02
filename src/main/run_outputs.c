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
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include <htslib/hfile.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>

#include "blbutil/kstring_util.h"
#include "blbutil/utilities.h"

/* Also the preflight order, which determines the first collision reported. */
static const char *const suffixes[RUN_OUTPUT_COUNT] = {
    ".vcf.gz", ".log", ".bgen", ".info", ".sample", ".vcf.gz.tbi", ".vcf.gz.csi"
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

static bool in_bgen_group(run_output_file file) {
    return file == RUN_OUTPUT_BGEN || file == RUN_OUTPUT_INFO || file == RUN_OUTPUT_SAMPLE;
}

static bool is_index(run_output_file file) {
    return file == RUN_OUTPUT_TBI || file == RUN_OUTPUT_CSI;
}

static bool in_place_bgen(const run_outputs *out, run_output_file file) {
    return in_bgen_group(file) && !out->files[file].work;
}

static bool enabled(const par *p, run_output_file file) {
    if (file == RUN_OUTPUT_TBI) return p->tbi;
    if (file == RUN_OUTPUT_CSI) return false;
    if (in_bgen_group(file)) return p->bgen != BGEN_NONE;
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
 * Only a recognizable index needs invalidating when the run does not write it. */
static bool existing_index(const char *path, run_output_file file) {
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
    return fmt.format == (file == RUN_OUTPUT_CSI ? csi : tbi);
}

run_outputs *run_outputs_new(const par *p) {
    struct stat st;
    if (stat(p->out, &st) == 0 && S_ISDIR(st.st_mode))
        util_exit("ERROR: \"out\" parameter cannot be a directory: \"%s\"", p->out);
    run_outputs *out = util_malloc(sizeof *out);
    *out = (run_outputs){.inputs = {p->ref, p->gt, p->map, p->excludesamples, p->excludemarkers, p->ped, p->truth}};
    for (run_output_file file = 0; file < RUN_OUTPUT_COUNT; ++file) {
        if (enabled(p, file)) out->paths[file] = destination(p, file);
        else if (is_index(file)) {
            char *path = destination(p, file);
            if (existing_index(path, file)) out->paths[file] = path;
            else free(path);
        }
    }
    for (run_output_file file = 0; file < RUN_OUTPUT_COUNT; ++file)
        if (out->paths[file]) check_file(out, file);
    /* The index is made by rereading the finished VCF. A directory fails when opened. */
    if (p->tbi && stat(out->paths[RUN_OUTPUT_VCF], &st) == 0 && !S_ISREG(st.st_mode) && !S_ISDIR(st.st_mode))
        util_exit(PROGRAM ": tbi=true cannot index %s, which is not a regular file", out->paths[RUN_OUTPUT_VCF]);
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

/* The files that an early end of the run removes: every staged file, and each
 * BGEN file written in place until its group is complete. The lock decides who
 * takes them: main publishes the staged files, or exit() or the interrupt
 * thread removes them all. Backups survive a failed rollback. */
static struct {
    pthread_mutex_t lock;
    bool armed;            /* from run_outputs_stage until the files are taken, once */
    sigset_t interrupts;   /* blocked on every thread; await_interrupt takes them */
    char *dir;             /* of the staged files, or NULL */
    const char *work[RUN_OUTPUT_COUNT];
} cleanup = {.lock = PTHREAD_MUTEX_INITIALIZER};

/* The caller holds the lock. Main creates staged files without it, so one can
 * appear after its unlink. Main creates each at most once, so the passes end. */
static void remove_work(void) {
    if (!cleanup.armed) return;
    cleanup.armed = false;
    for (int pass = 0; pass <= RUN_OUTPUT_COUNT; ++pass) {
        for (int f = 0; f < RUN_OUTPUT_COUNT; ++f) {
            if (cleanup.work[f]) unlink(cleanup.work[f]);
        }
        if (!cleanup.dir || rmdir(cleanup.dir) == 0 || (errno != ENOTEMPTY && errno != EEXIST)) return;
    }
}

static void discard_work(void) {
    pthread_mutex_lock(&cleanup.lock);
    remove_work();
    pthread_mutex_unlock(&cleanup.lock);
}

/* Keeps the lock, so exit() on another thread cannot end the process first. */
static void *await_interrupt(void *arg) {
    int sig;
    if (sigwait(&cleanup.interrupts, &sig) != 0) return arg;
    pthread_mutex_lock(&cleanup.lock);
    util_exit_silence();   /* main may fail on the files removed here */
    remove_work();
    pthread_sigmask(SIG_UNBLOCK, &cleanup.interrupts, NULL);
    raise(sig);
    _exit(128 + sig);  /* the default action does not end PID 1, as in a container */
}

/* The interrupts that end a batch job, without any inherited as ignored, as from nohup. */
static void hold_interrupts(void) {
    static const int signals[] = {SIGHUP, SIGINT, SIGTERM};
    sigemptyset(&cleanup.interrupts);
    for (size_t j = 0; j < sizeof signals / sizeof *signals; ++j) {
        struct sigaction old;
        if (sigaction(signals[j], NULL, &old) == 0 && old.sa_handler != SIG_IGN)
            sigaddset(&cleanup.interrupts, signals[j]);
    }
    pthread_sigmask(SIG_BLOCK, &cleanup.interrupts, NULL);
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

/* Keep logs live and the existing direct-write semantics for devices, links,
 * files a rename could not recreate and directories that refuse new entries.
 * The index follows its VCF. */
static void stage_files(run_outputs *out, const par *p) {
    size_t len = strlen(p->out) + sizeof ".tmp.XXXXXX";
    out->staging_dir = util_malloc(len);
    snprintf(out->staging_dir, len, "%s.tmp.XXXXXX", p->out);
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
        return;
    }
    cleanup.dir = util_strndup(out->staging_dir, len);
    struct stat dir;
    if (stat(out->staging_dir, &dir) != 0) util_exit("Error staging %s", p->out);
    out->write_index = p->tbi;
    for (int f = 0; f < RUN_OUTPUT_COUNT; ++f) {
        if (!out->paths[f] || f == RUN_OUTPUT_LOG) continue;
        replacement *r = &out->files[f];
        if (is_index(f)) {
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
}

void run_outputs_stage(run_outputs *out, const par *p) {
    bool replacing = false;
    for (int f = 0; f < RUN_OUTPUT_COUNT; ++f) {
        if (!out->paths[f] || f == RUN_OUTPUT_LOG) continue;
        replacement *r = &out->files[f];
        r->existed = lstat(out->paths[f], &r->prior) == 0;
        if (!r->existed && errno != ENOENT) util_exit("Error opening %s", out->paths[f]);
        if (!is_index(f) && r->existed && own_file(&r->prior)) replacing = true;
    }
    /* Only reruns need a second generation, and only a BGEN group is removed without one. */
    if (!replacing && p->bgen == BGEN_NONE) return;

    /* Main is the only thread, so every later thread inherits the mask. */
    hold_interrupts();
    if (atexit(discard_work) != 0) util_exit("Error staging %s", p->out);
    cleanup.armed = true;
    if (replacing) stage_files(out, p);
    pthread_t thread;
    if (pthread_create(&thread, NULL, await_interrupt, NULL) != 0) util_exit("Error staging %s", p->out);
    pthread_detach(thread);
}

/* Move the old indexes away first and install the new one last. Each successful
 * step is reversible. The caller holds the lock. Returns the destination that
 * failed after undoing the moves, or NULL. */
static const char *replace_all(run_outputs *out) {
    static const run_output_file order[] = {RUN_OUTPUT_TBI, RUN_OUTPUT_CSI, RUN_OUTPUT_VCF,
            RUN_OUTPUT_BGEN, RUN_OUTPUT_INFO, RUN_OUTPUT_SAMPLE};
    bool saved[RUN_OUTPUT_COUNT] = {false}, installed[RUN_OUTPUT_COUNT] = {false};
    int n = (int)(sizeof order / sizeof *order);
    int f = RUN_OUTPUT_TBI;
    for (int j = 0; j < n; ++j) {
        f = order[j];
        replacement *r = &out->files[f];
        if (!r->work) continue;
        if (r->existed) {
            if (rename(out->paths[f], r->backup) == 0) saved[f] = true;
            else if (errno == ENOENT || f == RUN_OUTPUT_CSI) r->existed = false;   /* nothing was set aside */
            else goto rollback;
        }
        if (!is_index(f)) {
            if (rename(r->work, out->paths[f]) != 0) goto rollback;
            installed[f] = true;
        }
    }
    f = RUN_OUTPUT_TBI;
    if (out->write_index && out->files[f].work && rename(out->files[f].work, out->paths[f]) != 0) goto rollback;
    return NULL;

rollback:
    for (int j = n - 1; j >= 0; --j) {
        int k = order[j];
        if (saved[k]) {
            if (rename(out->files[k].backup, out->paths[k]) != 0) {
                fprintf(stderr, "Previous output preserved at %s\n", out->files[k].backup);
                cleanup.armed = false;   /* or exit() would discard the new files beside it */
            }
        } else if (installed[k] && unlink(out->paths[k]) != 0) {
            fprintf(stderr, "Could not remove new output %s\n", out->paths[k]);
        }
    }
    return out->paths[f];
}

/* After every new file is in place. Returns a backup that remains, or NULL. */
static const char *remove_backups(run_outputs *out) {
    for (int f = 0; f < RUN_OUTPUT_COUNT; ++f) {
        replacement *r = &out->files[f];
        if (r->work && r->existed && unlink(r->backup) != 0) {
            cleanup.armed = false;
            return r->backup;
        }
    }
    remove_work();
    return NULL;
}

/* Ends the run but keeps its finished files, because another program now owns
 * the destination. */
__attribute__((noreturn)) static void keep_staged(const run_outputs *out, const char *path) {
    pthread_mutex_lock(&cleanup.lock);
    bool keep = cleanup.armed && !util_exiting();
    if (keep) {
        fprintf(stderr, "The new files are in %s\n", out->staging_dir);
        cleanup.armed = false;
    }
    pthread_mutex_unlock(&cleanup.lock);
    if (!keep) for (;;) pause();   /* the thread that reported the error ends the process */
    util_exit("Output changed during run: %s", path);
}

void run_outputs_skip_index(run_outputs *out) {
    out->write_index = false;
}

char *run_outputs_leftover_csi(const run_outputs *out) {
    kstring_t path = {0, 0, NULL};
    util_ksprintf(&path, "%s.csi", out->paths[RUN_OUTPUT_VCF]);
    struct stat st;
    /* tabix stops at a .csi that it cannot read, and existing_index would end the run. */
    if (stat(path.s, &st) == 0 && S_ISREG(st.st_mode)
            && (access(path.s, R_OK) != 0 || existing_index(path.s, RUN_OUTPUT_CSI))) return path.s;
    free(path.s);
    return NULL;
}

/* Verify all destinations before moving any of them. */
void run_outputs_publish(run_outputs *out) {
    if (!out->staging_dir) return;
    for (int f = 0; f < RUN_OUTPUT_COUNT; ++f) {
        replacement *r = &out->files[f];
        if (!r->work) continue;
        struct stat st;
        bool exists = lstat(out->paths[f], &st) == 0;
        bool changed = exists ? !r->existed || st.st_dev != r->prior.st_dev || st.st_ino != r->prior.st_ino
                : errno != ENOENT;
        if (f == RUN_OUTPUT_CSI) {
            /* Another program's file stays. It can have the inode number of a deleted index. */
            if (changed || (exists && st.st_mtime != r->prior.st_mtime)) r->existed = false;
            continue;
        }
        if (changed) keep_staged(out, out->paths[f]);
        if (!r->existed) continue;
        /* An old file that is gone still gives the new one its group and mode. */
        if (!exists) st = r->prior;
        r->existed = exists;
        if (!S_ISREG(st.st_mode) || (f == RUN_OUTPUT_TBI && !out->write_index)) continue;
        /* Staging kept only data files whose group a staged file can take. */
        struct stat staged;
        if (stat(r->work, &staged) != 0) util_exit("Error writing %s", out->paths[f]);
        bool regroup = staged.st_gid != st.st_gid && (f != RUN_OUTPUT_TBI || may_assign_group(st.st_gid));
        if ((regroup && chown(r->work, (uid_t)-1, st.st_gid) != 0) || chmod(r->work, st.st_mode & 0777) != 0)
            util_exit("Error writing %s", out->paths[f]);
    }
    /* An interrupt or exit() on another thread waits here for the publication. */
    pthread_mutex_lock(&cleanup.lock);
    bool publish = cleanup.armed && !util_exiting();
    const char *failed = publish ? replace_all(out) : NULL;
    const char *leftover = publish && !failed ? remove_backups(out) : NULL;
    pthread_mutex_unlock(&cleanup.lock);
    if (!publish) for (;;) pause();   /* the thread that reported the error ends the process */
    if (failed) util_exit("Error replacing %s", failed);
    if (leftover) util_exit("Error removing previous output %s", leftover);
}

/* Creates a BGEN file and records it for removal in one step under the lock:
 * the cleanup could not find a file created just after it ran. O_EXCL fails on
 * an existing FIFO, where a plain open could block and keep the lock. */
static int create_bgen(const char *path, run_output_file file) {
    int fd = -1;
    pthread_mutex_lock(&cleanup.lock);
    if (cleanup.armed) fd = open(path, O_WRONLY | O_CREAT | O_EXCL, 0666);
    else errno = ECANCELED;
    if (fd >= 0) cleanup.work[file] = path;
    pthread_mutex_unlock(&cleanup.lock);
    return fd;
}

void run_outputs_complete_bgen(const run_outputs *out) {
    pthread_mutex_lock(&cleanup.lock);
    for (run_output_file file = 0; file < RUN_OUTPUT_COUNT; ++file)
        if (!out->files[file].work) cleanup.work[file] = NULL;
    pthread_mutex_unlock(&cleanup.lock);
}

/* Opening without O_TRUNC gives a previously dangling link an inode. Check
 * that inode before either writer can change its contents. A trace seam
 * has no fixed output slot and must be checked against every destination. */
static int open_fd(const run_outputs *out, const char *path, run_output_file self, const char **conflict, struct stat *st) {
    *conflict = NULL;
    bool in_place = in_place_bgen(out, self);
    int fd = in_place ? create_bgen(path, self) : -1;
    if (!in_place || (fd < 0 && errno == EEXIST)) fd = open(path, O_WRONLY | O_CREAT, 0666);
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

/* The util_exit message for a file that did not open. conflict is the path it aliases, or NULL. */
static char *open_error(const char *kind, const char *path, const char *conflict) {
    kstring_t error = {0, 0, NULL};
    if (conflict) util_ksprintf(&error, PROGRAM ": %s file %s aliases %s", kind, path, conflict);
    else util_ksprintf(&error, "Error opening %s", path);
    return error.s;
}

static bool truncate_output(int fd, const struct stat *st) {
    return !S_ISREG(st->st_mode) || ftruncate(fd, 0) == 0;
}

/* Empties a BGEN file and records it for removal in one step under the lock, so
 * that the cleanup never removes one that still has its old contents. Returns
 * false if that failed or the cleanup has run. */
static bool truncate_bgen(int fd, const struct stat *st, const char *path, run_output_file file) {
    pthread_mutex_lock(&cleanup.lock);
    bool truncated = cleanup.armed && truncate_output(fd, st);
    if (truncated) cleanup.work[file] = path;
    pthread_mutex_unlock(&cleanup.lock);
    return truncated;
}

int run_outputs_open_vcf(const run_outputs *out) {
    const char *path = out->paths[RUN_OUTPUT_VCF], *conflict;
    struct stat st;
    int fd = open_fd(out, run_outputs_work_path(out, RUN_OUTPUT_VCF), RUN_OUTPUT_VCF, &conflict, &st);
    if (fd < 0) util_exit("%s", open_error("output", path, conflict));
    /* Direct writes invalidate the indexes here. Staged replacements move
     * them aside only when publishing the new VCF. */
    const char *index = out->paths[RUN_OUTPUT_TBI], *csi_index = out->paths[RUN_OUTPUT_CSI];
    if (!out->files[RUN_OUTPUT_VCF].work) {
        if (index && unlink(index) != 0 && errno != ENOENT) {
            close(fd);
            util_exit("Error removing %s", index);
        }
        if (csi_index) unlink(csi_index);   /* run_outputs_leftover_csi reports one that stays */
    }
    if (!truncate_output(fd, &st)) util_exit("Error opening %s", path);
    return fd;
}

static FILE *open_stream(const run_outputs *out, const char *path, run_output_file self, const char **conflict) {
    struct stat st;
    int fd = open_fd(out, path, self, conflict, &st);
    if (fd < 0) return NULL;
    bool truncated = in_place_bgen(out, self) ? truncate_bgen(fd, &st, path, self) : truncate_output(fd, &st);
    FILE *fp = truncated ? fdopen(fd, "wb") : NULL;
    if (fp == NULL) close(fd);
    return fp;
}

FILE *run_outputs_open_stream(const run_outputs *out, run_output_file file) {
    const char *conflict;
    FILE *fp = open_stream(out, run_outputs_work_path(out, file), file, &conflict);
    if (fp == NULL) util_exit("%s", open_error("output", out->paths[file], conflict));
    return fp;
}

FILE *run_outputs_open_trace(const void *arg, const char *path, char **error) {
    const char *conflict;
    FILE *fp = open_stream(arg, path, RUN_OUTPUT_COUNT, &conflict);
    if (fp == NULL) *error = open_error("trace", path, conflict);
    return fp;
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
