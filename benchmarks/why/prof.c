/* A sampling clock for programs that cannot be measured with perf here: preloaded, it notes every PROF_US microseconds (100)
   where the program is, and writes the addresses, relative to the file they are in, when the program ends.
     gcc -O2 -shared -fPIC -o prof.so prof.c -lrt
     PROF_OUT=samples.txt LD_PRELOAD=./prof.so program ...
   Output: one line per sample, "file offset"; the first line tells how long the program ran under the clock.
   For single-threaded programs. The time before main (loading) is not seen. */
#define _GNU_SOURCE
#include <link.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <time.h>
#include <ucontext.h>
#include <unistd.h>
#define CAP (1L << 22)
static unsigned long *at;
static volatile long taken;
static timer_t timer;
static struct timespec begun;
static struct { unsigned long from, to, base; char name[200]; } part[256];
static int parts;
static void tick(int s, siginfo_t *i, void *c) {
    (void)s; (void)i;
    long k = taken;
    if (k < CAP) { at[k] = (unsigned long)((ucontext_t *)c)->uc_mcontext.gregs[REG_RIP]; taken = k + 1; }
}
static int note(struct dl_phdr_info *i, size_t size, void *d) {
    (void)size; (void)d;
    for (int k = 0; k < i->dlpi_phnum && parts < 256; k++)
        if (i->dlpi_phdr[k].p_type == PT_LOAD && (i->dlpi_phdr[k].p_flags & PF_X)) {
            part[parts].base = i->dlpi_addr;
            part[parts].from = i->dlpi_addr + i->dlpi_phdr[k].p_vaddr;
            part[parts].to = part[parts].from + i->dlpi_phdr[k].p_memsz;
            snprintf(part[parts].name, 200, "%s", i->dlpi_name[0] ? i->dlpi_name : "program");
            parts++;
        }
    return 0;
}
__attribute__((constructor)) static void start(void) {
    if (!getenv("PROF_OUT")) return;
    long us = getenv("PROF_US") ? atol(getenv("PROF_US")) : 100;
    at = mmap(0, CAP * sizeof *at, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
    struct sigaction a; memset(&a, 0, sizeof a);
    a.sa_sigaction = tick; a.sa_flags = SA_SIGINFO | SA_RESTART;
    sigaction(SIGPROF, &a, 0);
    struct sigevent e; memset(&e, 0, sizeof e);
    e.sigev_notify = SIGEV_SIGNAL; e.sigev_signo = SIGPROF;
    timer_create(CLOCK_MONOTONIC, &e, &timer);
    struct itimerspec t = {{0, us * 1000}, {0, us * 1000}};
    clock_gettime(CLOCK_MONOTONIC, &begun);
    timer_settime(timer, 0, &t, 0);
}
__attribute__((destructor)) static void stop(void) {
    char *out = getenv("PROF_OUT");
    if (!out || !at) return;
    timer_delete(timer);
    struct timespec now; clock_gettime(CLOCK_MONOTONIC, &now);
    dl_iterate_phdr(note, 0);
    FILE *f = fopen(out, "w");
    if (!f) return;
    fprintf(f, "%.6f %ld\n", (now.tv_sec - begun.tv_sec) + 1e-9 * (now.tv_nsec - begun.tv_nsec), taken);
    for (long k = 0; k < taken; k++) {
        int j = 0;
        while (j < parts && !(at[k] >= part[j].from && at[k] < part[j].to)) j++;
        if (j < parts) fprintf(f, "%s %lx\n", part[j].name, at[k] - part[j].base); else fprintf(f, "? %lx\n", at[k]);
    }
    fclose(f);
}
