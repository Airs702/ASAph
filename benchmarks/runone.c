/* runs one program once: runone SECONDS_LIMIT BYTES_LIMIT STDOUT_FILE STDERR_FILE PROGRAM ARGS...
   prints: wall seconds from just before the start to the exit, peak memory in KB, CPU seconds, wait status (or "timeout").
   A tiny program, because the peak memory of a child starts at the peak of whoever starts it.
   gcc -O2 -o runone runone.c   formal.py and why/turns.py look for it in their own folders */
#define _GNU_SOURCE
#include <errno.h>
#include <fcntl.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>
static volatile sig_atomic_t late;
static pid_t child;
static void stop(int s) { (void)s; late = 1; kill(child, SIGKILL); }
int main(int argc, char **argv) {
    if (argc < 6) return 2;
    int o = open(argv[3], O_WRONLY | O_CREAT | O_TRUNC, 0644), e = open(argv[4], O_WRONLY | O_CREAT | O_TRUNC, 0644);
    struct rlimit m; m.rlim_cur = m.rlim_max = strtoull(argv[2], 0, 10);
    struct sigaction a = {0}; a.sa_handler = stop; sigaction(SIGALRM, &a, 0);
    struct timespec s, t; struct rusage u; int st;
    clock_gettime(CLOCK_MONOTONIC, &s);
    child = fork();
    if (!child) { dup2(o, 1); dup2(e, 2); if (m.rlim_cur) setrlimit(RLIMIT_AS, &m); execv(argv[5], argv + 5); _exit(127); }
    alarm((unsigned)atoi(argv[1]));
    while (wait4(child, &st, 0, &u) < 0 && errno == EINTR) {}
    clock_gettime(CLOCK_MONOTONIC, &t);
    double w = (t.tv_sec - s.tv_sec) + 1e-9 * (t.tv_nsec - s.tv_nsec), c = u.ru_utime.tv_sec + u.ru_stime.tv_sec + 1e-6 * (u.ru_utime.tv_usec + u.ru_stime.tv_usec);
    if (late) printf("%.6f %ld %.4f timeout\n", w, u.ru_maxrss, c); else printf("%.6f %ld %.4f %d\n", w, u.ru_maxrss, c, st);
    return 0;
}
