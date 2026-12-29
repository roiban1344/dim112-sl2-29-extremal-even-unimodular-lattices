/* Check that enum-v2 reads target files to the same values as the recorded binary.
 * The recorded binary reads each target line with fscanf("%127s %lld"), n x fscanf("%lf"), n x fscanf("%lld")
 * (2026-10-22-sl29-enum.c, lines 304-306); enum-v2 splits the line into tokens and uses strtod / strtoll.
 * For every target file given, both readings are done and compared bit for bit (keys, radii, tau, t).
 * Build: gcc -O2 -o parse-check parse-check.c        Usage: parse-check <n> <file.tg>...
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>

int main(int argc, char **argv) {
    int n = atoi(argv[1]), bad = 0;
    long long total = 0;
    for (int a = 2; a < argc; a++) {
        FILE *f1 = fopen(argv[a], "r"), *f2 = fopen(argv[a], "r");
        if (!f1 || !f2) { perror(argv[a]); return 2; }
        char key[128], *line = NULL; size_t cap = 0; long long r2, lines = 0;
        double c1[64]; long long t1[64];
        while (fscanf(f1, "%127s %lld", key, &r2) == 2) {
            for (int i = 0; i < n; i++) if (fscanf(f1, "%lf", &c1[i]) != 1) { printf("old reader: tau\n"); return 2; }
            for (int i = 0; i < n; i++) if (fscanf(f1, "%lld", &t1[i]) != 1) { printf("old reader: t\n"); return 2; }
            if (getline(&line, &cap, f2) == -1) { printf("new reader: missing line\n"); return 2; }
            char *sv = NULL, *tok = strtok_r(line, " \t\r\n", &sv), *q;
            int ok = tok && !strcmp(tok, key);
            tok = strtok_r(NULL, " \t\r\n", &sv); ok &= tok && strtoll(tok, &q, 10) == r2 && !*q;
            for (int i = 0; i < n && ok; i++) {
                tok = strtok_r(NULL, " \t\r\n", &sv); errno = 0;
                double v = tok ? strtod(tok, &q) : 0;
                ok &= tok && !*q && !errno && !memcmp(&v, &c1[i], sizeof v);
            }
            for (int i = 0; i < n && ok; i++) {
                tok = strtok_r(NULL, " \t\r\n", &sv);
                ok &= tok && strtoll(tok, &q, 10) == t1[i] && !*q;
            }
            ok &= strtok_r(NULL, " \t\r\n", &sv) == NULL;
            if (!ok) { bad++; printf("MISMATCH %s line %lld\n", argv[a], lines + 1); }
            lines++;
        }
        if (getline(&line, &cap, f2) != -1) { bad++; printf("MISMATCH %s: new reader has more lines\n", argv[a]); }
        printf("%s: %lld lines, readings identical: %s\n", strrchr(argv[a], '/') ? strrchr(argv[a], '/') + 1 : argv[a], lines, bad ? "NO" : "yes");
        total += lines;
        fclose(f1); fclose(f2);
    }
    printf("total %lld lines; %s\n", total, bad ? "SOME MISMATCH" : "ALL IDENTICAL");
    return bad ? 1 : 0;
}
