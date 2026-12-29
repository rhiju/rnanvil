/* MFE fold with Eterna's ligand binding-site bonus, on an UNPATCHED ViennaRNA 2.4 or later:
 * the bonus is a soft constraint on the one interior loop (i,j)->(p,q).
 *
 * usage: vienna_site_sc [-d DANGLES] [-P PARAMFILE]
 * stdin, one job per line:   SEQUENCE [i p j q bonus]      (1-based; bonus in 0.01 kcal/mol)
 * stdout, one line per job:  STRUCTURE ENERGY
 * Build: see README.md in this folder.
 *
 * Compiling with -DVIENNA_SITE_SC_LIB omits main() and leaves just
 * vienna_site_fold(), so the same soft constraint can be linked straight into
 * a program instead of being driven over a pipe. The WebAssembly build needs
 * that: Emscripten has no subprocesses, so engine_v2.hpp calls this directly.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ViennaRNA/model.h>
#include <ViennaRNA/fold_compound.h>
#include <ViennaRNA/mfe.h>
#include <ViennaRNA/constraints/soft.h>
#include <ViennaRNA/params/io.h>

typedef struct { int i, p, j, q, bonus; } site_t;

static int site_cb(int i, int j, int k, int l, unsigned char d, void *data) {
    site_t *s = (site_t *) data;
    if (d == VRNA_DECOMP_PAIR_IL && i == s->i && j == s->j && k == s->p && l == s->q)
        return -s->bonus;
    return 0;
}

/* Fold `seq` and write the MFE structure into `structure` (needs
 * strlen(seq)+1 bytes). A nonzero `bonus` applies Eterna's ligand bonus to the
 * single interior loop closed by (i,j) and (p,q), 1-based. Model details come
 * from the ViennaRNA globals (dangles, temperature), so callers set those the
 * way RNAfold does. Returns the MFE in kcal/mol. */
float vienna_site_fold(const char *seq, char *structure,
                       int i, int p, int j, int q, int bonus) {
    site_t s;
    vrna_md_t md;
    vrna_fold_compound_t *fc;
    float e;

    s.i = i; s.p = p; s.j = j; s.q = q; s.bonus = bonus;
    set_model_details(&md);
    fc = vrna_fold_compound(seq, &md, VRNA_OPTION_MFE);
    if (bonus != 0) {
        vrna_sc_add_data(fc, &s, NULL);
        vrna_sc_add_f(fc, &site_cb);
    }
    e = vrna_mfe(fc, structure);
    vrna_fold_compound_free(fc);
    return e;
}

#ifndef VIENNA_SITE_SC_LIB
int main(int argc, char **argv) {
    static char line[100000], seq[50000];
    if (argc % 2 == 0) { fprintf(stderr, "options take one value each\n"); return 1; }
    for (int a = 1; a + 1 < argc; a += 2) {
        if (!strcmp(argv[a], "-d")) dangles = atoi(argv[a + 1]);     /* the library global */
        else if (!strcmp(argv[a], "-P")) read_parameter_file(argv[a + 1]);
        else { fprintf(stderr, "unknown option %s\n", argv[a]); return 1; }
    }
    while (fgets(line, sizeof line, stdin)) {
        site_t s = {0, 0, 0, 0, 0};
        int n = sscanf(line, "%49999s %d %d %d %d %d", seq, &s.i, &s.p, &s.j, &s.q, &s.bonus);
        if (n < 1) continue;
        if (n != 1 && n != 6) { fprintf(stderr, "bad line: %s", line); return 1; }
        char *structure = (char *) malloc(strlen(seq) + 1);
        float e = vienna_site_fold(seq, structure, s.i, s.p, s.j, s.q,
                                   (n == 6) ? s.bonus : 0);
        printf("%s %.2f\n", structure, e);
        fflush(stdout);
        free(structure);
    }
    return 0;
}
#endif /* VIENNA_SITE_SC_LIB */
