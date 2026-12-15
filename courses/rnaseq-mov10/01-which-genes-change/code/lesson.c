/*
 * Which genes change when cells make more, or less, of the protein MOV10?
 * Counts of study GSE50499: three control samples, two with MOV10 knocked down
 * and three that make too much of it.
 *
 * sample.h and json.h are small helpers of ours: see Setup.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "sample.h"

static const char *SAMPLES =
    "{\"$table\": {\"columns\": [\"sample\", \"group\"], \"rows\": ["
    "[\"KD.2\", \"knockdown\"], [\"KD.3\", \"knockdown\"],"
    "[\"OE.1\", \"overexpression\"], [\"OE.2\", \"overexpression\"], [\"OE.3\", \"overexpression\"],"
    "[\"IR.1\", \"control\"], [\"IR.2\", \"control\"], [\"IR.3\", \"control\"]]}}";

typedef struct {
    const char *gene;
    double log2fc, stat;
} Gene;

static int surest_first(const void *a, const void *b) {
    double x = fabs(((const Gene *)a)->stat), y = fabs(((const Gene *)b)->stat);
    return (x < y) - (x > y);
}

/* Prints how many genes change in a group, and the five surest if asked. */
static void report(const Json *test, const char *group, int show_surest) {
    const Json *table = jget(test, "results");
    Gene *genes = malloc(jlen(table) * sizeof *genes);
    size_t n = 0;
    int found = 0, up = 0;
    for (size_t i = 0; i < jlen(table); i++) {
        const Json *padj = jcell(table, i, "padj");
        if (jnil(padj)) continue; /* not tested */
        genes[n] = (Gene){jstr(jcell(table, i, "gene")), jnum(jcell(table, i, "log2fc")), jnum(jcell(table, i, "stat"))};
        if (jnum(padj) < 0.05) {
            found++;
            up += genes[n].log2fc > 0;
        }
        n++;
    }
    if (!show_surest) {
        printf("%s: %d genes change, %d up and %d down\n", group, found, up, found - up);
    } else {
        qsort(genes, n, sizeof *genes, surest_first);
        for (size_t i = 0; i < 5; i++) printf("%s %.3f %.1f\n", genes[i].gene, genes[i].log2fc, genes[i].stat);
    }
    free(genes);
}

int main(void) {
    uint64_t bl = open_session();
    Json *counts = call(bl, "read_tsv", "[\"data/GSE50499_GEO_Ceman_counts.txt.gz\"]");
    printf("genes %zu samples 8\n", jlen(counts));

    /* Compare every group with the control. */
    Json *design = callf(bl, "model_matrix",
                         "[%s, \"~ group\", {\"rows\": \"sample\", \"reference\": {\"group\": \"control\"}}]", SAMPLES);
    char *counts_text = to_wire(counts), *design_text = to_wire(design);
    Json *fit = callf(bl, "nb_fit", "[%s, %s]", counts_text, design_text);
    const Json *factors = jget(fit, "size_factors");
    printf("size factors");
    for (size_t s = 0; s < jlen(factors); s++) printf(" %.4f", jnum(jat(factors, s)));
    printf("\n");

    /* How many genes change in each group? */
    Json *over = call_on(bl, "nb_test", fit, ", \"groupoverexpression\", {\"alpha\": 0.05}");
    Json *down = call_on(bl, "nb_test", fit, ", \"groupknockdown\", {\"alpha\": 0.05}");
    report(over, "overexpression", 0);
    report(down, "knockdown", 0);

    /* Genes that differ between any of the three groups. */
    Json *same = callf(bl, "model_matrix", "[%s, \"~ 1\", {\"rows\": \"sample\"}]", SAMPLES);
    Text rest = {0};
    text_printf(&rest, ", {\"reduced\": ");
    text_json(&rest, same);
    text_printf(&rest, "}, {\"alpha\": 0.05}");
    Json *any = call_on(bl, "nb_test", fit, rest.data);
    printf("any difference: %.0f genes\n", jnum(jget(jget(any, "summary"), "significant")));

    /* The surest changes of the overexpression. */
    printf("gene log2fc stat\n");
    report(over, "overexpression", 1);

    /* Save every gene. */
    call_on(bl, "write_csv", jget(over, "results"), ", \"overexpression.csv\"");
    call_on(bl, "write_csv", jget(down, "results"), ", \"knockdown.csv\"");
    call_on(bl, "write_csv", jget(any, "results"), ", \"any.csv\"");
    printf("saved overexpression.csv knockdown.csv any.csv\n");
    bl_session_close(bl);
    return 0;
}
