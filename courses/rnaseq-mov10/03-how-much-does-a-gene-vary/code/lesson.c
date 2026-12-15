/*
 * How deeply was each sample sequenced, and how much does each gene vary
 * between samples of one group? The model of the first lesson needs both.
 * Counts of study GSE50499: three control samples, two with MOV10 knocked down
 * and three that make too much of it.
 *
 * sample.h and json.h are small helpers of ours: see Setup.
 */
#include <stdio.h>
#include <stdlib.h>

#include "sample.h"

#define SAMPLES 8
static const char *NAMES[SAMPLES] = {"KD.2", "KD.3", "OE.1", "OE.2", "OE.3", "IR.1", "IR.2", "IR.3"};
static const char *DESIGN =
    "{\"$table\": {\"columns\": [\"sample\", \"group\"], \"rows\": ["
    "[\"KD.2\", \"knockdown\"], [\"KD.3\", \"knockdown\"],"
    "[\"OE.1\", \"overexpression\"], [\"OE.2\", \"overexpression\"], [\"OE.3\", \"overexpression\"],"
    "[\"IR.1\", \"control\"], [\"IR.2\", \"control\"], [\"IR.3\", \"control\"]]}}";

static int smaller_first(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

int main(void) {
    uint64_t bl = open_session();
    Json *counts = call(bl, "read_tsv", "[\"data/GSE50499_GEO_Ceman_counts.txt.gz\"]");
    size_t n = jlen(counts);
    printf("genes %zu samples %d\n", n, SAMPLES);

    /* Correct for how deeply each sample was sequenced. */
    Json *factors = call_on(bl, "size_factors", counts, "");
    printf("size factors");
    for (int j = 0; j < SAMPLES; j++) printf(" %.4f", jnum(jat(factors, j)));
    printf("\n");
    double reads[SAMPLES] = {0}, scaled[SAMPLES] = {0};
    Text normalized = {0};
    text_printf(&normalized, "{\"$table\": {\"columns\": [\"gene\"");
    for (int j = 0; j < SAMPLES; j++) {
        text_printf(&normalized, ", ");
        text_string(&normalized, NAMES[j]);
    }
    text_printf(&normalized, "], \"rows\": [");
    for (size_t i = 0; i < n; i++) {
        text_printf(&normalized, "%s[", i ? ", " : "");
        text_string(&normalized, jstr(jcell(counts, i, "ID")));
        for (int j = 0; j < SAMPLES; j++) {
            double x = jnum(jcell(counts, i, NAMES[j])), y = x / jnum(jat(factors, j));
            reads[j] += x;
            scaled[j] += y;
            text_printf(&normalized, ", ");
            text_float(&normalized, y);
        }
        text_printf(&normalized, "]");
    }
    text_printf(&normalized, "]}}");
    printf("reads in millions");
    for (int j = 0; j < SAMPLES; j++) printf(" %.2f", reads[j] / 1000000);
    printf("\nnormalized in millions");
    for (int j = 0; j < SAMPLES; j++) printf(" %.2f", scaled[j] / 1000000);
    printf("\n");

    /* Estimate how much each gene varies. */
    Json *design = callf(bl, "model_matrix",
                         "[%s, \"~ group\", {\"rows\": \"sample\", \"reference\": {\"group\": \"control\"}}]", DESIGN);
    char *counts_text = to_wire(counts), *design_text = to_wire(design);
    Json *fit = callf(bl, "nb_fit", "[%s, %s]", counts_text, design_text);
    const Json *genes = jget(fit, "genes");
    double *dispersions = malloc(jlen(genes) * sizeof *dispersions);
    size_t tested = 0;
    int kept = 0;
    Text points = {0};
    text_printf(&points, "{\"$table\": {\"columns\": [\"gene\", \"mean\", \"dispersion\", \"estimate\"], \"rows\": [");
    static const char *COLUMNS[3] = {"gene_dispersion", "trend_dispersion", "dispersion"};
    static const char *LABELS[3] = {"gene's own", "curve", "final"};
    for (size_t i = 0; i < jlen(genes); i++) {
        if (jnil(jcell(genes, i, "gene_dispersion"))) continue; /* no reads */
        kept += jbool(jcell(genes, i, "dispersion_outlier"));
        for (int e = 0; e < 3; e++) {
            text_printf(&points, "%s[", tested || e ? ", " : "");
            text_string(&points, jstr(jcell(genes, i, "gene")));
            text_printf(&points, ", ");
            text_float(&points, jnum(jcell(genes, i, "base_mean")));
            text_printf(&points, ", ");
            text_float(&points, jnum(jcell(genes, i, COLUMNS[e])));
            text_printf(&points, ", ");
            text_string(&points, LABELS[e]);
            text_printf(&points, "]");
        }
        dispersions[tested++] = jnum(jcell(genes, i, "dispersion"));
    }
    text_printf(&points, "]}}");
    printf("genes with reads: %zu\n", tested);
    printf("kept their own value: %d genes\n", kept);
    qsort(dispersions, tested, sizeof *dispersions, smaller_first);
    size_t m = tested / 2;
    printf("typical dispersion: %.4f\n", tested % 2 ? dispersions[m] : (dispersions[m - 1] + dispersions[m]) / 2);

    /* Plot the dispersions. */
    Json *plot = callf(bl, "layered_plot",
                       "[%s, {\"x\": \"mean\", \"y\": \"dispersion\", \"color_by\": \"estimate\", \"x_scale\": \"log10\","
                       " \"y_scale\": \"log10\", \"layers\": [{\"geom\": \"point\", \"alpha\": 0.3}],"
                       " \"title\": \"Dispersion of each gene\"}]",
                       points.data);
    call_on(bl, "save_png", plot, ", \"dispersions.png\"");

    /* Save the results. */
    callf(bl, "write_csv", "[%s, \"normalized.csv\"]", normalized.data);
    Json *chosen = call_on(bl, "select", genes, ", [\"gene\", \"base_mean\", \"gene_dispersion\", \"trend_dispersion\", \"dispersion\"]");
    call_on(bl, "write_csv", chosen, ", \"dispersions.csv\"");
    printf("saved normalized.csv dispersions.csv and the plot\n");
    bl_session_close(bl);
    return 0;
}
