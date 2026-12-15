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

/* The middle value, or the mean of the two middle ones; sorts the values. */
static double median_of(double *values, size_t n) {
    qsort(values, n, sizeof *values, smaller_first);
    return n % 2 ? values[n / 2] : (values[n / 2 - 1] + values[n / 2]) / 2;
}

int main(void) {
    uint64_t bl = open_session();
    Json *counts = call(bl, "read_tsv", "[\"data/GSE50499_GEO_Ceman_counts.txt.gz\"]");
    size_t n = jlen(counts);
    printf("genes %zu samples %d\n", n, SAMPLES);

    /* Look at how the counts are spread. */
    /* Most genes have few reads and a few very many. Between samples of one group,
       a count would vary as much as its mean if it were Poisson: the red line. */
    Text oe1 = {0};
    text_printf(&oe1, "[[");
    for (size_t i = 0; i < n; i++) {
        text_printf(&oe1, "%s", i ? ", " : "");
        text_float(&oe1, jnum(jcell(counts, i, "OE.1")));
    }
    text_printf(&oe1, "], {\"bins\": 200, \"theme\": \"ggplot\", \"title\": \"\", \"xlabel\": \"Raw expression counts\","
                      " \"ylabel\": \"Number of genes\", \"width\": 600, \"height\": 400}]");
    Json *histogram = call(bl, "histogram", oe1.data);
    call_on(bl, "save_svg", histogram, ", \"counts.svg\"");
    static const char *CONTROLS[3] = {"IR.1", "IR.2", "IR.3"};
    double *ratios = malloc(n * sizeof *ratios);
    size_t read = 0;
    Text spread = {0};
    text_printf(&spread, "{\"$table\": {\"columns\": [\"gene\", \"mean_counts\", \"variance_counts\"], \"rows\": [");
    for (size_t i = 0; i < n; i++) {
        double mean = 0, variance = 0;
        for (int c = 0; c < 3; c++) mean += jnum(jcell(counts, i, CONTROLS[c]));
        mean /= 3;
        for (int c = 0; c < 3; c++) {
            double d = jnum(jcell(counts, i, CONTROLS[c])) - mean;
            variance += d * d;
        }
        variance /= 2;
        if (mean > 0) ratios[read++] = variance / mean;
        text_printf(&spread, "%s[", i ? ", " : "");
        text_string(&spread, jstr(jcell(counts, i, "ID")));
        text_printf(&spread, ", ");
        text_float(&spread, mean);
        text_printf(&spread, ", ");
        text_float(&spread, variance);
        text_printf(&spread, "]");
    }
    text_printf(&spread, "]}}");
    printf("variance over mean, median of %zu genes: %.2f\n", read, median_of(ratios, read));
    Json *mean_variance = callf(bl, "layered_plot",
        "[%s, {\"x\": \"mean_counts\", \"y\": \"variance_counts\", \"x_scale\": \"log10\", \"y_scale\": \"log10\","
        " \"x_limits\": [1, 1e9], \"y_limits\": [1, 1e9], \"expand\": 0.05, \"x_breaks\": [100, 100000, 100000000],"
        " \"y_breaks\": [100, 100000, 100000000], \"theme\": \"grey\", \"width\": 600, \"height\": 400, \"names\": false,"
        " \"layers\": [{\"geom\": \"point\"}, {\"geom\": \"abline\", \"intercept\": 0, \"slope\": 1, \"color\": \"red\", \"linewidth\": 1.5}]}]",
        spread.data);
    call_on(bl, "save_png", mean_variance, ", \"mean_variance.png\"");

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
    for (size_t i = 0; i < jlen(genes); i++) {
        if (jnil(jcell(genes, i, "gene_dispersion"))) continue; /* no reads */
        kept += jbool(jcell(genes, i, "dispersion_outlier"));
        dispersions[tested++] = jnum(jcell(genes, i, "dispersion"));
    }
    printf("genes with reads: %zu\n", tested);
    printf("kept their own value: %d genes\n", kept);
    printf("typical dispersion: %.4f\n", median_of(dispersions, tested));

    /* Plot the dispersions. */
    /* As DESeq2's plotDispEsts draws them: each gene's own estimate in black, the
       curve in red, the final values in blue, those that kept their own circled. */
    Json *plot = call_on(bl, "dispersion_plot", fit, "");
    call_on(bl, "save_png", plot, ", \"dispersions.png\"");

    /* Save the results. */
    callf(bl, "write_csv", "[%s, \"spread.csv\"]", spread.data);
    callf(bl, "write_csv", "[%s, \"normalized.csv\"]", normalized.data);
    Json *chosen = call_on(bl, "select", genes, ", [\"gene\", \"base_mean\", \"gene_dispersion\", \"trend_dispersion\", \"dispersion\"]");
    call_on(bl, "write_csv", chosen, ", \"dispersions.csv\"");
    printf("saved spread.csv normalized.csv dispersions.csv and the plots\n");
    bl_session_close(bl);
    return 0;
}
