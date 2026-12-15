/*
 * Are the samples what they say they are? Samples of one group should be alike,
 * and the groups should be the largest difference between them.
 * Counts of study GSE50499: three control samples, two with MOV10 knocked down
 * and three that make too much of it.
 *
 * sample.h and json.h are small helpers of ours: see Setup.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sample.h"

#define SAMPLES 8
static const char *NAMES[SAMPLES] = {"KD.2", "KD.3", "OE.1", "OE.2", "OE.3", "IR.1", "IR.2", "IR.3"};
static const char *GROUPS[SAMPLES] = {"knockdown", "knockdown", "overexpression", "overexpression",
                                      "overexpression", "control", "control", "control"};

static double variance(const double *xs, size_t n) {
    double mean = 0, sum = 0;
    for (size_t i = 0; i < n; i++) mean += xs[i];
    mean /= n;
    for (size_t i = 0; i < n; i++) sum += (xs[i] - mean) * (xs[i] - mean);
    return sum / (n - 1);
}

static const double *spread;
/* The gene that varies more first; of two alike, the one that comes first. */
static int most_first(const void *a, const void *b) {
    size_t i = *(const size_t *)a, j = *(const size_t *)b;
    if (spread[i] != spread[j]) return spread[i] < spread[j] ? 1 : -1;
    return (i > j) - (i < j);
}

int main(void) {
    uint64_t bl = open_session();
    Json *counts = call(bl, "read_tsv", "[\"data/GSE50499_GEO_Ceman_counts.txt.gz\"]");
    printf("genes %zu samples %d\n", jlen(counts), SAMPLES);

    /* Put the counts on a scale where a gene's spread does not grow with its level. */
    Json *level = call_on(bl, "vst", counts, "");
    Json *genes = call_on(bl, "to_table", level, "");
    size_t n = jlen(genes);
    double *values = malloc(n * SAMPLES * sizeof *values);
    for (size_t i = 0; i < n; i++)
        for (int j = 0; j < SAMPLES; j++) values[i * SAMPLES + j] = jnum(jcell(genes, i, NAMES[j]));

    /* The principal components of the 500 genes that vary the most. */
    double *spreads = malloc(n * sizeof *spreads);
    size_t *order = malloc(n * sizeof *order);
    for (size_t i = 0; i < n; i++) {
        spreads[i] = variance(values + i * SAMPLES, SAMPLES);
        order[i] = i;
    }
    spread = spreads;
    qsort(order, n, sizeof *order, most_first);
    Text rows = {0};
    text_printf(&rows, "[[");
    for (int j = 0; j < SAMPLES; j++) {
        double top[500];
        for (int k = 0; k < 500; k++) top[k] = values[order[k] * SAMPLES + j];
        text_printf(&rows, j ? ", " : "");
        text_floats(&rows, top, 500);
    }
    text_printf(&rows, "], 2]");
    Json *p = call(bl, "pca", rows.data);
    const Json *share = jget(p, "explained_variance_ratio"), *scores = jget(p, "scores");
    printf("PC1 %.1f%% PC2 %.1f%%\n", jnum(jat(share, 0)) * 100, jnum(jat(share, 1)) * 100);
    /* The sign of a component means nothing: turn each so that OE.1 is positive. */
    double turn[2], pc[SAMPLES][2];
    for (int c = 0; c < 2; c++) turn[c] = jnum(jat(jat(scores, 2), c)) < 0 ? -1 : 1;
    Text places = {0};
    text_printf(&places, "{\"$table\": {\"columns\": [\"sample\", \"group\", \"PC1\", \"PC2\"], \"rows\": [");
    for (int i = 0; i < SAMPLES; i++) {
        for (int c = 0; c < 2; c++) pc[i][c] = jnum(jat(jat(scores, i), c)) * turn[c];
        printf("%s %s %.2f %.2f\n", NAMES[i], GROUPS[i], pc[i][0], pc[i][1]);
        text_printf(&places, "%s[", i ? ", " : "");
        text_string(&places, NAMES[i]);
        text_printf(&places, ", ");
        text_string(&places, GROUPS[i]);
        text_printf(&places, ", ");
        text_float(&places, pc[i][0]);
        text_printf(&places, ", ");
        text_float(&places, pc[i][1]);
        text_printf(&places, "]");
    }
    text_printf(&places, "]}}");
    Json *plot = callf(bl, "pca_plot", "[%s, {\"precomputed\": true, \"color\": \"group\", \"title\": \"Samples\", \"pc1_variance_percent\": %.17g, \"pc2_variance_percent\": %.17g}]",
                       places.data, jnum(jat(share, 0)) * 100, jnum(jat(share, 1)) * 100);
    call_on(bl, "save_svg", plot, ", \"pca.svg\"");

    /* How alike is every pair of samples, over all genes? */
    Json *alike = call_on(bl, "cor_matrix", level, "");
    Json *pairs = call_on(bl, "to_table", alike, "");
    double least = INFINITY;
    for (int i = 0; i < SAMPLES; i++)
        for (int j = 0; j < SAMPLES; j++)
            if (i != j && strcmp(GROUPS[i], GROUPS[j]) == 0) least = fmin(least, jnum(jcell(pairs, i, NAMES[j])));
    printf("least alike in a group: %.4f\n", least);
    Json *heatmap = call_on(bl, "clustered_heatmap", alike, ", {\"order\": \"hierarchical\", \"title\": \"Correlation of the samples\"}");
    call_on(bl, "save_svg", heatmap, ", \"heatmap.svg\"");

    /* Save the results. */
    callf(bl, "write_csv", "[%s, \"pca.csv\"]", places.data);
    Json *named = call_on(bl, "rename", pairs, ", \"name\", \"sample\"");
    call_on(bl, "write_csv", named, ", \"correlation.csv\"");
    Json *table = call_on(bl, "rename", genes, ", \"name\", \"gene\"");
    call_on(bl, "write_csv", table, ", \"vst.csv\"");
    printf("saved pca.csv correlation.csv vst.csv pca.svg heatmap.svg\n");
    bl_session_close(bl);
    return 0;
}
