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
    Json *plot = callf(bl, "pca_plot", "[%s, {\"precomputed\": true, \"color\": \"group\", \"title\": \"Samples\", \"theme\": \"ggplot\", \"palette\": \"ggplot\", \"pc1_variance_percent\": %.17g, \"pc2_variance_percent\": %.17g}]",
                       places.data, jnum(jat(share, 0)) * 100, jnum(jat(share, 1)) * 100);
    call_on(bl, "save_svg", plot, ", \"pca.svg\"");

    /* The third and fourth components, over all genes. */
    /* A difference smaller than the groups can still show on later components. */
    Text all = {0};
    double *column = malloc(n * sizeof *column);
    text_printf(&all, "[[");
    for (int j = 0; j < SAMPLES; j++) {
        for (size_t i = 0; i < n; i++) column[i] = values[i * SAMPLES + j];
        text_printf(&all, j ? ", " : "");
        text_floats(&all, column, n);
    }
    text_printf(&all, "], 4]");
    Json *q = call(bl, "pca", all.data);
    const Json *more = jget(q, "explained_variance_ratio"), *later = jget(q, "scores");
    printf("PC3 %.1f%% PC4 %.1f%%\n", jnum(jat(more, 2)) * 100, jnum(jat(more, 3)) * 100);
    double turn34[2];
    for (int c = 0; c < 2; c++) turn34[c] = jnum(jat(jat(later, 2), c + 2)) < 0 ? -1 : 1;
    Text further = {0};
    text_printf(&further, "{\"$table\": {\"columns\": [\"sample\", \"group\", \"PC3\", \"PC4\"], \"rows\": [");
    for (int i = 0; i < SAMPLES; i++) {
        text_printf(&further, "%s[", i ? ", " : "");
        text_string(&further, NAMES[i]);
        text_printf(&further, ", ");
        text_string(&further, GROUPS[i]);
        for (int c = 0; c < 2; c++) {
            text_printf(&further, ", ");
            text_float(&further, jnum(jat(jat(later, i), c + 2)) * turn34[c]);
        }
        text_printf(&further, "]");
    }
    text_printf(&further, "]}}");
    Json *plot34 = callf(bl, "pca_plot", "[%s, {\"precomputed\": true, \"pc1_col\": \"PC3\", \"pc2_col\": \"PC4\", \"x_label\": \"PC3\", \"y_label\": \"PC4\", \"color\": \"group\", \"title\": \"\", \"theme\": \"ggplot\", \"palette\": \"ggplot\"}]",
                         further.data);
    call_on(bl, "save_svg", plot34, ", \"pca34.svg\"");

    /* How alike is every pair of samples, over all genes? */
    Json *alike = call_on(bl, "cor_matrix", level, "");
    Json *pairs = call_on(bl, "to_table", alike, "");
    double least = INFINITY;
    for (int i = 0; i < SAMPLES; i++)
        for (int j = 0; j < SAMPLES; j++)
            if (i != j && strcmp(GROUPS[i], GROUPS[j]) == 0) least = fmin(least, jnum(jcell(pairs, i, NAMES[j])));
    printf("least alike in a group: %.4f\n", least);
    /* Each sample's group above its column, in pheatmap's colours and order. */
    Text look = {0};
    text_printf(&look, ", {\"order\": \"hierarchical\", \"title\": \"Correlation of the samples\", \"theme\": \"ggplot\", \"row_labels_side\": \"right\", \"column_label_angle\": 90, \"width\": 600, \"height\": 600,"
                       " \"palette\": \"ggplot\", \"annotation_colors\": {\"group\": {\"control\": \"#00d65c\", \"knockdown\": \"#ff9289\", \"overexpression\": \"#82b7ff\"}},"
                       " \"column_annotations\": {\"group\": [");
    for (int i = 0; i < SAMPLES; i++) {
        text_printf(&look, i ? ", " : "");
        text_string(&look, GROUPS[i]);
    }
    text_printf(&look, "]}, ");
    Text red = {0}, blue = {0};
    text_printf(&red, "%s\"colors\": \"rdylbu\", \"border\": \"#999999\"}", look.data);
    Json *heatmap = call_on(bl, "clustered_heatmap", alike, red.data);
    call_on(bl, "save_svg", heatmap, ", \"heatmap.svg\"");
    /* The same in six blues without borders: the colours change how alike the samples look. */
    text_printf(&blue, "%s\"colors\": [\"#eff3ff\", \"#c6dbef\", \"#9ecae1\", \"#6baed6\", \"#3182bd\", \"#08519c\"], \"border\": false}", look.data);
    Json *blues = call_on(bl, "clustered_heatmap", alike, blue.data);
    call_on(bl, "save_svg", blues, ", \"heatmap_blues.svg\"");

    /* Save the results. */
    callf(bl, "write_csv", "[%s, \"pca.csv\"]", places.data);
    callf(bl, "write_csv", "[%s, \"pca34.csv\"]", further.data);
    Json *named = call_on(bl, "rename", pairs, ", \"name\", \"sample\"");
    call_on(bl, "write_csv", named, ", \"correlation.csv\"");
    Json *table = call_on(bl, "rename", genes, ", \"name\", \"gene\"");
    call_on(bl, "write_csv", table, ", \"vst.csv\"");
    printf("saved pca.csv pca34.csv correlation.csv vst.csv pca.svg pca34.svg heatmap.svg heatmap_blues.svg\n");
    bl_session_close(bl);
    return 0;
}
