/*
 * How alike are the samples? Reads across the whole genome first, then the
 * strength of each sample's peaks.
 * ChIP-seq of H3K27ac in mouse cortex: three normal (WT) samples and three without PRDM16 (cKO).
 *
 * sample.h and json.h are small helpers of ours: see Setup.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sample.h"

#define SAMPLES 6
static const char *NAMES[SAMPLES] = {"cKO_1", "cKO_2", "cKO_3", "WT_1", "WT_2", "WT_3"};
static const char *GENOTYPE[SAMPLES] = {"cKO", "cKO", "cKO", "WT", "WT", "WT"};
static const char *PEAKS[SAMPLES] = {"cKO_H3K27ac_ChIPseq_REP1", "cKO_H3K27ac_ChIPseq_REP2", "cKO_H3K27ac_ChIPseq_REP3",
                                     "WT_H3K27ac_ChIPseq_REP1", "WT_H3K27ac_ChIPseq_REP2", "WT_H3K27ac_ChIPseq_REP3"};

static int by_number(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static double median(const double *xs, size_t n) {
    double *s = malloc(n * sizeof *s);
    memcpy(s, xs, n * sizeof *s);
    qsort(s, n, sizeof *s, by_number);
    double m = n % 2 ? s[n / 2] : (s[n / 2 - 1] + s[n / 2]) / 2;
    free(s);
    return m;
}

static const double *ranking;
/* The larger value first; of two equal, the one that comes first. */
static int larger_first(const void *a, const void *b) {
    size_t i = *(const size_t *)a, j = *(const size_t *)b;
    if (ranking[i] != ranking[j]) return ranking[i] < ranking[j] ? 1 : -1;
    return (i > j) - (i < j);
}

/* Ranks, largest first; values that tie share the mean of their ranks, as R's rank() gives them. */
static double *ranks_down(const double *xs, size_t n) {
    size_t *order = malloc(n * sizeof *order);
    double *ranks = malloc(n * sizeof *ranks);
    for (size_t i = 0; i < n; i++) order[i] = i;
    ranking = xs;
    qsort(order, n, sizeof *order, larger_first);
    for (size_t i = 0; i < n;) {
        size_t j = i;
        while (j + 1 < n && xs[order[j + 1]] == xs[order[i]]) j++;
        for (size_t k = i; k <= j; k++) ranks[order[k]] = (double)(i + j) / 2 + 1;
        i = j + 1;
    }
    free(order);
    return ranks;
}

/* Saves a plot under a name. */
static void save(uint64_t bl, const Json *plot, const char *file) {
    Text name = {0};
    text_printf(&name, ", ");
    text_string(&name, file);
    call_on(bl, "save_svg", plot, name.data);
    text_clear(&name);
}

static double *enrichment[SAMPLES];
static size_t peak_count[SAMPLES];

/* A table of the peaks of the samples whose name starts with prefix (all with ""): reps, enrichment, rank, genotype. */
static void peak_table(Text *t, const char *prefix) {
    text_printf(t, "{\"$table\": {\"columns\": [\"reps\", \"peak_enrichment\", \"peak_rank\", \"genotype\"], \"rows\": [");
    int first = 1;
    for (int s = 0; s < SAMPLES; s++) {
        if (strncmp(PEAKS[s], prefix, strlen(prefix)) != 0) continue;
        double *ranks = ranks_down(enrichment[s], peak_count[s]);
        for (size_t k = 0; k < peak_count[s]; k++) {
            text_printf(t, first ? "[\"%s\", " : ", [\"%s\", ", PEAKS[s]);
            text_float(t, enrichment[s][k]);
            text_printf(t, ", ");
            text_float(t, ranks[k]);
            text_printf(t, ", \"%s\"]", GENOTYPE[s]);
            first = 0;
        }
        free(ranks);
    }
    text_printf(t, "]}}");
}

static void rank_plot(uint64_t bl, const char *prefix, const char *title, const char *file) {
    Text t = {0};
    text_printf(&t, "[");
    peak_table(&t, prefix);
    text_printf(&t, ", {\"x\": \"peak_rank\", \"y\": \"peak_enrichment\", \"color_by\": \"reps\", \"theme\": \"bw\","
                    " \"width\": 700, \"height\": 500, \"title\": \"%s\", \"title_align\": \"center\", \"xlabel\": \"Peak rank\","
                    " \"ylabel\": \"Peak enrichment\", \"legend_title\": \"\", \"vertical_grid\": false, \"horizontal_grid\": false,"
                    " \"layers\": [{\"geom\": \"line\"}, {\"geom\": \"hline\", \"yintercept\": 4, \"linetype\": \"dashed\", \"color\": \"red\"}]}]",
                title);
    save(bl, call(bl, "layered_plot", t.data), file);
    text_clear(&t);
}

int main(void) {
    uint64_t bl = open_session();

    /* Read the reads in bins of the genome. */
    /* deepTools multiBamSummary counted each sample's reads in 10 kb bins; its names keep their quotes. */
    Json *raw = call(bl, "read_tsv", "[\"data/multiBAMsummary_noinput.tab.gz\"]");
    const char *chrom = jstr(jat(jget(jget(raw, "$table"), "columns"), 0));
    size_t bins = jlen(raw);
    Text counts = {0};
    text_printf(&counts, "{\"$table\": {\"columns\": [\"bin\"");
    for (int j = 0; j < SAMPLES; j++) text_printf(&counts, ", \"%s\"", NAMES[j]);
    text_printf(&counts, "], \"rows\": [");
    for (size_t i = 0; i < bins; i++) {
        text_printf(&counts, "%s[\"%s:%.0f\"", i ? ", " : "", jstr(jcell(raw, i, chrom)), jnum(jcell(raw, i, "'start'")));
        for (int j = 0; j < SAMPLES; j++) {
            char quoted[16];
            snprintf(quoted, sizeof quoted, "'%s'", NAMES[j]);
            text_printf(&counts, ", ");
            text_json(&counts, jcell(raw, i, quoted));
        }
        text_printf(&counts, "]");
    }
    text_printf(&counts, "]}}");
    printf("bins %zu samples %d\n", bins, SAMPLES);

    /* Where does each sample sit on the principal components? */
    /* The counts on a scale where a bin's spread does not grow with its level, as DESeq2's vst() makes it. */
    Text args = {0};
    text_printf(&args, "[%s, {\"nsub\": 1000}]", counts.data);
    text_clear(&counts);
    Json *level = call(bl, "vst", args.data);
    text_clear(&args);
    Json *table = call_on(bl, "to_table", level, "");
    Text rows = {0};
    text_printf(&rows, "[[");
    double *column = malloc(bins * sizeof *column);
    for (int j = 0; j < SAMPLES; j++) {
        for (size_t i = 0; i < bins; i++) column[i] = jnum(jcell(table, i, NAMES[j]));
        text_printf(&rows, j ? ", " : "");
        text_floats(&rows, column, bins);
    }
    text_printf(&rows, "], 2]");
    Json *p = call(bl, "pca", rows.data);
    text_clear(&rows);
    const Json *share = jget(p, "explained_variance_ratio"), *scores = jget(p, "scores");
    double pc1 = jnum(jat(share, 0)) * 100, pc2 = jnum(jat(share, 1)) * 100;
    printf("PC1 %.1f%% PC2 %.1f%%\n", pc1, pc2);
    /* The sign of a component means nothing: turn PC1 so that WT_3 is positive, and PC2 so that WT_1 is. */
    double turn[2] = {jnum(jat(jat(scores, 5), 0)) < 0 ? -1 : 1, jnum(jat(jat(scores, 3), 1)) < 0 ? -1 : 1};
    Text places = {0};
    text_printf(&places, "{\"$table\": {\"columns\": [\"sample\", \"genotype\", \"PC1\", \"PC2\"], \"rows\": [");
    for (int i = 0; i < SAMPLES; i++) {
        double x = jnum(jat(jat(scores, i), 0)) * turn[0], y = jnum(jat(jat(scores, i), 1)) * turn[1];
        printf("%s %.2f %.2f\n", NAMES[i], x, y);
        text_printf(&places, "%s[\"%s\", \"%s\", ", i ? ", " : "", NAMES[i], GENOTYPE[i]);
        text_float(&places, x);
        text_printf(&places, ", ");
        text_float(&places, y);
        text_printf(&places, "]");
    }
    text_printf(&places, "]}}");
    Json *pca_plot = callf(bl, "layered_plot",
        "[%s, {\"x\": \"PC1\", \"y\": \"PC2\", \"color_by\": \"genotype\", \"theme\": \"bw\", \"width\": 700, \"height\": 500,"
        " \"xlabel\": \"PC1 (%.0f%% of variance)\", \"ylabel\": \"PC2 (%.0f%% of variance)\","
        " \"x_expand\": [0.3, 0.3], \"axis_size\": 22.9, \"tick_size\": 19.1,"
        " \"layers\": [{\"geom\": \"point\"}, {\"geom\": \"text\", \"label\": \"sample\", \"repel\": true}]}]",
        places.data, round(pc1), round(pc2));
    save(bl, pca_plot, "pca.svg");

    /* How alike is every pair of samples? */
    /* The correlation of the transformed counts over all bins, clustered, with each genotype above its column. */
    Json *alike = call_on(bl, "cor_matrix", level, "");
    Json *pairs = call_on(bl, "to_table", alike, "");
    double least = INFINITY;
    for (int i = 0; i < SAMPLES; i++)
        for (int j = 0; j < SAMPLES; j++)
            if (i != j && !strcmp(GENOTYPE[i], GENOTYPE[j])) least = fmin(least, jnum(jcell(pairs, i, NAMES[j])));
    printf("least alike in a group: %.4f\n", least);
    Json *heatmap = call_on(bl, "clustered_heatmap", alike,
        ", {\"order\": \"hierarchical\", \"title\": \"\", \"theme\": \"ggplot\","
        " \"colors\": [\"#FFFFB2\", \"#FED976\", \"#FEB24C\", \"#FD8D3C\", \"#F03B20\", \"#BD0026\"], \"border\": \"#999999\","
        " \"column_annotations\": {\"genotype\": [\"cKO\", \"cKO\", \"cKO\", \"WT\", \"WT\", \"WT\"]}, \"palette\": \"ggplot\","
        " \"legend_title\": \"\", \"annotation_colors\": {\"genotype\": {\"cKO\": \"#00DAE0\", \"WT\": \"#FF9289\"}},"
        " \"row_labels_side\": \"right\", \"column_label_angle\": 90, \"width\": 700, \"height\": 600}");
    save(bl, heatmap, "heatmap.svg");

    /* How strong are each sample's peaks? */
    /* Each sample's peaks, strongest first: the signal column of the narrowPeak file against its rank. */
    Text strength = {0};
    text_printf(&strength, "[{\"$table\": {\"columns\": [\"sample\", \"genotype\", \"peaks\", \"median_enrichment\", \"above_4\"], \"rows\": [");
    for (int s = 0; s < SAMPLES; s++) {
        Json *peaks = callf(bl, "read_tsv", "[\"data/%s_peaks.narrowPeak.gz\", {\"header\": false}]", PEAKS[s]);
        peak_count[s] = jlen(peaks);
        enrichment[s] = malloc(peak_count[s] * sizeof *enrichment[s]);
        int above = 0;
        for (size_t k = 0; k < peak_count[s]; k++) {
            enrichment[s][k] = jnum(jcell(peaks, k, "col7"));
            above += enrichment[s][k] >= 4;
        }
        double middle = median(enrichment[s], peak_count[s]);
        printf("%s peaks %zu median %.2f at least 4: %d\n", PEAKS[s], peak_count[s], middle, above);
        text_printf(&strength, "%s[\"%s\", \"%s\", %zu, ", s ? ", " : "", PEAKS[s], GENOTYPE[s], peak_count[s]);
        text_float(&strength, middle);
        text_printf(&strength, ", %d]", above);
    }
    text_printf(&strength, "]}}, \"enrichment.csv\"]");
    rank_plot(bl, "WT", "WT samples", "wt_rank.svg");
    rank_plot(bl, "cKO", "cKO samples", "cko_rank.svg");

    /* How are the enrichments spread in each genotype? */
    /* The course's dashed black line is the median of the last file it read, WT replicate 3. */
    double middle = median(enrichment[5], peak_count[5]);
    printf("median line at %.4f\n", middle);
    Text hist = {0};
    text_printf(&hist, "[");
    peak_table(&hist, "");
    text_printf(&hist, ", {\"x\": \"peak_enrichment\", \"fill_by\": \"genotype\", \"theme\": \"bw\", \"width\": 700, \"height\": 500,"
                       " \"title\": \"Histogram of peak enrichment values\", \"title_align\": \"center\", \"xlabel\": \"Peak enrichment\","
                       " \"legend_title\": \"\", \"vertical_grid\": false, \"horizontal_grid\": false,"
                       " \"layers\": [{\"geom\": \"histogram\"}, {\"geom\": \"vline\", \"xintercept\": ");
    text_float(&hist, middle);
    text_printf(&hist, ", \"linetype\": \"dashed\"}, {\"geom\": \"vline\", \"xintercept\": 4, \"linetype\": \"dashed\", \"color\": \"red\"}]}]");
    save(bl, call(bl, "layered_plot", hist.data), "histogram.svg");

    /* Save the results. */
    callf(bl, "write_csv", "[%s, \"pca.csv\"]", places.data);
    call_on(bl, "write_csv", call_on(bl, "rename", pairs, ", \"name\", \"sample\""), ", \"correlation.csv\"");
    call(bl, "write_csv", strength.data);
    call_on(bl, "write_csv", call_on(bl, "rename", table, ", \"name\", \"bin\""), ", \"vst.csv\"");
    printf("saved pca.csv correlation.csv enrichment.csv vst.csv pca.svg heatmap.svg wt_rank.svg cko_rank.svg histogram.svg\n");
    return 0;
}
