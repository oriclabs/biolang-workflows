/*
 * Are the samples alike? Read counts of mouse cerebellum, before and 4 and 8
 * days after influenza infection, looked at before any test.
 * Study GSE96870: 22 samples, female and male mice at day 0, 4 and 8.
 *
 * sample.h and json.h are small helpers of ours: see Setup.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sample.h"

#define N 22
#define TOP 500
static const char *GROUPS[6] = {"Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8"};
static const char *LETTERS[6] = {"sampleA", "sampleB", "sampleC", "sampleD", "sampleE", "sampleF"};
static const int SHUFFLE[N] = {9, 4, 7, 1, 2, 22, 12, 3, 18, 10, 6, 21, 17, 20, 19, 13, 14, 5, 11, 16, 8, 15};

static char names[N][32], sexes[N][16], times[N][16], groups[N][32], labels[N][48];
static const char *name_p[N], *sex_p[N], *time_p[N], *group_p[N], *label_p[N];
static double lib[N];

static int by_number(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static double mean(const double *xs, size_t n) {
    double s = 0;
    for (size_t i = 0; i < n; i++) s += xs[i];
    return s / n;
}

static double variance(const double *xs, size_t n) {
    double m = mean(xs, n), s = 0;
    for (size_t i = 0; i < n; i++) s += (xs[i] - m) * (xs[i] - m);
    return s / (n - 1);
}

static double median(const double *xs, size_t n) {
    double *s = malloc(n * sizeof *s);
    memcpy(s, xs, n * sizeof *s);
    qsort(s, n, sizeof *s, by_number);
    double m = n % 2 ? s[n / 2] : (s[n / 2 - 1] + s[n / 2]) / 2;
    free(s);
    return m;
}

/* R's quantile, type 7, of values already sorted. */
static double quantile(const double *sorted, size_t n, double p) {
    double h = (n - 1) * p;
    size_t lo = (size_t)floor(h), hi = lo + 1 < n ? lo + 1 : n - 1;
    return sorted[lo] + (h - lo) * (sorted[hi] - sorted[lo]);
}

static const double *ranking;
static int ranking_sign;
/* By the ranking (rising when ranking_sign is 1, falling when -1); of two equal, the one that comes first. */
static int by_ranking(const void *a, const void *b) {
    size_t i = *(const size_t *)a, j = *(const size_t *)b;
    if (ranking[i] != ranking[j]) return ranking[i] < ranking[j] ? -ranking_sign : ranking_sign;
    return (i > j) - (i < j);
}

static size_t *ordered(const double *key, size_t n, int sign) {
    size_t *order = malloc(n * sizeof *order);
    for (size_t i = 0; i < n; i++) order[i] = i;
    ranking = key;
    ranking_sign = sign;
    qsort(order, n, sizeof *order, by_ranking);
    return order;
}

/* A cell as text, whether the file held text or a number. */
static void cell_text(const Json *v, char *out, size_t n) {
    if (*jstr(v)) snprintf(out, n, "%s", jstr(v));
    else snprintf(out, n, "%.0f", jnum(v));
}

static const Json *rows_of(const Json *table) { return jget(jget(table, "$table"), "rows"); }

/* Saves a plot under a name. */
static void save(uint64_t bl, const Json *plot, const char *file) {
    Text name = {0};
    text_printf(&name, ", ");
    text_string(&name, file);
    call_on(bl, "save_svg", plot, name.data);
    text_clear(&name);
}

/* Rows of genes (n of them, N values each) turned into rows of samples, as wire JSON. */
static void sample_rows(Text *t, const double *genes, const size_t *pick, size_t n) {
    double *column = malloc(n * sizeof *column);
    text_printf(t, "[");
    for (int j = 0; j < N; j++) {
        for (size_t k = 0; k < n; k++) column[k] = genes[(pick ? pick[k] : k) * N + j];
        text_printf(t, j ? ", " : "");
        text_floats(t, column, n);
    }
    text_printf(t, "]");
    free(column);
}

/* meanSdPlot of vsn: each gene's standard deviation over the samples against
 * its mean, counted in hexagons, with the running median in red. */
static void mean_sd(uint64_t bl, const double *genes, size_t n, const char *file) {
    double *means = malloc(n * sizeof *means), *sds = malloc(n * sizeof *sds);
    Text t = {0};
    text_printf(&t, "[{\"$table\": {\"columns\": [\"mean\", \"sd\"], \"rows\": [");
    for (size_t i = 0; i < n; i++) {
        means[i] = mean(genes + i * N, N);
        sds[i] = sqrt(variance(genes + i * N, N));
        text_printf(&t, i ? ", [" : "[");
        text_float(&t, means[i]);
        text_printf(&t, ", ");
        text_float(&t, sds[i]);
        text_printf(&t, "]");
    }
    /* The running median: genes ranked by mean, the median sd in windows of
     * a tenth of them, every fortieth. */
    size_t *order = ordered(means, n, 1);
    double *sorted = malloc(n * sizeof *sorted), *window = malloc(n * sizeof *window);
    double line_mean[39], line_sd[39];
    for (size_t k = 0; k < n; k++) sorted[k] = means[order[k]];
    for (int i = 1; i < 40; i++) {
        double mid = i * 0.025;
        size_t w = 0;
        for (size_t k = 0; k < n; k++)
            if (fabs((double)(k + 1) / n - mid) <= 0.05) window[w++] = sds[order[k]];
        line_mean[i - 1] = quantile(sorted, n, mid);
        line_sd[i - 1] = median(window, w);
    }
    text_printf(&t, "]}}, {\"x\": \"mean\", \"y\": \"sd\", \"fill_scale\": \"log\", \"width\": 700, \"height\": 700,"
                    " \"layers\": [{\"geom\": \"hex\", \"bins\": 50}, {\"geom\": \"line\", \"color\": \"red\", \"data\": {\"mean\": ");
    text_floats(&t, line_mean, 39);
    text_printf(&t, ", \"sd\": ");
    text_floats(&t, line_sd, 39);
    text_printf(&t, "}}]}]");
    save(bl, call(bl, "layered_plot", t.data), file);
    text_clear(&t);
    free(means), free(sds), free(order), free(sorted), free(window);
}

/* PCA of the 500 genes whose levels vary most, centred, as DESeq2's plotPCA. */
static Json *top_pca(uint64_t bl, const double *genes, size_t n) {
    double *spread = malloc(n * sizeof *spread);
    for (size_t i = 0; i < n; i++) spread[i] = variance(genes + i * N, N);
    size_t *order = ordered(spread, n, -1);
    Text t = {0};
    text_printf(&t, "[");
    sample_rows(&t, genes, order, TOP);
    text_printf(&t, ", 2]");
    Json *p = call(bl, "pca", t.data);
    text_clear(&t);
    free(spread), free(order);
    return p;
}

/* A component's sign means nothing: turn each so Female_Day0_9 lies below and left, as in the course. */
static void places_of(const Json *p, int first, double places[N][2]) {
    const Json *scores = jget(p, "scores");
    for (int c = 0; c < 2; c++) {
        double turn = jnum(jat(jat(scores, first), c)) > 0 ? -1 : 1;
        for (int i = 0; i < N; i++) places[i][c] = jnum(jat(jat(scores, i), c)) * turn;
    }
}

/* The PCA plot of the samples at their places, with more options in extra. */
static void pca_plot(uint64_t bl, double places[N][2], const char *const *days, const char *const *who,
                     const Json *p, const char *extra, const char *file) {
    const Json *share = jget(p, "explained_variance_ratio");
    Text t = {0};
    text_printf(&t, "[{\"$table\": {\"columns\": [\"sample\", \"sex\", \"time\", \"libSize\", \"PC1\", \"PC2\"], \"rows\": [");
    for (int i = 0; i < N; i++) {
        text_printf(&t, i ? ", [" : "[");
        text_string(&t, who[i]);
        text_printf(&t, ", \"%s\", \"%s\", ", sexes[i], days[i]);
        text_float(&t, lib[i] / 1000000);
        text_printf(&t, ", ");
        text_float(&t, places[i][0]);
        text_printf(&t, ", ");
        text_float(&t, places[i][1]);
        text_printf(&t, "]");
    }
    text_printf(&t, "]}}, {\"x\": \"PC1\", \"y\": \"PC2\", \"xlabel\": \"PC1: %.0f%% variance\", \"ylabel\": \"PC2: %.0f%% variance\","
                    " \"theme\": \"minimal\", \"minor_grid\": true, \"coord_fixed\": true, \"width\": 700, \"height\": 700,"
                    " \"layers\": [{\"geom\": \"point\", \"size\": 5}], %s}]",
                round(jnum(jat(share, 0)) * 100), round(jnum(jat(share, 1)) * 100), extra);
    save(bl, call(bl, "layered_plot", t.data), file);
    text_clear(&t);
}

typedef struct {
    const char *gene, *gbkey;
    size_t at;
} Kind;

static int by_gene(const void *a, const void *b) {
    const Kind *x = a, *y = b;
    int c = strcmp(x->gene, y->gene);
    return c ? c : (x->at > y->at) - (x->at < y->at);
}

static int by_text(const void *a, const void *b) { return strcmp(*(const char *const *)a, *(const char *const *)b); }

int main(void) {
    uint64_t bl = open_session();
    Json *counts_all = call(bl, "read_csv", "[\"data/GSE96870_counts_cerebellum.csv.gz\"]");
    Json *sample_table = call(bl, "read_csv", "[\"data/GSE96870_coldata_cerebellum.csv\"]");
    Json *genes_info = call(bl, "read_tsv", "[\"data/GSE96870_rowranges.tsv.gz\"]");
    size_t all_genes = jlen(counts_all);
    printf("genes %zu samples %zu\n", all_genes, jlen(sample_table));

    /* Put the samples in order and name them. */
    /* The course orders them by group, female before male, day 0 to day 8, and
     * names each by sex, day and mouse. */
    int placed = 0;
    for (int g = 0; g < 6; g++) {
        for (size_t r = 0; r < jlen(sample_table); r++) {
            char sex[16], day[16], group[32];
            cell_text(jcell(sample_table, r, "sex"), sex, sizeof sex);
            cell_text(jcell(sample_table, r, "time"), day, sizeof day);
            snprintf(group, sizeof group, "%s_%s", sex, day);
            if (strcmp(group, GROUPS[g])) continue;
            char mouse[16];
            cell_text(jcell(sample_table, r, "mouse"), mouse, sizeof mouse);
            cell_text(jcell(sample_table, r, "sample"), names[placed], sizeof names[placed]);
            snprintf(sexes[placed], sizeof sexes[placed], "%s", sex);
            snprintf(times[placed], sizeof times[placed], "%s", day);
            snprintf(groups[placed], sizeof groups[placed], "%s", group);
            snprintf(labels[placed], sizeof labels[placed], "%s_%s", group, mouse);
            placed++;
        }
    }
    int every = 1;
    int at[N];
    for (int j = 0; j < N; j++) {
        name_p[j] = names[j], sex_p[j] = sexes[j], time_p[j] = times[j], group_p[j] = groups[j], label_p[j] = labels[j];
        at[j] = jcol(counts_all, names[j]);
        every &= at[j] >= 0;
    }
    printf("every sample has counts: %s\n", every ? "true" : "false");

    /* Leave out genes with too few reads. */
    /* A gene needs more than 5 reads over all 22 samples. */
    const Json *all_rows = rows_of(counts_all);
    int gene_at = jcol(counts_all, "gene");
    double *reads = malloc(all_genes * N * sizeof *reads);
    const char **gene_names = malloc(all_genes * sizeof *gene_names);
    size_t kept = 0, over10 = 0, over20 = 0;
    for (size_t i = 0; i < all_genes; i++) {
        const Json *row = jat(all_rows, i);
        double total = 0;
        for (int j = 0; j < N; j++) total += reads[kept * N + j] = jnum(jat(row, at[j]));
        over10 += total > 10;
        over20 += total > 20;
        if (total > 5) gene_names[kept++] = jstr(jat(row, gene_at));
    }
    printf("genes with more than 5 reads: %zu\n", kept);
    printf("more than 10: %zu, more than 20: %zu\n", over10, over20);
    /* The kind of each kept gene, from the first line that names it. */
    size_t info_n = jlen(genes_info);
    Kind *info = malloc(info_n * sizeof *info);
    for (size_t i = 0; i < info_n; i++)
        info[i] = (Kind){jstr(jcell(genes_info, i, "gene")), jstr(jcell(genes_info, i, "gbkey")), i};
    qsort(info, info_n, sizeof *info, by_gene);
    const char **found = malloc(kept * sizeof *found);
    size_t found_n = 0;
    for (size_t g = 0; g < kept; g++) {
        size_t lo = 0, hi = info_n;
        while (lo < hi) {
            size_t mid = (lo + hi) / 2;
            if (strcmp(info[mid].gene, gene_names[g]) < 0) lo = mid + 1;
            else hi = mid;
        }
        if (lo < info_n && !strcmp(info[lo].gene, gene_names[g])) found[found_n++] = info[lo].gbkey;
    }
    qsort(found, found_n, sizeof *found, by_text);
    const char *kinds[64];
    long long kind_count[64];
    int kinds_n = 0;
    for (size_t k = 0; k < found_n; k++) {
        if (!kinds_n || strcmp(kinds[kinds_n - 1], found[k])) kinds[kinds_n] = found[k], kind_count[kinds_n++] = 0;
        kind_count[kinds_n - 1]++;
    }
    for (int k = 0; k < kinds_n; k++) printf("  %s: %lld\n", kinds[k], kind_count[k]);
    Text counts = {0};
    text_printf(&counts, "{\"$table\": {\"columns\": [\"gene\"");
    for (int j = 0; j < N; j++) text_printf(&counts, ", \"%s\"", names[j]);
    text_printf(&counts, "], \"rows\": [");
    for (size_t g = 0; g < kept; g++) {
        text_printf(&counts, g ? ", [" : "[");
        text_string(&counts, gene_names[g]);
        for (int j = 0; j < N; j++) text_printf(&counts, ", %.0f", reads[g * N + j]);
        text_printf(&counts, "]");
    }
    text_printf(&counts, "]}}");

    /* Compare the library sizes. */
    /* The reads counted in each sample, in millions, coloured by group. */
    double low = INFINITY, high = 0;
    for (int j = 0; j < N; j++) {
        for (size_t g = 0; g < kept; g++) lib[j] += reads[g * N + j];
        low = fmin(low, lib[j]), high = fmax(high, lib[j]);
    }
    Text t = {0};
    text_printf(&t, "[{\"$table\": {\"columns\": [\"Label\", \"Group\", \"libSize\"], \"rows\": [");
    for (int j = 0; j < N; j++) {
        text_printf(&t, "%s[\"%s\", \"%s\", ", j ? ", " : "", labels[j], groups[j]);
        text_float(&t, lib[j] / 1000000);
        text_printf(&t, "]");
    }
    text_printf(&t, "]}}, {\"x\": \"Label\", \"y\": \"libSize\", \"fill_by\": \"Group\", \"x_levels\": ");
    text_strings(&t, label_p, N);
    text_printf(&t, ", \"color_levels\": ");
    text_strings(&t, GROUPS, 6);
    text_printf(&t, ", \"legend_title\": \"Group\", \"layers\": [{\"geom\": \"col\"}], \"theme\": \"bw\", \"xlabel\": \"Sample\","
                    " \"ylabel\": \"Total count in millions\", \"x_tick_angle\": 45, \"x_tick_hjust\": 1, \"x_tick_vjust\": 1,"
                    " \"width\": 700, \"height\": 700}]");
    save(bl, call(bl, "layered_plot", t.data), "lib_size.svg");
    text_clear(&t);
    printf("library sizes from %.1f to %.1f million\n", low / 1000000, high / 1000000);

    /* Work out the size factors. */
    /* DESeq2's median of ratios: each sample against the geometric mean of every gene. */
    text_printf(&t, "[%s]", counts.data);
    Json *sized = call(bl, "size_factors", t.data);
    text_clear(&t);
    double factors[N];
    printf("size factors");
    for (int j = 0; j < N; j++) printf(" %.4f", factors[j] = jnum(jat(sized, j)));
    printf("\n");
    text_printf(&t, "[{\"$table\": {\"columns\": [\"Group\", \"libSize\", \"sizeFactor\"], \"rows\": [");
    for (int j = 0; j < N; j++) {
        text_printf(&t, "%s[\"%s\", ", j ? ", " : "", groups[j]);
        text_float(&t, lib[j]);
        text_printf(&t, ", ");
        text_float(&t, factors[j]);
        text_printf(&t, "]");
    }
    text_printf(&t, "]}}, {\"x\": \"libSize\", \"y\": \"sizeFactor\", \"color_by\": \"Group\", \"color_levels\": ");
    text_strings(&t, GROUPS, 6);
    text_printf(&t, ", \"layers\": [{\"geom\": \"point\", \"size\": 5}], \"theme\": \"bw\", \"minor_grid\": true,"
                    " \"xlabel\": \"Library size\", \"ylabel\": \"Size factor\", \"width\": 700, \"height\": 700}]");
    save(bl, call(bl, "layered_plot", t.data), "size_factors.svg");
    text_clear(&t);

    /* See how the spread grows with the mean. */
    mean_sd(bl, reads, kept, "mean_sd_raw.svg");
    /* The variance stabilising transformation evens the spread out, as DESeq2's
     * vst() with its 1000 spread genes. */
    text_printf(&t, "[%s, {\"nsub\": 1000}]", counts.data);
    Json *level_table = call_on(bl, "to_table", call(bl, "vst", t.data), "");
    text_clear(&t);
    text_clear(&counts);
    double *level = malloc(kept * N * sizeof *level);
    const Json *level_rows = rows_of(level_table);
    int level_at[N];
    for (int j = 0; j < N; j++) level_at[j] = jcol(level_table, names[j]);
    for (size_t g = 0; g < kept; g++)
        for (int j = 0; j < N; j++) level[g * N + j] = jnum(jat(jat(level_rows, g), level_at[j]));
    mean_sd(bl, level, kept, "mean_sd_vst.svg");

    /* Measure how far apart the samples are. */
    /* Euclidean distances between the samples' transformed levels, clustered. */
    text_printf(&t, "[");
    sample_rows(&t, level, NULL, kept);
    text_printf(&t, "]");
    Json *apart = call_on(bl, "dist_matrix", call(bl, "matrix", t.data), ", \"euclidean\"");
    text_clear(&t);
    text_printf(&t, ", {\"order\": \"hierarchical\", \"distance\": \"given\", \"linkage\": \"complete\", \"style\": \"complexheatmap\","
                    " \"row_labels\": ");
    text_strings(&t, label_p, N);
    text_printf(&t, ", \"col_labels\": ");
    text_strings(&t, label_p, N);
    text_printf(&t, ", \"colors\": [\"#F7FBFF\", \"#DEEBF7\", \"#C6DBEF\", \"#9ECAE1\", \"#6BAED6\", \"#4292C6\", \"#2171B5\","
                    " \"#08519C\", \"#08306B\"], \"legend_title\": \"Euclidean\\ndistance\", \"column_annotations\": {\"sex\": ");
    text_strings(&t, sex_p, N);
    text_printf(&t, ", \"time\": ");
    text_strings(&t, time_p, N);
    text_printf(&t, "}, \"annotation_order\": [\"sex\", \"time\"], \"annotation_side\": \"bottom\","
                    " \"annotation_colors\": {\"sex\": {\"Female\": \"red\", \"Male\": \"blue\"},"
                    " \"time\": {\"Day0\": \"yellow\", \"Day4\": \"forestgreen\", \"Day8\": \"#A020F0\"}},"
                    " \"width\": 700, \"height\": 700}");
    save(bl, call_on(bl, "clustered_heatmap", apart, t.data), "distances.svg");
    text_clear(&t);
    const Json *d = rows_of(call_on(bl, "to_table", apart, ""));
    int same_group = 0;
    for (int i = 0; i < N; i++) {
        int nearest = -1;
        for (int j = 0; j < N; j++)
            if (j != i && (nearest < 0 || jnum(jat(jat(d, i), j)) < jnum(jat(jat(d, i), nearest)))) nearest = j;
        same_group += !strcmp(groups[i], groups[nearest]);
    }
    printf("samples whose nearest is of their own group: %d of %d\n", same_group, N);

    /* Find the main directions of variation. */
    int first = 0;
    while (strcmp(labels[first], "Female_Day0_9")) first++;
    Json *p = top_pca(bl, level, kept);
    const Json *share = jget(p, "explained_variance_ratio");
    printf("PC1 %.1f%% PC2 %.1f%% of the variance\n", jnum(jat(share, 0)) * 100, jnum(jat(share, 1)) * 100);
    double places[N][2];
    places_of(p, first, places);
    pca_plot(bl, places, time_p, name_p, p,
             "\"color_by\": \"sex\", \"shape_by\": \"time\", \"palette\": {\"Male\": \"blue\", \"Female\": \"red\"}", "pca.svg");
    /* The exercise: the groups renamed sampleA to sampleF and the days shuffled,
     * as if each "sample" were one donor measured at several times. */
    const char *donors[N], *shuffled[N];
    for (int i = 0; i < N; i++) {
        int g = 0;
        while (strcmp(GROUPS[g], groups[i])) g++;
        donors[i] = LETTERS[g];
        shuffled[i] = times[SHUFFLE[i] - 1];
    }
    pca_plot(bl, places, shuffled, donors, p, "\"color_by\": \"sample\", \"shape_by\": \"time\"", "pca_exercise.svg");

    /* Colour the samples by library size. */
    /* On the transformed levels the library size does not line up with the
     * components; on the raw counts it is the first one. */
    const char *by_size = "\"color_by\": \"libSize\", \"palette\": \"viridis\", \"legend_title\": \"Total count in millions\"";
    pca_plot(bl, places, time_p, name_p, p, by_size, "pca_lib.svg");
    Json *raw = top_pca(bl, reads, kept);
    const Json *raw_share = jget(raw, "explained_variance_ratio");
    printf("raw counts: PC1 %.1f%% PC2 %.1f%%\n", jnum(jat(raw_share, 0)) * 100, jnum(jat(raw_share, 1)) * 100);
    double raw_places[N][2];
    places_of(raw, first, raw_places);
    pca_plot(bl, raw_places, time_p, name_p, raw, by_size, "pca_lib_counts.svg");

    /* Save the results. */
    text_printf(&t, "[{\"$table\": {\"columns\": [\"sample\", \"label\", \"group\", \"lib_size_millions\", \"size_factor\","
                    " \"PC1\", \"PC2\"], \"rows\": [");
    for (int i = 0; i < N; i++) {
        text_printf(&t, "%s[\"%s\", \"%s\", \"%s\", ", i ? ", " : "", names[i], labels[i], groups[i]);
        double values[4] = {lib[i] / 1000000, factors[i], places[i][0], places[i][1]};
        for (int k = 0; k < 4; k++) {
            text_float(&t, values[k]);
            text_printf(&t, k < 3 ? ", " : "]");
        }
    }
    text_printf(&t, "]}}, \"samples.csv\"]");
    call(bl, "write_csv", t.data);
    text_clear(&t);
    text_printf(&t, "[{\"$table\": {\"columns\": [\"gbkey\", \"genes\"], \"rows\": [");
    for (int k = 0; k < kinds_n; k++) {
        text_printf(&t, k ? ", [" : "[");
        text_string(&t, kinds[k]);
        text_printf(&t, ", %lld]", kind_count[k]);
    }
    text_printf(&t, "]}}, \"gene_types.csv\"]");
    call(bl, "write_csv", t.data);
    text_clear(&t);
    printf("saved samples.csv, gene_types.csv and the plots\n");
    return 0;
}
