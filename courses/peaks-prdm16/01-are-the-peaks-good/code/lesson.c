/*
 * Are the peaks good? A peak file first, then the quality of every sample.
 * ChIP-seq of H3K27ac in mouse cortex: three normal (WT) samples and three
 * without PRDM16 (cKO), each with an input sample of the same chromatin.
 *
 * sample.h and json.h are small helpers of ours: see Setup.
 */
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sample.h"

static uint64_t bl;
static Json *metrics;

/* A sample's value; "millions" is its reads in millions. */
static double value(size_t i, const char *column) {
    if (!strcmp(column, "millions")) return jnum(jcell(metrics, i, "total_reads")) / 1e6;
    return jnum(jcell(metrics, i, column));
}

static int is_chip(size_t i) { return strcmp(jstr(jcell(metrics, i, "antibody")), "input") != 0; }

static int by_number(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* Names in R's order (letters before case), last first. */
static int later_name(const void *a, const void *b) {
    const char *x = *(const char *const *)a, *y = *(const char *const *)b;
    for (; *x && tolower((unsigned char)*x) == tolower((unsigned char)*y); x++, y++) {}
    return tolower((unsigned char)*y) - tolower((unsigned char)*x);
}

/* The smallest and largest value of a column, over the ChIP samples or over all. */
static void range(const char *column, int chip_only, double *low, double *high) {
    *low = 1e300, *high = -1e300;
    for (size_t i = 0; i < jlen(metrics); i++) {
        if (chip_only && !is_chip(i)) continue;
        double x = value(i, column);
        if (x < *low) *low = x;
        if (x > *high) *high = x;
    }
}

/* One bar per sample, coloured by antibody, with the dashed lines in more. */
static void bars(const char *file, int chip_only, const char *y, const char *title, const char *axis, const char *more) {
    size_t n = 0, all = jlen(metrics);
    const char **order = malloc(all * sizeof *order);
    Text t = {0};
    text_printf(&t, "[{\"$table\": {\"columns\": [\"sample\", \"antibody\", \"%s\"], \"rows\": [", y);
    for (size_t i = 0; i < all; i++) {
        if (chip_only && !is_chip(i)) continue;
        text_printf(&t, "%s[", n ? ", " : "");
        text_string(&t, jstr(jcell(metrics, i, "sample")));
        text_printf(&t, ", ");
        text_string(&t, jstr(jcell(metrics, i, "antibody")));
        text_printf(&t, ", ");
        text_float(&t, value(i, y));
        text_printf(&t, "]");
        order[n++] = jstr(jcell(metrics, i, "sample"));
    }
    qsort(order, n, sizeof *order, later_name);
    text_printf(&t, "]}}, {\"x\": \"sample\", \"y\": \"%s\", \"flip\": true, \"x_levels\": ", y);
    text_strings(&t, order, n);
    text_printf(&t, ", \"theme\": \"bw\", \"minor_grid\": true, \"width\": 700, \"height\": 450,"
                    " \"title\": \"%s\", \"title_align\": \"center\", \"xlabel\": \"\", \"ylabel\": \"%s\","
                    " \"legend\": %s, \"legend_title\": \"Antibody\", \"legend_title_align\": \"center\","
                    " \"layers\": [{\"geom\": \"col\", \"fill_by\": \"antibody\"}%s]}]",
                title, axis, chip_only ? "false" : "true", more);
    Json *plot = call(bl, "layered_plot", t.data);
    Text name = {0};
    text_printf(&name, ", ");
    text_string(&name, file);
    call_on(bl, "save_svg", plot, name.data);
    text_clear(&t);
    text_clear(&name);
    free(order);
}

#define DASHED(at, colour) \
    ", {\"geom\": \"hline\", \"yintercept\": " at ", \"color\": \"" colour "\", \"linetype\": \"dashed\", \"linewidth\": 1.5}"

int main(void) {
    bl = open_session();
    metrics = call(bl, "read_csv", "[\"data/metrics.csv\"]");
    size_t samples = jlen(metrics);
    printf("samples %zu\n", samples);

    /* Read a peak file and see what each peak holds. */
    /* A narrowPeak file is BED with four more columns; it has no header line. */
    Json *peaks = call(bl, "read_tsv", "[\"data/WT_H3K27ac_ChIPseq_REP1_peaks.narrowPeak.gz\", {\"header\": false}]");
    size_t n = jlen(peaks), top = 0;
    double *widths = malloc(n * sizeof *widths);
    for (size_t i = 0; i < n; i++) {
        widths[i] = jnum(jcell(peaks, i, "col3")) - jnum(jcell(peaks, i, "col2"));
        if (jnum(jcell(peaks, i, "col7")) > jnum(jcell(peaks, top, "col7"))) top = i;
    }
    qsort(widths, n, sizeof *widths, by_number);
    printf("peaks %zu\n", n);
    printf("median width %.0f\n", n % 2 ? widths[n / 2] : (widths[n / 2 - 1] + widths[n / 2]) / 2);
    printf("widest %.0f\n", widths[n - 1]);
    printf("strongest %s:%.0f\n", jstr(jcell(peaks, top, "col1")),
           jnum(jcell(peaks, top, "col2")) + jnum(jcell(peaks, top, "col10")));

    /* Did every sample get enough reads, and did they map? */
    /* Samples in R's order (letters before case), last first, as the course's plots show them. */
    bars("total_reads.svg", 0, "millions", "Total reads", "Millions of reads", DASHED("20", "black"));
    bars("mapping_rate.svg", 0, "mapped_reads_pct", "Mapping Rate", "Percent of Reads Mapped", DASHED("70", "black"));
    int under = 0;
    for (size_t i = 0; i < samples; i++) under += value(i, "millions") < 20;
    double low, high;
    printf("under 20 million reads: %d\n", under);
    range("mapped_reads_pct", 0, &low, &high);
    printf("lowest mapping rate %.15g%%\n", low);

    /* Is there more signal than noise? */
    /* Strand cross-correlation and the reads in peaks exist only for the ChIP samples. */
    bars("nsc.svg", 1, "nsc", "Normalized Strand Cross-Correlation", "NSC coefficient", "");
    bars("rsc.svg", 1, "rsc", "Relative Strand Cross-Correlation", "RSC Coefficient", "");
    bars("frip.svg", 1, "frip", "Fraction of Reads in Peaks", "FRiP", "");
    double rsc_low;
    range("nsc", 1, &low, &high);
    range("rsc", 1, &rsc_low, &high);
    printf("lowest NSC %.15g lowest RSC %.15g\n", low, rsc_low);
    range("frip", 1, &low, &high);
    printf("FRiP from %.15g to %.15g\n", low, high);

    /* Is each library complex enough, and are the peak counts alike? */
    bars("nrf.svg", 0, "nrf", "Non-Redundant Fraction", "Non-Redundant Fraction",
         DASHED("0.9", "#00ff00") DASHED("0.8", "orange") DASHED("0.5", "red"));
    bars("peaks.svg", 1, "peak_count", "Number of Peaks", "Number of Peaks", "");
    range("nrf", 0, &low, &high);
    printf("lowest NRF %.3f\n", low);
    range("peak_count", 1, &low, &high);
    printf("peaks from %.0f to %.0f\n", low, high);

    /* Save the results. */
    /* One row per sample, with ENCODE's guidelines for reads, mapping and library complexity. */
    static const char *KEEP[] = {"sample", "antibody", "genotype", "millions", "mapped_reads_pct",
                                 "nsc", "rsc", "frip", "nrf", "peak_count"};
    Text checked = {0};
    text_printf(&checked, "[{\"$table\": {\"columns\": ");
    const char *names[13];
    memcpy(names, KEEP, sizeof KEEP);
    names[10] = "enough_reads", names[11] = "mapped", names[12] = "library";
    text_strings(&checked, names, 13);
    text_printf(&checked, ", \"rows\": [");
    for (size_t i = 0; i < samples; i++) {
        text_printf(&checked, "%s[", i ? ", " : "");
        for (int c = 0; c < 10; c++) {
            text_printf(&checked, c ? ", " : "");
            if (c == 3) text_float(&checked, value(i, "millions"));
            else text_json(&checked, jcell(metrics, i, KEEP[c]));
        }
        double nrf = value(i, "nrf");
        const char *level = nrf > 0.9 ? "ideal" : nrf >= 0.8 ? "compliant" : nrf >= 0.5 ? "acceptable" : "concerning";
        text_printf(&checked, ", %s, %s, \"%s\"]", value(i, "millions") >= 20 ? "true" : "false",
                    value(i, "mapped_reads_pct") >= 70 ? "true" : "false", level);
    }
    text_printf(&checked, "]}}, \"quality.csv\"]");
    call(bl, "write_csv", checked.data);
    printf("saved quality.csv total_reads.svg mapping_rate.svg nsc.svg rsc.svg frip.svg nrf.svg peaks.svg\n");
    return 0;
}
