/*
 * Which variants did each sample get? A table of variant calls, the bases
 * the SNPs change to, and the counts that sum up each sample.
 * Three E. coli samples from a long-term evolution experiment, each called
 * against the ancestor's genome. One row per variant of a sample.
 *
 * sample.h and json.h are small helpers of ours: see Setup.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sample.h"

#define MAX_SAMPLES 16

static const char *BASES[4] = {"A", "C", "G", "T"};
static int base_count[4];

static int fewer(const void *a, const void *b) {
    int x = *(const int *)a, y = *(const int *)b;
    return base_count[x] != base_count[y] ? base_count[x] - base_count[y] : x - y;
}

static int by_value(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

int main(void) {
    uint64_t bl = open_session();

    Json *variants = call(bl, "read_csv", "[\"data/combined_tidy_vcf.csv\"]");
    size_t n = jlen(variants);
    printf("variants %zu columns %zu\n", n, jlen(jget(jget(variants, "$table"), "columns")));

    /* Which bases do the SNPs change to? */
    /* A SNP's ALT is one base; an indel's is longer. Bars as R's plot() of a factor draws them. */
    Text snps = {0};
    text_printf(&snps, "[{\"$table\": {\"columns\": [\"ALT\"], \"rows\": [");
    size_t kept = 0;
    for (size_t i = 0; i < n; i++) {
        const char *alt = jstr(jcell(variants, i, "ALT"));
        for (int b = 0; b < 4; b++)
            if (alt && strcmp(alt, BASES[b]) == 0) {
                base_count[b]++;
                text_printf(&snps, "%s[\"%s\"]", kept++ ? ", " : "", alt);
            }
    }
    text_printf(&snps, "]}}");
    for (int b = 0; b < 4; b++) printf("%s %d\n", BASES[b], base_count[b]);
    int alphabet[4] = {0, 1, 2, 3}, rising[4] = {0, 1, 2, 3};
    qsort(rising, 4, sizeof *rising, fewer);
    const int *orders[2] = {alphabet, rising};
    for (int k = 0; k < 2; k++) {
        /* The second time, the same bars from the rarest base to the commonest. */
        const char *levels[4];
        for (int b = 0; b < 4; b++) levels[b] = BASES[orders[k][b]];
        Text args = {0};
        text_printf(&args, "%s, {\"x\": \"ALT\", \"x_levels\": ", snps.data);
        text_strings(&args, levels, 4);
        text_printf(&args, ", \"theme\": \"base\", \"width\": 504, \"height\": 504, \"xlabel\": \"\", \"ylabel\": \"\","
                           " \"legend\": false, \"layers\": [{\"geom\": \"bar\"}]}]");
        Json *svg = call(bl, "layered_plot", args.data);
        call_on(bl, "save_svg", svg, k ? ", \"snps_ordered.svg\"" : ", \"snps.svg\"");
        text_clear(&args);
    }
    text_clear(&snps);
    printf("rarest %s commonest %s\n", BASES[rising[0]], BASES[rising[3]]);

    /* Which calls pass a filter? */
    /* Each filter keeps the rows for which its test is true. */
    int first = 0, good = 0, either = 0, window = 0;
    for (size_t i = 0; i < n; i++) {
        double qual = jnum(jcell(variants, i, "QUAL")), mq = jnum(jcell(variants, i, "MQ")), pos = jnum(jcell(variants, i, "POS"));
        if (strcmp(jstr(jcell(variants, i, "sample_id")), "SRR2584863") == 0) {
            first++;
            good += qual >= 100;
            either += mq >= 50 || qual >= 100;
        }
        window += pos >= 1e6 && pos <= 2e6 && qual > 200 && !jbool(jcell(variants, i, "INDEL"));
    }
    printf("SRR2584863 %d\n", first);
    printf("SRR2584863 with QUAL >= 100: %d\n", good);
    printf("SRR2584863 with MQ >= 50 or QUAL >= 100: %d\n", either);
    printf("SNPs between 1 and 2 Mb with QUAL > 200: %d\n", window);

    /* How sure is each call? */
    /* QUAL is PHRED-scaled: the chance that the site does not vary is 10^(-QUAL/10). */
    size_t least = 0;
    double lowest = INFINITY;
    for (size_t i = 0; i < n; i++) {
        double p = 1 - pow(10, -jnum(jcell(variants, i, "QUAL")) / 10);
        if (p < lowest) least = i, lowest = p;
    }
    printf("least sure: QUAL %g POLPROB %.4f\n", jnum(jcell(variants, least, "QUAL")), lowest);

    /* How many variants does each sample have, and how deep are they? */
    /* DP is the number of reads that cover the site. */
    const char *ids[MAX_SAMPLES];
    size_t samples = 0;
    for (size_t i = 0; i < n; i++) {
        const char *id = jstr(jcell(variants, i, "sample_id"));
        size_t s = 0;
        while (s < samples && strcmp(ids[s], id) != 0) s++;
        if (s == samples && samples < MAX_SAMPLES) ids[samples++] = id;
    }
    sort_strings(ids, samples);
    double *depth = malloc(n * sizeof *depth);
    int indels_all = 0;
    Text table = {0};
    text_printf(&table, "[{\"$table\": {\"columns\": [\"sample_id\", \"variants\", \"indels\", \"mean_DP\", \"median_DP\", \"min_DP\", \"max_DP\"], \"rows\": [");
    for (size_t s = 0; s < samples; s++) {
        size_t m = 0;
        int indels = 0;
        double sum = 0;
        for (size_t i = 0; i < n; i++) {
            if (strcmp(jstr(jcell(variants, i, "sample_id")), ids[s]) != 0) continue;
            depth[m] = jnum(jcell(variants, i, "DP"));
            sum += depth[m++];
            indels += jbool(jcell(variants, i, "INDEL"));
        }
        qsort(depth, m, sizeof *depth, by_value);
        double mean = sum / m, median = m % 2 ? depth[m / 2] : (depth[m / 2 - 1] + depth[m / 2]) / 2;
        indels_all += indels;
        printf("%s %zu variants, %d indels, mean DP %.2f\n", ids[s], m, indels, mean);
        text_printf(&table, "%s[\"%s\", %zu, %d, ", s ? ", " : "", ids[s], m, indels);
        text_float(&table, mean);
        text_printf(&table, ", ");
        text_float(&table, median);
        text_printf(&table, ", %g, %g]", depth[0], depth[m - 1]);
    }
    text_printf(&table, "]}}, \"samples.csv\"]");
    free(depth);
    printf("indels %d\n", indels_all);

    /* Save the results. */
    Text bases = {0};
    text_printf(&bases, "[{\"$table\": {\"columns\": [\"base\", \"count\"], \"rows\": [");
    for (int b = 0; b < 4; b++) text_printf(&bases, "%s[\"%s\", %d]", b ? ", " : "", BASES[b], base_count[b]);
    text_printf(&bases, "]}}, \"alt_bases.csv\"]");
    call(bl, "write_csv", bases.data);
    call(bl, "write_csv", table.data);
    text_clear(&bases);
    text_clear(&table);
    printf("saved alt_bases.csv samples.csv snps.svg snps_ordered.svg\n");
    return 0;
}
