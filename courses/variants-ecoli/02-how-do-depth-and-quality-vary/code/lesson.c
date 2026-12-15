/*
 * How do depth and quality vary along the genome? One table of variant calls,
 * drawn layer by layer as ggplot2 draws it.
 * Three E. coli samples of one population, after 5,000, 15,000 and 50,000
 * generations. One row per variant of a sample.
 *
 * sample.h and json.h are small helpers of ours: see Setup.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sample.h"

#define MAX_SAMPLES 16

static uint64_t bl;
static Json *variants;

/* Draws the table with the options (the inside of a JSON object). */
static Json *draw(const char *options) {
    Text args = {0};
    text_printf(&args, "[");
    text_json(&args, variants);
    text_printf(&args, ", {%s}]", options);
    Json *out = call(bl, "layered_plot", args.data);
    text_clear(&args);
    return out;
}

/* Draws it 700 by 500 and saves the plot. */
static void plot(const char *options, const char *file) {
    Text sized = {0};
    text_printf(&sized, "\"width\": 700, \"height\": 500, %s", options);
    Json *svg = draw(sized.data);
    text_clear(&sized);
    Text name = {0};
    text_printf(&name, ", \"%s\"", file);
    call_on(bl, "save_svg", svg, name.data);
    text_clear(&name);
}

int main(void) {
    bl = open_session();

    variants = call(bl, "read_csv", "[\"data/combined_tidy_vcf.csv\"]");
    size_t n = jlen(variants);
    printf("variants %zu\n", n);

    /* Plot the read depth along the genome. */
    /* Each variant is a point: its position (POS) across, its read depth (DP) up. */
#define DEPTH "\"x\": \"POS\", \"y\": \"DP\""
    plot(DEPTH ", \"layers\": [{\"geom\": \"point\"}]", "depth.svg");
    /* Points half see-through show where they pile up, and a colour can be set for all. */
    plot(DEPTH ", \"layers\": [{\"geom\": \"point\", \"alpha\": 0.5}]", "depth_alpha.svg");
    plot(DEPTH ", \"layers\": [{\"geom\": \"point\", \"alpha\": 0.5, \"color\": \"blue\"}]", "depth_blue.svg");
    size_t deepest = 0;
    for (size_t i = 0; i < n; i++)
        if (jnum(jcell(variants, i, "DP")) > jnum(jcell(variants, deepest, "DP"))) deepest = i;
    printf("deepest %g at %g\n", jnum(jcell(variants, deepest, "DP")), jnum(jcell(variants, deepest, "POS")));

    /* Colour the points by sample. */
    /* A column mapped to colour gives each sample its own, and a legend. */
#define BY_SAMPLE DEPTH ", \"color_by\": \"sample_id\""
    plot(BY_SAMPLE ", \"layers\": [{\"geom\": \"point\", \"alpha\": 0.5}]", "depth_samples.svg");
    /* Lines join each sample's variants in order of position. */
    plot(BY_SAMPLE ", \"layers\": [{\"geom\": \"line\", \"alpha\": 0.5}]", "depth_lines.svg");

    /* Name the axes and give the plot a title. */
#define LABELLED BY_SAMPLE ", \"xlabel\": \"Base Pair Position\", \"ylabel\": \"Read Depth (DP)\", \"layers\": [{\"geom\": \"point\", \"alpha\": 0.5}]"
    plot(LABELLED, "depth_labels.svg");
    plot(LABELLED ", \"title\": \"Read Depth vs. Position\"", "depth_title.svg");
    /* The same for mapping quality (MQ), and the first plot again in another typeface. */
#define QUALITY "\"x\": \"POS\", \"y\": \"MQ\", \"color_by\": \"sample_id\", \"xlabel\": \"Base Pair Position\", " \
                "\"ylabel\": \"Mapping Quality (MQ)\", \"layers\": [{\"geom\": \"point\"}]"
    plot(QUALITY, "quality.svg");
    plot(LABELLED ", \"title\": \"Read Depth vs. Position\", \"font_family\": \"Bookman\"", "depth_font.svg");

    /* Split the plot into one panel for each sample. */
    /* Panels side by side, as facet_grid(~ sample_id), or one above another, as facet_grid(sample_id ~ .). */
    plot(QUALITY ", \"facet_by\": \"sample_id\", \"facet_layout\": \"columns\"", "quality_columns.svg");
    plot(QUALITY ", \"facet_by\": \"sample_id\", \"facet_layout\": \"rows\"", "quality_rows.svg");
    /* A white background without grid lines, as theme_bw() and no panel grid. */
    plot(QUALITY ", \"facet_by\": \"sample_id\", \"facet_layout\": \"rows\", \"theme\": \"bw\","
                 " \"vertical_grid\": false, \"horizontal_grid\": false", "quality_white.svg");
    plot("\"x\": \"POS\", \"y\": \"QUAL\", \"color_by\": \"sample_id\", \"xlabel\": \"Base Pair Position\","
         " \"ylabel\": \"PHRED-sacled Quality (QUAL)\", \"facet_by\": \"sample_id\", \"facet_layout\": \"rows\","
         " \"layers\": [{\"geom\": \"point\"}]", "qual_rows.svg");
    int low = 0;
    for (size_t i = 0; i < n; i++) low += jnum(jcell(variants, i, "MQ")) < 40;
    printf("calls with MQ below 40: %d\n", low);

    /* Count the indels of each sample. */
    /* A bar layer counts the rows of each value of x: here false and true. */
#define BARS "\"x\": \"INDEL\", \"facet_by\": \"sample_id\", \"facet_layout\": \"rows\", \"layers\": [{\"geom\": \"bar\"}]"
    plot(BARS ", \"fill_by\": \"sample_id\"", "indels.svg");
    plot(BARS ", \"color_by\": \"sample_id\", \"legend\": false", "indels_outline.svg");
    const char *ids[MAX_SAMPLES];
    double count[MAX_SAMPLES] = {0}, indels[MAX_SAMPLES] = {0}, dp[MAX_SAMPLES] = {0}, mq[MAX_SAMPLES] = {0}, qual[MAX_SAMPLES] = {0};
    size_t samples = 0;
    for (size_t i = 0; i < n; i++) {
        const char *id = jstr(jcell(variants, i, "sample_id"));
        size_t s = 0;
        while (s < samples && strcmp(ids[s], id) != 0) s++;
        if (s == samples) {
            if (samples == MAX_SAMPLES) continue;
            ids[samples++] = id;
        }
        count[s]++;
        indels[s] += jbool(jcell(variants, i, "INDEL"));
        dp[s] += jnum(jcell(variants, i, "DP"));
        mq[s] += jnum(jcell(variants, i, "MQ"));
        qual[s] += jnum(jcell(variants, i, "QUAL"));
    }
    /* In the order of the names. */
    size_t order[MAX_SAMPLES];
    for (size_t s = 0; s < samples; s++) order[s] = s;
    for (size_t a = 1; a < samples; a++)
        for (size_t b = a; b > 0 && strcmp(ids[order[b - 1]], ids[order[b]]) > 0; b--) {
            size_t t = order[b];
            order[b] = order[b - 1], order[b - 1] = t;
        }
    for (size_t k = 0; k < samples; k++) {
        size_t s = order[k];
        printf("%s %g SNPs %g indels\n", ids[s], count[s] - indels[s], indels[s]);
    }

    /* How is the read depth spread? */
    /* A density curve is a smoothed histogram whose area is 1. */
    plot("\"x\": \"DP\", \"layers\": [{\"geom\": \"density\"}]", "depth_density.svg");
    plot("\"x\": \"DP\", \"fill_by\": \"sample_id\", \"theme\": \"bw\", \"layers\": [{\"geom\": \"density\", \"alpha\": 0.5}]",
         "depth_density_samples.svg");
    Json *curve = draw("\"x\": \"DP\", \"layers\": [{\"geom\": \"density\"}], \"format\": \"data\"");
    const Json *layer = jat(jget(jat(jget(curve, "panels"), 0), "layers"), 0);
    const Json *points = jget(jat(jget(layer, "curves"), 0), "data");
    size_t peak = 0;
    for (size_t i = 0; i < jlen(points); i++)
        if (jnum(jcell(points, i, "density")) > jnum(jcell(points, peak, "density"))) peak = i;
    printf("most common depth about %.1f\n", jnum(jcell(points, peak, "x")));

    /* Save the results. */
    Text a = {0}, b = {0};
    text_printf(&a, "[{\"$table\": {\"columns\": [\"sample_id\", \"snps\", \"indels\"], \"rows\": [");
    text_printf(&b, "[{\"$table\": {\"columns\": [\"sample_id\", \"variants\", \"mean_DP\", \"mean_MQ\", \"mean_QUAL\"], \"rows\": [");
    for (size_t k = 0; k < samples; k++) {
        size_t s = order[k];
        text_printf(&a, "%s[\"%s\", %g, %g]", k ? ", " : "", ids[s], count[s] - indels[s], indels[s]);
        text_printf(&b, "%s[\"%s\", %g, ", k ? ", " : "", ids[s], count[s]);
        text_float(&b, dp[s] / count[s]);
        text_printf(&b, ", ");
        text_float(&b, mq[s] / count[s]);
        text_printf(&b, ", ");
        text_float(&b, qual[s] / count[s]);
        text_printf(&b, "]");
    }
    text_printf(&a, "]}}, \"indels.csv\"]");
    text_printf(&b, "]}}, \"samples.csv\"]");
    call(bl, "write_csv", a.data);
    call(bl, "write_csv", b.data);
    text_clear(&a);
    text_clear(&b);
    printf("saved indels.csv samples.csv and 17 plots\n");
    return 0;
}
