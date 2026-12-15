/*
 * How large is each change, and how sure is it? A gene with few reads can
 * show a large change by chance; shrinking says how large it surely is.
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

/* One value of a table cell as JSON text: a string, a number, true, false or null. */
static void cell(Text *t, const Json *value) { text_json(t, value); }

int main(void) {
    uint64_t bl = open_session();
    Json *counts = call(bl, "read_tsv", "[\"data/GSE50499_GEO_Ceman_counts.txt.gz\"]");
    printf("genes %zu samples 8\n", jlen(counts));

    /* Test the overexpression against the control. */
    Json *design = callf(bl, "model_matrix",
                         "[%s, \"~ group\", {\"rows\": \"sample\", \"reference\": {\"group\": \"control\"}}]", SAMPLES);
    char *counts_text = to_wire(counts), *design_text = to_wire(design);
    Json *fit = callf(bl, "nb_fit", "[%s, %s]", counts_text, design_text);
    Json *test = call_on(bl, "nb_test", fit, ", \"groupoverexpression\", {\"alpha\": 0.05}");
    const Json *s = jget(test, "summary");
    printf("no reads: %lld genes\n", jint(jget(s, "no_counts")));
    printf("an outlying count: %lld genes\n", jint(jget(s, "outliers")));
    printf("too few reads to count: %lld genes\n", jint(jget(s, "low_mean")));
    printf("change: %lld genes, %lld up and %lld down\n", jint(jget(s, "significant")), jint(jget(s, "up")),
           jint(jget(s, "down")));

    /* Shrink the changes where the evidence is weak. */
    Json *shrink = call_on(bl, "nb_shrink", fit, ", \"groupoverexpression\"");
    const Json *shrunk = jget(shrink, "results"), *results = jget(test, "results");
    /* Both tables have a row for each gene, in the same order. */
    size_t n = jlen(results);
    int before = 0, after = 0;
    for (size_t i = 0; i < n; i++) {
        if (jnil(jcell(results, i, "padj"))) continue;
        before += fabs(jnum(jcell(results, i, "log2fc"))) > 1;
        after += fabs(jnum(jcell(shrunk, i, "log2fc"))) > 1;
    }
    printf("more than doubled or halved: %d genes, %d after shrinking\n", before, after);

    /* Draw the changes against the mean level. */
    /* As DESeq2's plotMA draws them: genes with padj below 0.05 in blue,
       and changes beyond 2 as triangles at the edge. */
    const Json *columns = jget(jget(results, "$table"), "columns");
    Text genes = {0};
    text_printf(&genes, "{\"$table\": {\"columns\": [");
    for (size_t c = 0; c < jlen(columns); c++) {
        text_string(&genes, jstr(jat(columns, c)));
        text_printf(&genes, ", ");
    }
    text_printf(&genes, "\"shrunk\", \"shrunk_sd\"], \"rows\": [");
    for (size_t i = 0; i < n; i++) {
        text_printf(&genes, "%s[", i ? ", " : "");
        for (size_t c = 0; c < jlen(columns); c++) {
            cell(&genes, jcell(results, i, jstr(jat(columns, c))));
            text_printf(&genes, ", ");
        }
        cell(&genes, jcell(shrunk, i, "log2fc"));
        text_printf(&genes, ", ");
        cell(&genes, jcell(shrunk, i, "posterior_sd"));
        text_printf(&genes, "]");
    }
    text_printf(&genes, "]}}");
    static const char *PLOT =
        "[%s, {\"a\": \"base_mean\", \"m\": \"%s\", \"alpha\": 0.05, \"y_limits\": [-2, 2], \"x_scale\": \"log10\","
        " \"xlabel\": \"mean of normalized counts\", \"ylabel\": \"log2 fold change\", \"title\": \"%s\"}]";
    Json *plot = callf(bl, "ma_plot", PLOT, genes.data, "log2fc", "Overexpression against control");
    call_on(bl, "save_png", plot, ", \"ma.png\"");
    plot = callf(bl, "ma_plot", PLOT, genes.data, "shrunk", "The same changes, shrunk");
    call_on(bl, "save_png", plot, ", \"ma_shrunk.png\"");

    /* Save the results. */
    Json *chosen = callf(bl, "select", "[%s, [\"gene\", \"base_mean\", \"log2fc\", \"se\", \"pvalue\", \"padj\", \"shrunk\", \"shrunk_sd\"]]",
                         genes.data);
    call_on(bl, "write_csv", chosen, ", \"overexpression.csv\"");
    printf("saved overexpression.csv and the plots\n");
    bl_session_close(bl);
    return 0;
}
