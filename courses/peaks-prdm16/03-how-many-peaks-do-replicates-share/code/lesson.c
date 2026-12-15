/*
 * How many peaks do the replicates share? Peaks found in every replicate are the
 * ones to trust; the others may be noise of one sample.
 * ChIP-seq of H3K27ac in mouse cortex: the three normal (WT) replicates.
 *
 * sample.h and json.h are small helpers of ours: see Setup.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sample.h"

#define REPS 3
static const char *REP[REPS] = {"WT_H3K27ac_ChIPseq_REP1", "WT_H3K27ac_ChIPseq_REP2", "WT_H3K27ac_ChIPseq_REP3"};

/* The combinations of replicates, as REP1&REP2, and how many regions each has, in the order first seen. */
static char group_name[1 << REPS][32];
static int group_count[1 << REPS], group_seen[1 << REPS], groups;

static int more_regions(const void *a, const void *b) {
    int x = *(const int *)a, y = *(const int *)b;
    if (group_count[x] != group_count[y]) return group_count[y] - group_count[x];
    return group_seen[x] - group_seen[y];
}

int main(void) {
    uint64_t bl = open_session();

    /* Read the peaks of each replicate. */
    /* Only where each peak is matters here: chromosome, start and end. */
    Text sets = {0};
    text_printf(&sets, "[{");
    for (int r = 0; r < REPS; r++) {
        Json *t = callf(bl, "read_tsv", "[\"data/%s_peaks.narrowPeak.gz\", {\"header\": false}]", REP[r]);
        t = call_on(bl, "rename", t, ", \"col1\", \"chrom\"");
        t = call_on(bl, "rename", t, ", \"col2\", \"start\"");
        t = call_on(bl, "rename", t, ", \"col3\", \"end\"");
        t = call_on(bl, "select", t, ", [\"chrom\", \"start\", \"end\"]");
        printf("%s %zu peaks\n", REP[r], jlen(t));
        text_printf(&sets, "%s\"%s\": ", r ? ", " : "", REP[r]);
        text_json(&sets, t);
    }
    text_printf(&sets, "}]");

    /* Merge the peaks into regions and see which replicates have each. */
    /* Peaks that overlap by a base or more join into one region, as ChIPpeakAnno's findOverlapsOfPeaks merges them. */
    Json *m = call(bl, "interval_membership", sets.data);
    text_clear(&sets);
    size_t regions = jlen(m);
    printf("regions %zu\n", regions);
    int everywhere = 0;
    for (int g = 0; g < 1 << REPS; g++) group_seen[g] = -1;
    for (size_t i = 0; i < regions; i++) {
        int g = 0;
        for (int r = 0; r < REPS; r++) g |= jbool(jcell(m, i, REP[r])) << r;
        if (group_seen[g] < 0) group_seen[g] = groups++;
        group_count[g]++;
        everywhere += jint(jcell(m, i, "n_sets")) == 3;
    }
    int order[1 << REPS], n = 0;
    for (int g = 1; g < 1 << REPS; g++) {
        if (group_seen[g] < 0) continue;
        group_name[g][0] = 0;
        for (int r = 0; r < REPS; r++)
            if (g >> r & 1) snprintf(group_name[g] + strlen(group_name[g]), 32 - strlen(group_name[g]), "%sREP%d", group_name[g][0] ? "&" : "", r + 1);
        order[n++] = g;
    }
    qsort(order, n, sizeof *order, more_regions);
    for (int k = 0; k < n; k++) printf("%s %d\n", group_name[order[k]], group_count[order[k]]);
    printf("in all three: %d of %zu regions\n", everywhere, regions);

    /* Draw the overlaps as a Venn diagram. */
    /* In the colours of the course, one circle for each replicate; the circles are not drawn to scale. */
    Text names = {0};
    text_strings(&names, REP, REPS);
    Text options = {0};
    text_printf(&options, ", {\"sets\": %s, \"title\": \"\", \"width\": 700, \"height\": 700,"
                          " \"fill\": [\"#CC79A7\", \"#56B4E9\", \"#F0E442\"], \"border\": [\"#D55E00\", \"#0072B2\", \"#E69F00\"],"
                          " \"name_colors\": [\"#D55E00\", \"#0072B2\", \"#E69F00\"], \"opacity\": 0.5, \"line_width\": 1.5,"
                          " \"name_size\": 18, \"count_size\": 16}",
                names.data);
    call_on(bl, "save_svg", call_on(bl, "venn", m, options.data), ", \"venn.svg\"");
    text_clear(&options);

    /* Draw them as an UpSet plot. */
    /* One column for each combination of replicates, the largest first, as UpSetR orders them by frequency. */
    text_printf(&options, ", {\"sets\": %s, \"order_by\": \"freq\", \"text_scale\": 1.5, \"width\": 700, \"height\": 500}", names.data);
    call_on(bl, "save_svg", call_on(bl, "upset_plot", m, options.data), ", \"upset.svg\"");
    text_clear(&options);
    text_clear(&names);

    /* Save the results. */
    /* The regions with a peak in at least two replicates are the course's merged peaks. */
    Text counts = {0};
    text_printf(&counts, "[{\"$table\": {\"columns\": [\"group\", \"count\"], \"rows\": [");
    for (int k = 0; k < n; k++) text_printf(&counts, "%s[\"%s\", %d]", k ? ", " : "", group_name[order[k]], group_count[order[k]]);
    text_printf(&counts, "]}}, \"counts.csv\"]");
    call(bl, "write_csv", counts.data);
    text_clear(&counts);
    Text shared = {0};
    size_t kept = 0;
    text_printf(&shared, "[{\"$table\": {\"columns\": [\"region\", \"chrom\", \"start\", \"end\", \"replicates\"], \"rows\": [");
    for (size_t i = 0; i < regions; i++) {
        long long sets_in = jint(jcell(m, i, "n_sets"));
        if (sets_in < 2) continue;
        const char *chrom = jstr(jcell(m, i, "chrom"));
        long long start = jint(jcell(m, i, "start")), end = jint(jcell(m, i, "end"));
        text_printf(&shared, "%s[\"%s:%lld-%lld\", \"%s\", %lld, %lld, %lld]", kept++ ? ", " : "", chrom, start, end, chrom, start, end, sets_in);
    }
    text_printf(&shared, "]}}, \"shared.csv\"]");
    call(bl, "write_csv", shared.data);
    text_clear(&shared);
    printf("saved counts.csv shared.csv (%zu regions) venn.svg upset.svg\n", kept);
    return 0;
}
