// How many peaks do the replicates share? Peaks found in every replicate are the
// ones to trust; the others may be noise of one sample.
// ChIP-seq of H3K27ac in mouse cortex: the three normal (WT) replicates.
import 'package:biolang/biolang.dart';

void main() {
  final bl = BioLang.open().session();

  // Read the peaks of each replicate.
  // Only where each peak is matters here: chromosome, start and end.
  const reps = ['WT_H3K27ac_ChIPseq_REP1', 'WT_H3K27ac_ChIPseq_REP2', 'WT_H3K27ac_ChIPseq_REP3'];
  BlTable peaks(String name) {
    var t = bl.readTsv('data/${name}_peaks.narrowPeak.gz', {'header': false});
    for (final (from, to) in [('col1', 'chrom'), ('col2', 'start'), ('col3', 'end')]) {
      t = bl.rename(t, from, to);
    }
    return bl.select(t, ['chrom', 'start', 'end']);
  }

  final wt = {for (final r in reps) r: peaks(r)};
  for (final r in reps) {
    print('$r ${wt[r]!.rows.length} peaks');
  }

  // Merge the peaks into regions and see which replicates have each.
  // Peaks that overlap by a base or more join into one region, as ChIPpeakAnno's findOverlapsOfPeaks merges them.
  final m = bl.intervalMembership(wt);
  print('regions ${m.rows.length}');
  final at = [for (final r in reps) m.columns.indexOf(r)];
  final sets = m.columns.indexOf('n_sets');
  final tally = <String, int>{};
  for (final row in m.rows) {
    final group = [
      for (var k = 0; k < reps.length; k++)
        if (row[at[k]] == true) reps[k].replaceAll('WT_H3K27ac_ChIPseq_', ''),
    ].join('&');
    tally[group] = (tally[group] ?? 0) + 1;
  }
  final counts = tally.entries.toList();
  // Dart's sort is not stable: of two equal counts, the one seen first stays first.
  final seen = [for (final e in counts) e.key];
  counts.sort((a, b) => b.value != a.value ? b.value.compareTo(a.value) : seen.indexOf(a.key).compareTo(seen.indexOf(b.key)));
  for (final c in counts) {
    print('${c.key} ${c.value}');
  }
  final everywhere = m.rows.where((r) => r[sets] == 3).length;
  print('in all three: $everywhere of ${m.rows.length} regions');

  // Draw the overlaps as a Venn diagram.
  // In the colours of the course, one circle for each replicate; the circles are not drawn to scale.
  bl.saveSvg(bl.venn(m, {
    'sets': reps, 'title': '', 'width': 700, 'height': 700,
    'fill': ['#CC79A7', '#56B4E9', '#F0E442'], 'border': ['#D55E00', '#0072B2', '#E69F00'],
    'name_colors': ['#D55E00', '#0072B2', '#E69F00'], 'opacity': 0.5, 'line_width': 1.5, 'name_size': 18, 'count_size': 16,
  }), 'venn.svg');

  // Draw them as an UpSet plot.
  // One column for each combination of replicates, the largest first, as UpSetR orders them by frequency.
  bl.saveSvg(bl.upsetPlot(m, {'sets': reps, 'order_by': 'freq', 'text_scale': 1.5, 'width': 700, 'height': 500}), 'upset.svg');

  // Save the results.
  // The regions with a peak in at least two replicates are the course's merged peaks.
  final chrom = m.columns.indexOf('chrom'), start = m.columns.indexOf('start'), end = m.columns.indexOf('end');
  final shared = BlTable(['region', 'chrom', 'start', 'end', 'replicates'], [
    for (final r in m.rows)
      if ((r[sets] as int) > 1) ['${r[chrom]}:${r[start]}-${r[end]}', r[chrom], r[start], r[end], r[sets]],
  ]);
  bl.writeCsv(BlTable(['group', 'count'], [for (final c in counts) [c.key, c.value]]), 'counts.csv');
  bl.writeCsv(shared, 'shared.csv');
  print('saved counts.csv shared.csv (${shared.rows.length} regions) venn.svg upset.svg');
}
