// How alike are the samples? Reads across the whole genome first, then the
// strength of each sample's peaks.
// ChIP-seq of H3K27ac in mouse cortex: three normal (WT) samples and three without PRDM16 (cKO).
import 'dart:math';

import 'package:biolang/biolang.dart';

double median(List<double> xs) {
  final s = [...xs]..sort();
  final h = s.length ~/ 2;
  return s.length.isOdd ? s[h] : (s[h - 1] + s[h]) / 2;
}

/// Ranks, largest first; values that tie share the mean of their ranks, as R's rank() gives them.
List<double> ranksDown(List<double> xs) {
  final order = List.generate(xs.length, (i) => i)
    ..sort((a, b) => xs[b] != xs[a] ? xs[b].compareTo(xs[a]) : a.compareTo(b));
  final out = List<double>.filled(xs.length, 0);
  for (var i = 0; i < order.length;) {
    var j = i;
    while (j + 1 < order.length && xs[order[j + 1]] == xs[order[i]]) {
      j++;
    }
    for (var k = i; k <= j; k++) {
      out[order[k]] = (i + j) / 2 + 1;
    }
    i = j + 1;
  }
  return out;
}

void main() {
  final bl = BioLang.open().session();

  // Read the reads in bins of the genome.
  // deepTools multiBamSummary counted each sample's reads in 10 kb bins; its names keep their quotes.
  final raw = bl.readTsv('data/multiBAMsummary_noinput.tab.gz');
  const names = ['cKO_1', 'cKO_2', 'cKO_3', 'WT_1', 'WT_2', 'WT_3'];
  final at = [for (final n in names) raw.columns.indexOf("'$n'")];
  final start = raw.columns.indexOf("'start'");
  final counts = BlTable(['bin', ...names], [
    for (final r in raw.rows) ['${r[0]}:${r[start]}', for (final j in at) r[j]],
  ]);
  final genotype = [for (final n in names) n.split('_')[0]];
  print('bins ${counts.rows.length} samples ${names.length}');

  // Where does each sample sit on the principal components?
  // The counts on a scale where a bin's spread does not grow with its level, as DESeq2's vst() makes it.
  final level = bl.vst(counts, {'nsub': 1000});
  final bins = bl.toTable(level);
  final values = bins.rows.map((r) => r.skip(1).cast<double>().toList()).toList();
  final p = bl.pca(List.generate(names.length, (j) => values.map((r) => r[j]).toList()), 2);
  final share = (p['explained_variance_ratio'] as List).cast<double>();
  print('PC1 ${(share[0] * 100).toStringAsFixed(1)}% PC2 ${(share[1] * 100).toStringAsFixed(1)}%');
  final scores = (p['scores'] as List).map((r) => (r as List).cast<double>()).toList();
  // The sign of a component means nothing: turn PC1 so that WT_3 is positive, and PC2 so that WT_1 is.
  final turn = [scores[5][0] < 0 ? -1.0 : 1.0, scores[3][1] < 0 ? -1.0 : 1.0];
  final places = BlTable(['sample', 'genotype', 'PC1', 'PC2'], [
    for (var i = 0; i < names.length; i++) [names[i], genotype[i], scores[i][0] * turn[0], scores[i][1] * turn[1]],
  ]);
  for (final s in places.rows) {
    print('${s[0]} ${(s[2] as double).toStringAsFixed(2)} ${(s[3] as double).toStringAsFixed(2)}');
  }
  bl.saveSvg(
      bl.layeredPlot(places, {
        'x': 'PC1', 'y': 'PC2', 'color_by': 'genotype', 'theme': 'bw', 'width': 700, 'height': 500,
        'xlabel': 'PC1 (${(share[0] * 100).round()}% of variance)',
        'ylabel': 'PC2 (${(share[1] * 100).round()}% of variance)',
        'x_expand': [0.3, 0.3], 'axis_size': 22.9, 'tick_size': 19.1,
        'layers': [
          {'geom': 'point'},
          {'geom': 'text', 'label': 'sample', 'repel': true},
        ],
      }),
      'pca.svg');

  // How alike is every pair of samples?
  // The correlation of the transformed counts over all bins, clustered, with each genotype above its column.
  final alike = bl.corMatrix(level);
  final pairs = bl.toTable(alike);
  var least = double.infinity;
  for (var i = 0; i < names.length; i++) {
    for (var j = 0; j < names.length; j++) {
      if (i != j && genotype[i] == genotype[j]) least = min(least, pairs.rows[i][j + 1] as double);
    }
  }
  print('least alike in a group: ${least.toStringAsFixed(4)}');
  const ylOrRd = ['#FFFFB2', '#FED976', '#FEB24C', '#FD8D3C', '#F03B20', '#BD0026'];
  bl.saveSvg(
      bl.clusteredHeatmap(alike, {
        'order': 'hierarchical', 'title': '', 'theme': 'ggplot', 'colors': ylOrRd, 'border': '#999999',
        'column_annotations': {'genotype': genotype}, 'palette': 'ggplot', 'legend_title': '',
        'annotation_colors': {
          'genotype': {'cKO': '#00DAE0', 'WT': '#FF9289'}
        },
        'row_labels_side': 'right', 'column_label_angle': 90, 'width': 700, 'height': 600,
      }),
      'heatmap.svg');

  // How strong are each sample's peaks?
  // Each sample's peaks, strongest first: the signal column of the narrowPeak file against its rank.
  final samples = [
    for (final g in ['cKO', 'WT'])
      for (final r in [1, 2, 3]) '${g}_H3K27ac_ChIPseq_REP$r'
  ];
  final enrichments = [
    for (final s in samples)
      bl
          .readTsv('data/${s}_peaks.narrowPeak.gz', {'header': false})
          .column('col7')
          .map((x) => (x as num).toDouble())
          .toList()
  ];
  final every = BlTable(['reps', 'peak_enrichment', 'peak_rank'], [
    for (var i = 0; i < samples.length; i++)
      for (final (k, rank) in ranksDown(enrichments[i]).indexed) [samples[i], enrichments[i][k], rank],
  ]);
  Object? rankPlot(String prefix, String title) => bl.layeredPlot(
          BlTable(every.columns, every.rows.where((r) => (r[0] as String).startsWith(prefix)).toList()), {
        'x': 'peak_rank', 'y': 'peak_enrichment', 'color_by': 'reps', 'theme': 'bw', 'width': 700, 'height': 500,
        'title': title, 'title_align': 'center', 'xlabel': 'Peak rank', 'ylabel': 'Peak enrichment',
        'legend_title': '', 'vertical_grid': false, 'horizontal_grid': false,
        'layers': [
          {'geom': 'line'},
          {'geom': 'hline', 'yintercept': 4, 'linetype': 'dashed', 'color': 'red'},
        ],
      });
  bl.saveSvg(rankPlot('WT', 'WT samples'), 'wt_rank.svg');
  bl.saveSvg(rankPlot('cKO', 'cKO samples'), 'cko_rank.svg');
  final strength = BlTable(['sample', 'genotype', 'peaks', 'median_enrichment', 'above_4'], [
    for (var i = 0; i < samples.length; i++)
      [
        samples[i],
        samples[i].split('_')[0],
        enrichments[i].length,
        median(enrichments[i]),
        enrichments[i].where((x) => x >= 4).length
      ],
  ]);
  for (final s in strength.rows) {
    print('${s[0]} peaks ${s[2]} median ${(s[3] as double).toStringAsFixed(2)} at least 4: ${s[4]}');
  }

  // How are the enrichments spread in each genotype?
  // The course's dashed black line is the median of the last file it read, WT replicate 3.
  final middle = median(enrichments[5]);
  print('median line at ${middle.toStringAsFixed(4)}');
  final both = BlTable([...every.columns, 'genotype'], [
    for (final r in every.rows) [...r, (r[0] as String).split('_')[0]],
  ]);
  bl.saveSvg(
      bl.layeredPlot(both, {
        'x': 'peak_enrichment', 'fill_by': 'genotype', 'theme': 'bw', 'width': 700, 'height': 500,
        'title': 'Histogram of peak enrichment values', 'title_align': 'center', 'xlabel': 'Peak enrichment',
        'legend_title': '', 'vertical_grid': false, 'horizontal_grid': false,
        'layers': [
          {'geom': 'histogram'},
          {'geom': 'vline', 'xintercept': middle, 'linetype': 'dashed'},
          {'geom': 'vline', 'xintercept': 4, 'linetype': 'dashed', 'color': 'red'},
        ],
      }),
      'histogram.svg');

  // Save the results.
  bl.writeCsv(places, 'pca.csv');
  bl.writeCsv(bl.rename(pairs, 'name', 'sample'), 'correlation.csv');
  bl.writeCsv(strength, 'enrichment.csv');
  bl.writeCsv(bl.rename(bins, 'name', 'bin'), 'vst.csv');
  print('saved pca.csv correlation.csv enrichment.csv vst.csv pca.svg heatmap.svg wt_rank.svg cko_rank.svg histogram.svg');
}
