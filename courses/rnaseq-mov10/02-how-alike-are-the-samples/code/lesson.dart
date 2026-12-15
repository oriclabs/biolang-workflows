// Are the samples what they say they are? Samples of one group should be alike,
// and the groups should be the largest difference between them.
// Counts of study GSE50499: three control samples, two with MOV10 knocked down
// and three that make too much of it.
import 'dart:math';

import 'package:biolang/biolang.dart';

double variance(List<double> xs) {
  final mean = xs.reduce((a, b) => a + b) / xs.length;
  return xs.fold(0.0, (a, x) => a + (x - mean) * (x - mean)) / (xs.length - 1);
}

void main() {
  final bl = BioLang.open().session();
  final counts = bl.readTsv('data/GSE50499_GEO_Ceman_counts.txt.gz');
  final samples = BlTable(['sample', 'group'], [
    ['KD.2', 'knockdown'],
    ['KD.3', 'knockdown'],
    ['OE.1', 'overexpression'],
    ['OE.2', 'overexpression'],
    ['OE.3', 'overexpression'],
    ['IR.1', 'control'],
    ['IR.2', 'control'],
    ['IR.3', 'control'],
  ]);
  final names = samples.rows.map((r) => r[0] as String).toList();
  final groups = samples.rows.map((r) => r[1] as String).toList();
  print('genes ${counts.rows.length} samples ${samples.rows.length}');

  // Put the counts on a scale where a gene's spread does not grow with its level.
  final level = bl.vst(counts);
  final genes = bl.toTable(level);
  final values = genes.rows.map((r) => r.skip(1).cast<double>().toList()).toList();

  // The principal components of the 500 genes that vary the most.
  final spread = values.map(variance).toList();
  final order = List.generate(values.length, (i) => i)
    ..sort((a, b) => spread[b].compareTo(spread[a]) != 0 ? spread[b].compareTo(spread[a]) : a.compareTo(b));
  final top = order.take(500).toList();
  final p = bl.pca(List.generate(names.length, (j) => top.map((i) => values[i][j]).toList()), 2);
  final share = (p['explained_variance_ratio'] as List).cast<double>();
  print('PC1 ${(share[0] * 100).toStringAsFixed(1)}% PC2 ${(share[1] * 100).toStringAsFixed(1)}%');
  final scores = (p['scores'] as List).map((r) => (r as List).cast<double>()).toList();
  // The sign of a component means nothing: turn each so that OE.1 is positive.
  final turn = [0, 1].map((c) => scores[2][c] < 0 ? -1.0 : 1.0).toList();
  final places = BlTable(['sample', 'group', 'PC1', 'PC2'], [
    for (var i = 0; i < names.length; i++) [names[i], groups[i], scores[i][0] * turn[0], scores[i][1] * turn[1]],
  ]);
  for (final s in places.rows) {
    print('${s[0]} ${s[1]} ${(s[2] as double).toStringAsFixed(2)} ${(s[3] as double).toStringAsFixed(2)}');
  }
  bl.saveSvg(bl.pcaPlot(places, {
        'precomputed': true,
        'color': 'group',
        'title': 'Samples',
        'pc1_variance_percent': share[0] * 100,
        'pc2_variance_percent': share[1] * 100
      }), 'pca.svg');

  // How alike is every pair of samples, over all genes?
  final alike = bl.corMatrix(level);
  final pairs = bl.toTable(alike);
  var least = double.infinity;
  for (var i = 0; i < names.length; i++) {
    for (var j = 0; j < names.length; j++) {
      if (i != j && groups[i] == groups[j]) least = min(least, pairs.rows[i][j + 1] as double);
    }
  }
  print('least alike in a group: ${least.toStringAsFixed(4)}');
  bl.saveSvg(bl.clusteredHeatmap(alike, {'order': 'hierarchical', 'title': 'Correlation of the samples'}), 'heatmap.svg');

  // Save the results.
  bl.writeCsv(places, 'pca.csv');
  bl.writeCsv(bl.rename(pairs, 'name', 'sample'), 'correlation.csv');
  bl.writeCsv(bl.rename(genes, 'name', 'gene'), 'vst.csv');
  print('saved pca.csv correlation.csv vst.csv pca.svg heatmap.svg');
  bl.close();
}
