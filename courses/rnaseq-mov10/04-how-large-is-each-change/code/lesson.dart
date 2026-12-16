// How large is each change, and how sure is it? A gene with few reads can
// show a large change by chance; shrinking says how large it surely is.
// Counts of study GSE50499: three control samples, two with MOV10 knocked down
// and three that make too much of it.
import 'package:biolang/biolang.dart';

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
  print('genes ${counts.rows.length} samples ${samples.rows.length}');

  // Test the overexpression against the control.
  final design = bl.modelMatrix(samples, '~ group', {
    'rows': 'sample',
    'reference': {'group': 'control'}
  });
  final fit = bl.nbFit(counts, design);
  final test = bl.nbTest(fit, 'groupoverexpression', {'alpha': 0.05}) as Map;
  final s = test['summary'] as Map;
  print('no reads: ${s['no_counts']} genes');
  print('an outlying count: ${s['outliers']} genes');
  print('too few reads to count: ${s['low_mean']} genes');
  print('change: ${s['significant']} genes, ${s['up']} up and ${s['down']} down');

  // Shrink the changes where the evidence is weak.
  final shrunk = ((bl.nbShrink(fit, 'groupoverexpression') as Map)['results'] as BlTable).toRecords();
  // Both tables have a row for each gene, in the same order.
  final results = (test['results'] as BlTable).toRecords();
  final genes = [
    for (var i = 0; i < results.length; i++)
      {...results[i], 'shrunk': shrunk[i]['log2fc'], 'shrunk_sd': shrunk[i]['posterior_sd']}
  ];
  final tested = genes.where((g) => g['padj'] != null).toList();
  int doubled(String column) => tested.where((g) => (g[column] as num).abs() > 1).length;
  print('more than doubled or halved: ${doubled('log2fc')} genes, ${doubled('shrunk')} after shrinking');

  // Draw the changes against the mean level.
  // As DESeq2's plotMA draws them: genes with padj below 0.05 in blue,
  // and changes beyond 2 as triangles at the edge.
  final columns = [...results.first.keys, 'shrunk', 'shrunk_sd'];
  final table = BlTable(columns, [
    for (final g in genes) [for (final c in columns) g[c]]
  ]);
  Object? ma(String column, String title) => bl.maPlot(table, {
        'a': 'base_mean',
        'm': column,
        'alpha': 0.05,
        'y_limits': [-2, 2],
        'x_scale': 'log10',
        'xlabel': 'mean of normalized counts',
        'ylabel': 'log2 fold change',
        'title': title
      });
  bl.savePng(ma('log2fc', 'Overexpression against control'), 'ma.png');
  bl.savePng(ma('shrunk', 'The same changes, shrunk'), 'ma_shrunk.png');

  // Save the results.
  final saved = ['gene', 'base_mean', 'log2fc', 'se', 'pvalue', 'padj', 'shrunk', 'shrunk_sd'];
  bl.writeCsv(BlTable(saved, [for (final g in genes) [for (final c in saved) g[c]]]), 'overexpression.csv');
  print('saved overexpression.csv and the plots');
  bl.close();
}
