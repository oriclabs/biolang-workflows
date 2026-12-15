// Which genes change when cells make more, or less, of the protein MOV10?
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

  // Compare every group with the control.
  final design = bl.modelMatrix(samples, '~ group', {
    'rows': 'sample',
    'reference': {'group': 'control'}
  });
  final fit = bl.nbFit(counts, design);
  final factors = (fit['size_factors'] as List).cast<double>();
  print('size factors ${factors.map((f) => f.toStringAsFixed(4)).join(' ')}');

  // How many genes change in each group?
  final tables = <String, BlTable>{}, results = <String, List<Map<String, Object?>>>{};
  for (final group in ['overexpression', 'knockdown']) {
    final test = bl.nbTest(fit, 'group$group', {'alpha': 0.05});
    tables[group] = test['results'] as BlTable;
    final tested = tables[group]!.toRecords().where((g) => g['padj'] != null).toList();
    final found = tested.where((g) => (g['padj'] as double) < 0.05).toList();
    final up = found.where((g) => (g['log2fc'] as double) > 0).length;
    print('$group: ${found.length} genes change, $up up and ${found.length - up} down');
    results[group] = tested;
  }

  // Genes that differ between any of the three groups.
  final same = bl.modelMatrix(samples, '~ 1', {'rows': 'sample'});
  final any = bl.nbTest(fit, {'reduced': same}, {'alpha': 0.05});
  print('any difference: ${(any['summary'] as Map)['significant']} genes');

  // The surest changes of the overexpression.
  print('gene log2fc stat');
  double size(Map<String, Object?> g) => (g['stat'] as double).abs();
  final surest = results['overexpression']!..sort((a, b) => size(b).compareTo(size(a)));
  for (final g in surest.take(5)) {
    print('${g['gene']} ${(g['log2fc'] as double).toStringAsFixed(3)} ${(g['stat'] as double).toStringAsFixed(1)}');
  }

  // Save every gene.
  tables['any'] = any['results'] as BlTable;
  tables.forEach((name, table) => bl.writeCsv(table, '$name.csv'));
  print('saved overexpression.csv knockdown.csv any.csv');
  bl.close();
}
