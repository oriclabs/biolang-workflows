// How deeply was each sample sequenced, and how much does each gene vary
// between samples of one group? The model of the first lesson needs both.
// Counts of study GSE50499: three control samples, two with MOV10 knocked down
// and three that make too much of it.
import 'package:biolang/biolang.dart';

double median(List<double> xs) {
  final s = [...xs]..sort();
  final m = s.length ~/ 2;
  return s.length.isOdd ? s[m] : (s[m - 1] + s[m]) / 2;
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
  print('genes ${counts.rows.length} samples ${samples.rows.length}');

  // Correct for how deeply each sample was sequenced.
  final factors = bl.sizeFactors(counts).cast<double>();
  print('size factors ${factors.map((f) => f.toStringAsFixed(4)).join(' ')}');
  final column = [for (final n in names) counts.columns.indexOf(n)];
  final normalized = BlTable(['gene', ...names], [
    for (final r in counts.rows) [r[0], for (var i = 0; i < names.length; i++) (r[column[i]] as num) / factors[i]],
  ]);
  String millions(List<List<num>> rows) => [
        for (var i = 0; i < names.length; i++)
          (rows.fold<double>(0, (a, r) => a + r[i]) / 1000000).toStringAsFixed(2)
      ].join(' ');
  print('reads in millions ${millions([for (final r in counts.rows) [for (final c in column) r[c] as num]])}');
  print('normalized in millions ${millions([for (final r in normalized.rows) r.skip(1).cast<num>().toList()])}');

  // Estimate how much each gene varies.
  final design = bl.modelMatrix(samples, '~ group', {
    'rows': 'sample',
    'reference': {'group': 'control'}
  });
  final fit = bl.nbFit(counts, design);
  final genes = fit['genes'] as BlTable;
  final tested = genes.toRecords().where((g) => g['gene_dispersion'] != null).toList();
  print('genes with reads: ${tested.length}');
  print('kept their own value: ${tested.where((g) => g['dispersion_outlier'] == true).length} genes');
  print('typical dispersion: ${median([for (final g in tested) g['dispersion'] as double]).toStringAsFixed(4)}');

  // Plot the dispersions.
  final points = BlTable(['gene', 'mean', 'dispersion', 'estimate'], [
    for (final g in tested) ...[
      [g['gene'], g['base_mean'], g['gene_dispersion'], "gene's own"],
      [g['gene'], g['base_mean'], g['trend_dispersion'], 'curve'],
      [g['gene'], g['base_mean'], g['dispersion'], 'final'],
    ],
  ]);
  bl.savePng(
      bl.layeredPlot(points, {
        'x': 'mean',
        'y': 'dispersion',
        'color_by': 'estimate',
        'x_scale': 'log10',
        'y_scale': 'log10',
        'layers': [
          {'geom': 'point', 'alpha': 0.3}
        ],
        'title': 'Dispersion of each gene'
      }),
      'dispersions.png');

  // Save the results.
  bl.writeCsv(normalized, 'normalized.csv');
  bl.writeCsv(bl.select(genes, ['gene', 'base_mean', 'gene_dispersion', 'trend_dispersion', 'dispersion']), 'dispersions.csv');
  print('saved normalized.csv dispersions.csv and the plot');
  bl.close();
}
