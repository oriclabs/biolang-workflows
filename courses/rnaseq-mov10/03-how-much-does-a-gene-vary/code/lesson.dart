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

  // Look at how the counts are spread.
  // Most genes have few reads and a few very many. Between samples of one group,
  // a count would vary as much as its mean if it were Poisson: the red line.
  final oe1 = counts.columns.indexOf('OE.1');
  bl.saveSvg(
      bl.histogram([for (final r in counts.rows) r[oe1] as num], {
        'bins': 200, 'theme': 'ggplot', 'title': '', 'xlabel': 'Raw expression counts',
        'ylabel': 'Number of genes', 'width': 600, 'height': 400,
      }),
      'counts.svg');
  final controls = [for (final s in ['IR.1', 'IR.2', 'IR.3']) counts.columns.indexOf(s)];
  final spread = BlTable(['gene', 'mean_counts', 'variance_counts'], [
    for (final r in counts.rows)
      () {
        final values = [for (final c in controls) (r[c] as num).toDouble()];
        final mean = values.fold<double>(0, (a, v) => a + v) / values.length;
        final variance = values.fold<double>(0, (a, v) => a + (v - mean) * (v - mean)) / (values.length - 1);
        return [r[0], mean, variance];
      }(),
  ]);
  final read = spread.rows.where((r) => (r[1] as double) > 0).toList();
  print('variance over mean, median of ${read.length} genes: '
      '${median([for (final r in read) (r[2] as double) / (r[1] as double)]).toStringAsFixed(2)}');
  bl.savePng(
      bl.layeredPlot(spread, {
        'x': 'mean_counts', 'y': 'variance_counts', 'x_scale': 'log10', 'y_scale': 'log10',
        'x_limits': [1, 1e9], 'y_limits': [1, 1e9], 'expand': 0.05, 'x_breaks': [100, 100000, 100000000],
        'y_breaks': [100, 100000, 100000000], 'theme': 'grey', 'width': 600, 'height': 400, 'names': false,
        'layers': [
          {'geom': 'point'},
          {'geom': 'abline', 'intercept': 0, 'slope': 1, 'color': 'red', 'linewidth': 1.5},
        ],
      }),
      'mean_variance.png');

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
  // As DESeq2's plotDispEsts draws them: each gene's own estimate in black, the
  // curve in red, the final values in blue, those that kept their own circled.
  bl.savePng(bl.dispersionPlot(fit), 'dispersions.png');

  // Save the results.
  bl.writeCsv(spread, 'spread.csv');
  bl.writeCsv(normalized, 'normalized.csv');
  bl.writeCsv(bl.select(genes, ['gene', 'base_mean', 'gene_dispersion', 'trend_dispersion', 'dispersion']), 'dispersions.csv');
  print('saved spread.csv normalized.csv dispersions.csv and the plots');
  bl.close();
}
