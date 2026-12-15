// Are the peaks good? A peak file first, then the quality of every sample.
// ChIP-seq of H3K27ac in mouse cortex: three normal (WT) samples and three
// without PRDM16 (cKO), each with an input sample of the same chromatin.
import 'dart:math';

import 'package:biolang/biolang.dart';

num least(Iterable<num> xs) => xs.reduce(min);

/// A number as BioLang prints it: a whole number without ".0".
String text(num x) => x == x.roundToDouble() ? x.toInt().toString() : x.toString();
num most(Iterable<num> xs) => xs.reduce(max);

void main() {
  final bl = BioLang.open().session();
  final metrics = bl.toTable(bl.readCsv('data/metrics.csv')).toRecords();
  print('samples ${metrics.length}');

  // Read a peak file and see what each peak holds.
  // A narrowPeak file is BED with four more columns; it has no header line.
  final peaks = bl.readTsv('data/WT_H3K27ac_ChIPseq_REP1_peaks.narrowPeak.gz', {'header': false}).toRecords();
  final widths = [for (final p in peaks) (p['col3'] as num) - (p['col2'] as num)]..sort();
  final half = widths.length ~/ 2;
  print('peaks ${peaks.length}');
  print('median width ${(widths.length.isOdd ? widths[half] : (widths[half - 1] + widths[half]) / 2).toStringAsFixed(0)}');
  print('widest ${widths.last}');
  final top = peaks.reduce((best, p) => (p['col7'] as num) > (best['col7'] as num) ? p : best);
  print('strongest ${top['col1']}:${(top['col2'] as num) + (top['col10'] as num)}');

  // Did every sample get enough reads, and did they map?
  // Samples in R's order (letters before case), last first, as the course's plots show them.
  Object? bars(List<Map<String, Object?>> table, String y, String title, String axis, List<Object?> more, bool legend) {
    final order = [for (final r in table) r['sample'] as String]
      ..sort((a, b) => b.toLowerCase().compareTo(a.toLowerCase()));
    return bl.layeredPlot(BlTable.fromRecords(table), {
      'x': 'sample', 'y': y, 'flip': true, 'x_levels': order,
      'theme': 'bw', 'minor_grid': true, 'width': 700, 'height': 450,
      'title': title, 'title_align': 'center', 'xlabel': '', 'ylabel': axis,
      'legend': legend, 'legend_title': 'Antibody', 'legend_title_align': 'center',
      'layers': [{'geom': 'col', 'fill_by': 'antibody'}, ...more],
    });
  }

  Map<String, Object?> dashed(num at, String colour) =>
      {'geom': 'hline', 'yintercept': at, 'color': colour, 'linetype': 'dashed', 'linewidth': 1.5};
  final qc = [for (final r in metrics) {...r, 'millions': (r['total_reads'] as num) / 1e6}];
  bl.saveSvg(bars(qc, 'millions', 'Total reads', 'Millions of reads', [dashed(20, 'black')], true), 'total_reads.svg');
  bl.saveSvg(bars(qc, 'mapped_reads_pct', 'Mapping Rate', 'Percent of Reads Mapped', [dashed(70, 'black')], true),
      'mapping_rate.svg');
  print('under 20 million reads: ${qc.where((r) => (r['millions'] as num) < 20).length}');
  print('lowest mapping rate ${text(least(qc.map((r) => r['mapped_reads_pct'] as num)))}%');

  // Is there more signal than noise?
  // Strand cross-correlation and the reads in peaks exist only for the ChIP samples.
  final chip = qc.where((r) => r['antibody'] != 'input').toList();
  num of(Map<String, Object?> r, String c) => r[c] as num;
  bl.saveSvg(bars(chip, 'nsc', 'Normalized Strand Cross-Correlation', 'NSC coefficient', [], false), 'nsc.svg');
  bl.saveSvg(bars(chip, 'rsc', 'Relative Strand Cross-Correlation', 'RSC Coefficient', [], false), 'rsc.svg');
  bl.saveSvg(bars(chip, 'frip', 'Fraction of Reads in Peaks', 'FRiP', [], false), 'frip.svg');
  print('lowest NSC ${least(chip.map((r) => of(r, 'nsc')))} lowest RSC ${least(chip.map((r) => of(r, 'rsc')))}');
  print('FRiP from ${least(chip.map((r) => of(r, 'frip')))} to ${most(chip.map((r) => of(r, 'frip')))}');

  // Is each library complex enough, and are the peak counts alike?
  bl.saveSvg(
      bars(qc, 'nrf', 'Non-Redundant Fraction', 'Non-Redundant Fraction',
          [dashed(0.9, '#00ff00'), dashed(0.8, 'orange'), dashed(0.5, 'red')], true),
      'nrf.svg');
  bl.saveSvg(bars(chip, 'peak_count', 'Number of Peaks', 'Number of Peaks', [], false), 'peaks.svg');
  print('lowest NRF ${least(qc.map((r) => of(r, 'nrf'))).toStringAsFixed(3)}');
  print('peaks from ${text(least(chip.map((r) => of(r, 'peak_count'))))} to ${text(most(chip.map((r) => of(r, 'peak_count'))))}');

  // Save the results.
  // One row per sample, with ENCODE's guidelines for reads, mapping and library complexity.
  String level(num n) => n > 0.9 ? 'ideal' : n >= 0.8 ? 'compliant' : n >= 0.5 ? 'acceptable' : 'concerning';
  final checked = [
    for (final r in qc)
      {
        for (final c in ['sample', 'antibody', 'genotype', 'millions', 'mapped_reads_pct', 'nsc', 'rsc', 'frip', 'nrf', 'peak_count'])
          c: r[c],
        'enough_reads': of(r, 'millions') >= 20,
        'mapped': of(r, 'mapped_reads_pct') >= 70,
        'library': level(of(r, 'nrf')),
      }
  ];
  bl.writeCsv(BlTable.fromRecords(checked), 'quality.csv');
  print('saved quality.csv total_reads.svg mapping_rate.svg nsc.svg rsc.svg frip.svg nrf.svg peaks.svg');
}
