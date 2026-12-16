// Which variants did each sample get? A table of variant calls, the bases
// the SNPs change to, and the counts that sum up each sample.
// Three E. coli samples from a long-term evolution experiment, each called
// against the ancestor's genome. One row per variant of a sample.
import 'dart:math';

import 'package:biolang/biolang.dart';

/// A number as BioLang prints it: a whole number without ".0".
String text(num x) => x == x.roundToDouble() ? x.toInt().toString() : x.toString();

num median(List<num> xs) {
  final s = [...xs]..sort();
  final half = s.length ~/ 2;
  return s.length.isOdd ? s[half] : (s[half - 1] + s[half]) / 2;
}

void main() {
  final bl = BioLang.open().session();
  final variants = bl.toTable(bl.readCsv('data/combined_tidy_vcf.csv')).toRecords();
  print('variants ${variants.length} columns ${variants.first.length}');
  num of(Map<String, Object?> v, String c) => v[c] as num;

  // Which bases do the SNPs change to?
  // A SNP's ALT is one base; an indel's is longer. Bars as R's plot() of a factor draws them.
  final snps = [
    for (final v in variants)
      if (['A', 'C', 'G', 'T'].contains(v['ALT'])) {'ALT': v['ALT']}
  ];
  final counts = <String, int>{};
  for (final s in snps) {
    counts.update(s['ALT'] as String, (n) => n + 1, ifAbsent: () => 1);
  }
  final bases = [
    for (final b in counts.keys.toList()..sort()) {'base': b, 'count': counts[b]}
  ];
  for (final b in bases) {
    print('${b['base']} ${b['count']}');
  }
  Object? bars(List<Object?> levels) => bl.layeredPlot(BlTable.fromRecords(snps), {
        'x': 'ALT', 'x_levels': levels, 'theme': 'base', 'width': 504, 'height': 504,
        'xlabel': '', 'ylabel': '', 'legend': false, 'layers': [{'geom': 'bar'}],
      });
  bl.saveSvg(bars([for (final b in bases) b['base']]), 'snps.svg');
  // The same bars from the rarest base to the commonest.
  final rising = [...bases]..sort((a, b) => (a['count'] as int).compareTo(b['count'] as int));
  bl.saveSvg(bars([for (final b in rising) b['base']]), 'snps_ordered.svg');
  print('rarest ${rising.first['base']} commonest ${rising[3]['base']}');

  // Which calls pass a filter?
  // Each filter keeps the rows for which its test is true.
  final first = variants.where((v) => v['sample_id'] == 'SRR2584863').toList();
  print('SRR2584863 ${first.length}');
  print('SRR2584863 with QUAL >= 100: ${first.where((v) => of(v, 'QUAL') >= 100).length}');
  print('SRR2584863 with MQ >= 50 or QUAL >= 100: ${first.where((v) => of(v, 'MQ') >= 50 || of(v, 'QUAL') >= 100).length}');
  final window = variants.where((v) =>
      of(v, 'POS') >= 1e6 && of(v, 'POS') <= 2e6 && of(v, 'QUAL') > 200 && v['INDEL'] == false);
  print('SNPs between 1 and 2 Mb with QUAL > 200: ${window.length}');

  // How sure is each call?
  // QUAL is PHRED-scaled: the chance that the site does not vary is 10^(-QUAL/10).
  final sure = [for (final v in variants) {...v, 'POLPROB': 1 - pow(10, -of(v, 'QUAL') / 10)}];
  final least = sure.reduce((low, v) => of(v, 'POLPROB') < of(low, 'POLPROB') ? v : low);
  print('least sure: QUAL ${text(of(least, 'QUAL'))} POLPROB ${of(least, 'POLPROB').toStringAsFixed(4)}');

  // How many variants does each sample have, and how deep are they?
  // DP is the number of reads that cover the site.
  final ids = {for (final v in variants) v['sample_id'] as String}.toList()..sort();
  final samples = [
    for (final id in ids)
      () {
        final rows = variants.where((v) => v['sample_id'] == id).toList();
        final depth = [for (final v in rows) of(v, 'DP')];
        return <String, Object?>{
          'sample_id': id,
          'variants': rows.length,
          'indels': rows.where((v) => v['INDEL'] == true).length,
          'mean_DP': depth.reduce((a, b) => a + b) / depth.length,
          'median_DP': median(depth),
          'min_DP': depth.reduce(min),
          'max_DP': depth.reduce(max),
        };
      }()
  ];
  for (final s in samples) {
    print('${s['sample_id']} ${s['variants']} variants, ${s['indels']} indels, '
        'mean DP ${(s['mean_DP'] as num).toStringAsFixed(2)}');
  }
  print('indels ${variants.where((v) => v['INDEL'] == true).length}');

  // Save the results.
  bl.writeCsv(BlTable.fromRecords(bases), 'alt_bases.csv');
  bl.writeCsv(BlTable.fromRecords(samples), 'samples.csv');
  print('saved alt_bases.csv samples.csv snps.svg snps_ordered.svg');
}
