// How do depth and quality vary along the genome? One table of variant calls,
// drawn layer by layer as ggplot2 draws it.
// Three E. coli samples of one population, after 5,000, 15,000 and 50,000
// generations. One row per variant of a sample.
import 'package:biolang/biolang.dart';

double mean(Iterable<num> xs) => xs.reduce((a, b) => a + b) / xs.length;

void main() {
  final bl = BioLang.open().session();
  final table = bl.toTable(bl.readCsv('data/combined_tidy_vcf.csv'));
  final variants = table.toRecords();
  print('variants ${variants.length}');
  num of(Map<String, Object?> v, String c) => v[c] as num;
  void plot(Map<String, Object?> options, String file) =>
      bl.saveSvg(bl.layeredPlot(table, {'width': 700, 'height': 500, ...options}), file);

  // Plot the read depth along the genome.
  // Each variant is a point: its position (POS) across, its read depth (DP) up.
  final depth = {'x': 'POS', 'y': 'DP'};
  plot({...depth, 'layers': [{'geom': 'point'}]}, 'depth.svg');
  // Points half see-through show where they pile up, and a colour can be set for all.
  plot({...depth, 'layers': [{'geom': 'point', 'alpha': 0.5}]}, 'depth_alpha.svg');
  plot({...depth, 'layers': [{'geom': 'point', 'alpha': 0.5, 'color': 'blue'}]}, 'depth_blue.svg');
  final deepest = variants.reduce((top, v) => of(v, 'DP') > of(top, 'DP') ? v : top);
  print('deepest ${deepest['DP']} at ${deepest['POS']}');

  // Colour the points by sample.
  // A column mapped to colour gives each sample its own, and a legend.
  final bySample = {...depth, 'color_by': 'sample_id'};
  plot({...bySample, 'layers': [{'geom': 'point', 'alpha': 0.5}]}, 'depth_samples.svg');
  // Lines join each sample's variants in order of position.
  plot({...bySample, 'layers': [{'geom': 'line', 'alpha': 0.5}]}, 'depth_lines.svg');

  // Name the axes and give the plot a title.
  final labelled = <String, Object?>{
    ...bySample, 'xlabel': 'Base Pair Position', 'ylabel': 'Read Depth (DP)',
    'layers': [{'geom': 'point', 'alpha': 0.5}],
  };
  plot(labelled, 'depth_labels.svg');
  plot({...labelled, 'title': 'Read Depth vs. Position'}, 'depth_title.svg');
  // The same for mapping quality (MQ), and the first plot again in another typeface.
  final quality = <String, Object?>{
    'x': 'POS', 'y': 'MQ', 'color_by': 'sample_id', 'xlabel': 'Base Pair Position',
    'ylabel': 'Mapping Quality (MQ)', 'layers': [{'geom': 'point'}],
  };
  plot(quality, 'quality.svg');
  plot({...labelled, 'title': 'Read Depth vs. Position', 'font_family': 'Bookman'}, 'depth_font.svg');

  // Split the plot into one panel for each sample.
  // Panels side by side, as facet_grid(~ sample_id), or one above another, as facet_grid(sample_id ~ .).
  plot({...quality, 'facet_by': 'sample_id', 'facet_layout': 'columns'}, 'quality_columns.svg');
  plot({...quality, 'facet_by': 'sample_id', 'facet_layout': 'rows'}, 'quality_rows.svg');
  // A white background without grid lines, as theme_bw() and no panel grid.
  plot({
    ...quality, 'facet_by': 'sample_id', 'facet_layout': 'rows', 'theme': 'bw',
    'vertical_grid': false, 'horizontal_grid': false,
  }, 'quality_white.svg');
  plot({
    'x': 'POS', 'y': 'QUAL', 'color_by': 'sample_id', 'xlabel': 'Base Pair Position',
    'ylabel': 'PHRED-sacled Quality (QUAL)', 'facet_by': 'sample_id', 'facet_layout': 'rows',
    'layers': [{'geom': 'point'}],
  }, 'qual_rows.svg');
  print('calls with MQ below 40: ${variants.where((v) => of(v, 'MQ') < 40).length}');

  // Count the indels of each sample.
  // A bar layer counts the rows of each value of x: here false and true.
  plot({'x': 'INDEL', 'fill_by': 'sample_id', 'facet_by': 'sample_id', 'facet_layout': 'rows',
      'layers': [{'geom': 'bar'}]}, 'indels.svg');
  plot({'x': 'INDEL', 'color_by': 'sample_id', 'legend': false, 'facet_by': 'sample_id', 'facet_layout': 'rows',
      'layers': [{'geom': 'bar'}]}, 'indels_outline.svg');
  final ids = {for (final v in variants) v['sample_id'] as String}.toList()..sort();
  List<Map<String, Object?>> rowsOf(String id) => variants.where((v) => v['sample_id'] == id).toList();
  final indels = [
    for (final id in ids)
      <String, Object?>{
        'sample_id': id,
        'snps': rowsOf(id).where((v) => v['INDEL'] == false).length,
        'indels': rowsOf(id).where((v) => v['INDEL'] == true).length,
      }
  ];
  for (final s in indels) {
    print('${s['sample_id']} ${s['snps']} SNPs ${s['indels']} indels');
  }

  // How is the read depth spread?
  // A density curve is a smoothed histogram whose area is 1.
  plot({'x': 'DP', 'layers': [{'geom': 'density'}]}, 'depth_density.svg');
  plot({'x': 'DP', 'fill_by': 'sample_id', 'theme': 'bw', 'layers': [{'geom': 'density', 'alpha': 0.5}]},
      'depth_density_samples.svg');
  final curve = bl.layeredPlot(table, {'x': 'DP', 'layers': [{'geom': 'density'}], 'format': 'data'}) as Map;
  final data = (((curve['panels'] as List)[0]['layers'] as List)[0]['curves'] as List)[0]['data'] as BlTable;
  final peak = data.toRecords().reduce((top, p) => of(p, 'density') > of(top, 'density') ? p : top);
  print('most common depth about ${of(peak, 'x').toStringAsFixed(1)}');

  // Save the results.
  final samples = [
    for (final id in ids)
      <String, Object?>{
        'sample_id': id,
        'variants': rowsOf(id).length,
        'mean_DP': mean(rowsOf(id).map((v) => of(v, 'DP'))),
        'mean_MQ': mean(rowsOf(id).map((v) => of(v, 'MQ'))),
        'mean_QUAL': mean(rowsOf(id).map((v) => of(v, 'QUAL'))),
      }
  ];
  bl.writeCsv(BlTable.fromRecords(indels), 'indels.csv');
  bl.writeCsv(BlTable.fromRecords(samples), 'samples.csv');
  print('saved indels.csv samples.csv and 17 plots');
}
