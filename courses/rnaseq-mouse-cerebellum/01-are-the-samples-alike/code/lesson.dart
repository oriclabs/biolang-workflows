// Are the samples alike? Read counts of mouse cerebellum, before and 4 and 8
// days after influenza infection, looked at before any test.
// Study GSE96870: 22 samples, female and male mice at day 0, 4 and 8.
import 'dart:math';

import 'package:biolang/biolang.dart';

double mean(List<double> xs) => xs.reduce((a, b) => a + b) / xs.length;

double variance(List<double> xs) {
  final m = mean(xs);
  return xs.fold(0.0, (a, x) => a + (x - m) * (x - m)) / (xs.length - 1);
}

double median(List<double> xs) {
  final s = [...xs]..sort();
  final h = s.length ~/ 2;
  return s.length.isOdd ? s[h] : (s[h - 1] + s[h]) / 2;
}

// R's quantile, type 7.
double quantile(List<double> xs, double p) {
  final s = [...xs]..sort();
  final h = (s.length - 1) * p;
  final lo = h.floor();
  return s[lo] + (h - lo) * (s[min(lo + 1, s.length - 1)] - s[lo]);
}

/// The rows in order: by `key` falling, ties in their first order.
List<int> falling(List<double> key) => List.generate(
  key.length,
  (i) => i,
)..sort((a, b) => key[b] != key[a] ? key[b].compareTo(key[a]) : a.compareTo(b));

void main() {
  final bl = BioLang.open().session();
  final countsAll = bl.readCsv('data/GSE96870_counts_cerebellum.csv.gz');
  final sampleTable = bl.readCsv('data/GSE96870_coldata_cerebellum.csv');
  final genesInfo = bl.readTsv('data/GSE96870_rowranges.tsv.gz');
  print('genes ${countsAll.rows.length} samples ${sampleTable.rows.length}');

  // Put the samples in order and name them.
  // The course orders them by group, female before male, day 0 to day 8, and
  // names each by sex, day and mouse.
  final groups = [
    'Female_Day0',
    'Male_Day0',
    'Female_Day4',
    'Male_Day4',
    'Female_Day8',
    'Male_Day8',
  ];
  String col(List<Object?> row, String name) =>
      row[sampleTable.columns.indexOf(name)].toString();
  final order = List.generate(sampleTable.rows.length, (i) => i);
  int rank(int i) => groups.indexOf(
    '${col(sampleTable.rows[i], 'sex')}_${col(sampleTable.rows[i], 'time')}',
  );
  order.sort(
    (a, b) => rank(a) != rank(b) ? rank(a).compareTo(rank(b)) : a.compareTo(b),
  );
  final info = order.map((i) => sampleTable.rows[i]).toList();
  final names = info.map((r) => col(r, 'sample')).toList();
  final sex = info.map((r) => col(r, 'sex')).toList();
  final time = info.map((r) => col(r, 'time')).toList();
  final group = [for (var i = 0; i < info.length; i++) '${sex[i]}_${time[i]}'];
  final labels = [
    for (var i = 0; i < info.length; i++)
      '${group[i]}_${col(info[i], 'mouse')}',
  ];
  print('every sample has counts: ${names.every(countsAll.columns.contains)}');

  // Leave out genes with too few reads.
  // A gene needs more than 5 reads over all 22 samples.
  final at = names.map(countsAll.columns.indexOf).toList();
  final geneAt = countsAll.columns.indexOf('gene');
  List<double> readsOf(List<Object?> row) =>
      at.map((j) => (row[j] as num).toDouble()).toList();
  final total = countsAll.rows
      .map((r) => readsOf(r).reduce((a, b) => a + b))
      .toList();
  final keptRows = [
    for (var i = 0; i < total.length; i++)
      if (total[i] > 5) countsAll.rows[i],
  ];
  print('genes with more than 5 reads: ${keptRows.length}');
  print(
    'more than 10: ${total.where((t) => t > 10).length}, more than 20: ${total.where((t) => t > 20).length}',
  );
  final kindOf = {
    for (final g in genesInfo.rows)
      g[genesInfo.columns.indexOf('gene')]:
          g[genesInfo.columns.indexOf('gbkey')],
  };
  final tally = <String, int>{};
  for (final g in keptRows) {
    final k = kindOf[g[geneAt]];
    if (k != null) tally[k.toString()] = (tally[k.toString()] ?? 0) + 1;
  }
  final kinds = tally.keys.toList()..sort();
  for (final k in kinds) {
    print('  $k: ${tally[k]}');
  }
  final reads = keptRows.map(readsOf).toList();
  final counts = BlTable(
    ['gene', ...names],
    [
      for (var i = 0; i < keptRows.length; i++)
        [keptRows[i][geneAt], ...reads[i]],
    ],
  );

  // Compare the library sizes.
  // The reads counted in each sample, in millions, coloured by group.
  final lib = List.generate(
    names.length,
    (j) => reads.fold(0.0, (a, r) => a + r[j]),
  );
  bl.saveSvg(
    bl.layeredPlot(
      BlTable(
        ['Label', 'Group', 'libSize'],
        [
          for (var i = 0; i < names.length; i++)
            [labels[i], group[i], lib[i] / 1000000],
        ],
      ),
      {
        'x': 'Label',
        'y': 'libSize',
        'fill_by': 'Group',
        'x_levels': labels,
        'color_levels': groups,
        'legend_title': 'Group',
        'layers': [
          {'geom': 'col'},
        ],
        'theme': 'bw',
        'xlabel': 'Sample',
        'ylabel': 'Total count in millions',
        'x_tick_angle': 45,
        'x_tick_hjust': 1,
        'x_tick_vjust': 1,
        'width': 700,
        'height': 700,
      },
    ),
    'lib_size.svg',
  );
  print(
    'library sizes from ${(lib.reduce(min) / 1000000).toStringAsFixed(1)} '
    'to ${(lib.reduce(max) / 1000000).toStringAsFixed(1)} million',
  );

  // Work out the size factors.
  // DESeq2's median of ratios: each sample against the geometric mean of every gene.
  final factors = bl.sizeFactors(counts).cast<double>();
  print('size factors ${factors.map((f) => f.toStringAsFixed(4)).join(' ')}');
  bl.saveSvg(
    bl.layeredPlot(
      BlTable(
        ['Group', 'libSize', 'sizeFactor'],
        [
          for (var i = 0; i < names.length; i++) [group[i], lib[i], factors[i]],
        ],
      ),
      {
        'x': 'libSize',
        'y': 'sizeFactor',
        'color_by': 'Group',
        'color_levels': groups,
        'layers': [
          {'geom': 'point', 'size': 5},
        ],
        'theme': 'bw',
        'minor_grid': true,
        'xlabel': 'Library size',
        'ylabel': 'Size factor',
        'width': 700,
        'height': 700,
      },
    ),
    'size_factors.svg',
  );

  // See how the spread grows with the mean.
  // meanSdPlot of vsn: each gene's standard deviation over the samples against
  // its mean, counted in hexagons, with the running median in red.
  void meanSd(List<List<double>> rows, String file) {
    final means = rows.map(mean).toList();
    final sds = rows.map((r) => sqrt(variance(r))).toList();
    // The running median: genes ranked by mean, the median sd in windows of
    // a tenth of them, every fortieth.
    final byMean = List.generate(rows.length, (i) => i)
      ..sort(
        (a, b) => means[a] != means[b]
            ? means[a].compareTo(means[b])
            : a.compareTo(b),
      );
    final rankedSd = byMean.map((i) => sds[i]).toList();
    final n = rows.length;
    final mids = [for (var i = 1; i < 40; i++) i * 0.025];
    final line = {
      'mean': [for (final m in mids) quantile(means, m)],
      'sd': [
        for (final m in mids)
          median([
            for (var k = 0; k < n; k++)
              if (((k + 1) / n - m).abs() <= 0.05) rankedSd[k],
          ]),
      ],
    };
    bl.saveSvg(
      bl.layeredPlot(
        BlTable(
          ['mean', 'sd'],
          [
            for (var i = 0; i < n; i++) [means[i], sds[i]],
          ],
        ),
        {
          'x': 'mean',
          'y': 'sd',
          'fill_scale': 'log',
          'layers': [
            {'geom': 'hex', 'bins': 50},
            {'geom': 'line', 'data': line, 'color': 'red'},
          ],
          'width': 700,
          'height': 700,
        },
      ),
      file,
    );
  }

  meanSd(reads, 'mean_sd_raw.svg');
  // The variance stabilising transformation evens the spread out, as DESeq2's
  // vst() with its 1000 spread genes.
  final levelTable = bl.toTable(bl.vst(counts, {'nsub': 1000}));
  final level = levelTable.rows
      .map((r) => r.skip(1).map((v) => (v as num).toDouble()).toList())
      .toList();
  meanSd(level, 'mean_sd_vst.svg');

  // Measure how far apart the samples are.
  // Euclidean distances between the samples' transformed levels, clustered.
  final bySample = List.generate(
    names.length,
    (j) => level.map((r) => r[j]).toList(),
  );
  final apart = bl.distMatrix(bl.matrix(bySample), 'euclidean');
  final blues = [
    '#F7FBFF',
    '#DEEBF7',
    '#C6DBEF',
    '#9ECAE1',
    '#6BAED6',
    '#4292C6',
    '#2171B5',
    '#08519C',
    '#08306B',
  ];
  bl.saveSvg(
    bl.clusteredHeatmap(apart, {
      'order': 'hierarchical',
      'distance': 'given',
      'linkage': 'complete',
      'style': 'complexheatmap',
      'row_labels': labels,
      'col_labels': labels,
      'colors': blues,
      'legend_title': 'Euclidean\ndistance',
      'column_annotations': {'sex': sex, 'time': time},
      'annotation_order': ['sex', 'time'],
      'annotation_side': 'bottom',
      'annotation_colors': {
        'sex': {'Female': 'red', 'Male': 'blue'},
        'time': {'Day0': 'yellow', 'Day4': 'forestgreen', 'Day8': '#A020F0'},
      },
      'width': 700,
      'height': 700,
    }),
    'distances.svg',
  );
  final d = bl
      .toTable(apart)
      .rows
      .map((r) => r.map((v) => (v as num).toDouble()).toList())
      .toList();
  var sameGroup = 0;
  for (var i = 0; i < names.length; i++) {
    var nearest = -1;
    for (var j = 0; j < names.length; j++) {
      if (j != i && (nearest < 0 || d[i][j] < d[i][nearest])) nearest = j;
    }
    if (group[i] == group[nearest]) sameGroup++;
  }
  print(
    'samples whose nearest is of their own group: $sameGroup of ${names.length}',
  );

  // Find the main directions of variation.
  // PCA of the 500 genes whose levels vary most, centred, as DESeq2's plotPCA.
  Map<String, dynamic> topPca(List<List<double>> rows) {
    final top = falling(rows.map(variance).toList()).take(500).toList();
    return bl.pca(
      List.generate(names.length, (j) => top.map((i) => rows[i][j]).toList()),
      2,
    );
  }

  // A component's sign means nothing: turn each so Female_Day0_9 lies below
  // and left, as in the course.
  final first = labels.indexOf('Female_Day0_9');
  List<List<double>> placesOf(Map<String, dynamic> p) {
    final scores = (p['scores'] as List)
        .map((r) => (r as List).cast<double>())
        .toList();
    final turn = [0, 1].map((c) => scores[first][c] > 0 ? -1.0 : 1.0).toList();
    return scores.map((s) => [s[0] * turn[0], s[1] * turn[1]]).toList();
  }

  final p = topPca(level);
  final share = (p['explained_variance_ratio'] as List).cast<double>();
  print(
    'PC1 ${(share[0] * 100).toStringAsFixed(1)}% PC2 ${(share[1] * 100).toStringAsFixed(1)}% of the variance',
  );
  final places = placesOf(p);
  Map<String, Object> axes(List<double> share) => {
    'xlabel': 'PC1: ${(share[0] * 100).round()}% variance',
    'ylabel': 'PC2: ${(share[1] * 100).round()}% variance',
    'theme': 'minimal',
    'minor_grid': true,
    'coord_fixed': true,
    'layers': [
      {'geom': 'point', 'size': 5},
    ],
    'width': 700,
    'height': 700,
  };
  BlTable placed(
    List<List<double>> at,
    List<String> sexes,
    List<String> days,
    List<String> who,
  ) => BlTable(
    ['sample', 'sex', 'time', 'libSize', 'PC1', 'PC2'],
    [
      for (var i = 0; i < names.length; i++)
        [who[i], sexes[i], days[i], lib[i] / 1000000, at[i][0], at[i][1]],
    ],
  );
  bl.saveSvg(
    bl.layeredPlot(placed(places, sex, time, names), {
      'x': 'PC1',
      'y': 'PC2',
      'color_by': 'sex',
      'shape_by': 'time',
      'palette': {'Male': 'blue', 'Female': 'red'},
      ...axes(share),
    }),
    'pca.svg',
  );
  // The exercise: the groups renamed sampleA to sampleF and the days shuffled,
  // as if each "sample" were one donor measured at several times.
  final shuffle = [
    9,
    4,
    7,
    1,
    2,
    22,
    12,
    3,
    18,
    10,
    6,
    21,
    17,
    20,
    19,
    13,
    14,
    5,
    11,
    16,
    8,
    15,
  ];
  final letters = [
    'sampleA',
    'sampleB',
    'sampleC',
    'sampleD',
    'sampleE',
    'sampleF',
  ];
  final donors = group.map((g) => letters[groups.indexOf(g)]).toList();
  final shuffled = shuffle.map((i) => time[i - 1]).toList();
  bl.saveSvg(
    bl.layeredPlot(placed(places, sex, shuffled, donors), {
      'x': 'PC1',
      'y': 'PC2',
      'color_by': 'sample',
      'shape_by': 'time',
      ...axes(share),
    }),
    'pca_exercise.svg',
  );

  // Colour the samples by library size.
  // On the transformed levels the library size does not line up with the
  // components; on the raw counts it is the first one.
  final bySize = {
    'x': 'PC1',
    'y': 'PC2',
    'color_by': 'libSize',
    'palette': 'viridis',
    'legend_title': 'Total count in millions',
  };
  bl.saveSvg(
    bl.layeredPlot(placed(places, sex, time, names), {
      ...bySize,
      ...axes(share),
    }),
    'pca_lib.svg',
  );
  final raw = topPca(reads);
  final rawShare = (raw['explained_variance_ratio'] as List).cast<double>();
  print(
    'raw counts: PC1 ${(rawShare[0] * 100).toStringAsFixed(1)}% PC2 ${(rawShare[1] * 100).toStringAsFixed(1)}%',
  );
  bl.saveSvg(
    bl.layeredPlot(placed(placesOf(raw), sex, time, names), {
      ...bySize,
      ...axes(rawShare),
    }),
    'pca_lib_counts.svg',
  );

  // Save the results.
  bl.writeCsv(
    BlTable(
      [
        'sample',
        'label',
        'group',
        'lib_size_millions',
        'size_factor',
        'PC1',
        'PC2',
      ],
      [
        for (var i = 0; i < names.length; i++)
          [
            names[i],
            labels[i],
            group[i],
            lib[i] / 1000000,
            factors[i],
            places[i][0],
            places[i][1],
          ],
      ],
    ),
    'samples.csv',
  );
  bl.writeCsv(
    BlTable(
      ['gbkey', 'genes'],
      [
        for (final k in kinds) [k, tally[k]],
      ],
    ),
    'gene_types.csv',
  );
  print('saved samples.csv, gene_types.csv and the plots');
  bl.close();
}
