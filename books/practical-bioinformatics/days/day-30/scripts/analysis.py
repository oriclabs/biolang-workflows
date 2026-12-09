"""Multi-species gene family analysis pipeline."""

import csv
import io
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo


def bl_round(x, places):
    """Round half away from zero, as BioLang does (Python rounds half to even)."""
    whole = int(abs(x) * 10 ** places + 0.5)
    return (whole if x >= 0 else -whole) / 10 ** places


def save_svg(fig, path):
    fig.tight_layout()
    fig.savefig(path, format="svg")
    plt.close(fig)


def dotplot_svg(seq_a, seq_b, path, window=3):
    """A dot wherever a window of seq_a matches a window of seq_b exactly."""
    words = {}
    for j in range(len(seq_b) - window + 1):
        words.setdefault(seq_b[j:j + window], []).append(j)
    xs, ys = [], []
    for i in range(len(seq_a) - window + 1):
        for j in words.get(seq_a[i:i + window], []):
            xs.append(i)
            ys.append(j)
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.scatter(xs, ys, s=2, color="black")
    ax.set(xlim=(0, len(seq_a)), ylim=(len(seq_b), 0), xlabel="Human", ylabel="Ortholog")
    save_svg(fig, path)


def read_fasta(path):
    sequences = []
    current_id = None
    current_seq = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current_id is not None:
                    sequences.append({"id": current_id, "sequence": "".join(current_seq)})
                current_id = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)
    if current_id is not None:
        sequences.append({"id": current_id, "sequence": "".join(current_seq)})
    return sequences


def read_tsv(path):
    rows = []
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            rows.append(row)
    return rows


def write_tsv(rows, path):
    if not rows:
        return
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def get_kmers(seq, k):
    return [seq[i:i+k] for i in range(len(seq) - k + 1)]


def kmer_similarity(seq_a, seq_b, k):
    kmers_a = set(get_kmers(seq_a, k))
    kmers_b = set(get_kmers(seq_b, k))
    shared = len(kmers_a & kmers_b)
    total = len(kmers_a | kmers_b)
    if total == 0:
        return 0.0
    return bl_round(shared / total, 4)


def kmer_distance(seq_a, seq_b, k):
    return bl_round(1.0 - kmer_similarity(seq_a, seq_b, k), 4)


def window_identity(sequences, window_size):
    ref_seq = sequences[0]
    ref_len = len(ref_seq)
    n_seqs = len(sequences)
    results = []
    for start in range(ref_len - window_size + 1):
        end = start + window_size
        match_scores = []
        for pos in range(start, end):
            ref_char = ref_seq[pos]
            match_count = 0
            for si in range(1, n_seqs):
                other = sequences[si]
                if pos < len(other) and other[pos] == ref_char:
                    match_count += 1
            match_scores.append(match_count / (n_seqs - 1))
        avg = sum(match_scores) / len(match_scores)
        results.append({
            "position": start + window_size // 2,
            "conservation": bl_round(avg, 4)
        })
    return results


def domain_divergence(sequences, species_info, orthologs, d_start, d_end):
    ref_seq = sequences[0]
    results = []
    for i in range(1, len(sequences)):
        other = sequences[i]
        end = min(d_end, len(ref_seq), len(other))
        positions = list(range(d_start, end))
        mismatches = sum(1 for p in positions if ref_seq[p] != other[p])
        total = len(positions)
        info = [s for s in species_info if s["seq_id"] == orthologs[i]["id"]][0]
        results.append({
            "species": info["common_name"],
            "divergence_mya": float(info["divergence_mya"]),
            "sub_rate": bl_round(mismatches / total, 4) if total > 0 else 0.0
        })
    return results


def main():
    os.makedirs("data/output", exist_ok=True)

    orthologs = read_fasta("data/orthologs.fasta")
    species_info = read_tsv("data/species_info.tsv")
    domain_annotations = read_tsv("data/domain_annotations.tsv")

    info_map = {s["seq_id"]: s for s in species_info}
    species_names = [info_map[o["id"]]["common_name"] for o in orthologs]
    sequences = [o["sequence"] for o in orthologs]
    n = len(sequences)

    seq_summary = []
    for o in orthologs:
        info = info_map[o["id"]]
        seq_summary.append({
            "species": info["common_name"],
            "length_aa": len(o["sequence"]),
            "divergence_mya": info["divergence_mya"]
        })
    write_tsv(seq_summary, "data/output/sequence_summary.tsv")

    human_protein = sequences[0]
    sim_table = []
    for o in orthologs:
        info = info_map[o["id"]]
        sim_table.append({
            "species": info["common_name"],
            "kmer3_sim": kmer_similarity(human_protein, o["sequence"], 3),
            "kmer5_sim": kmer_similarity(human_protein, o["sequence"], 5)
        })
    sim_table.sort(key=lambda x: -x["kmer5_sim"])  # stable: ties keep FASTA order
    write_tsv(sim_table, "data/output/similarity_table.tsv")

    dotplot_svg(sequences[0], sequences[1], "data/output/dotplot_human_mouse.svg")
    dotplot_svg(sequences[0], sequences[7], "data/output/dotplot_human_fly.svg")

    dist_rows = []
    for i in range(n):
        row = {"species": species_names[i]}
        for j in range(n):
            row[species_names[j].replace(" ", "_")] = kmer_distance(sequences[i], sequences[j], 4)
        dist_rows.append(row)
    write_tsv(dist_rows, "data/output/distance_matrix.tsv")

    tree_newick = ("((Human:0.05,Mouse:0.06,Rat:0.06,Dog:0.08):0.04,(Chicken:0.16,"
                   "(Frog:0.20,Zebrafish:0.23):0.05):0.08,Fruit_fly:0.40);")
    fig, ax = plt.subplots(figsize=(7, 5))
    Phylo.draw(Phylo.read(io.StringIO(tree_newick), "newick"), axes=ax, do_show=False)
    ax.set_title("TP53 family")
    save_svg(fig, "data/output/phylo_tree.svg")

    domain_regions = [
        {"name": "N-terminal_TAD", "start": 0, "end": 60},
        {"name": "Proline-rich", "start": 60, "end": 95},
        {"name": "DNA-binding", "start": 95, "end": 250},
    ]

    vertebrate_seqs = [
        o["sequence"] for o in orthologs
        if "fly" not in o["id"] and "worm" not in o["id"] and "yeast" not in o["id"]
    ]

    conservation = window_identity(vertebrate_seqs, 10)
    fig, ax = plt.subplots(figsize=(10, 4))
    ax.plot([w["position"] for w in conservation], [w["conservation"] for w in conservation])
    ax.set(xlabel="position", ylabel="conservation", title="TP53 conservation profile")
    save_svg(fig, "data/output/conservation_profile.svg")

    domain_cons = []
    for d in domain_regions:
        region = [w["conservation"] for w in conservation if d["start"] <= w["position"] < d["end"]]
        domain_cons.append({
            "domain": d["name"],
            "start": d["start"],
            "end_pos": d["end"],
            "mean_conservation": bl_round(sum(region) / len(region), 4),
        })
    write_tsv(domain_cons, "data/output/domain_conservation.tsv")

    seq_by_id = {o["id"]: o["sequence"] for o in orthologs}
    arch_table = []
    for sp in species_info:
        domains = [d for d in domain_annotations if d["seq_id"] == sp["seq_id"]]
        arch_table.append({
            "species": sp["common_name"],
            "n_domains": len(domains),
            "domains": ", ".join(d["domain_name"] for d in domains),
            "seq_length": len(seq_by_id[sp["seq_id"]]),
        })
    write_tsv(arch_table, "data/output/domain_architecture.tsv")

    dbd = domain_divergence(sequences, species_info, orthologs, 95, 250)
    tad = domain_divergence(sequences, species_info, orthologs, 0, 60)

    evo_rates = []
    for i in range(len(dbd)):
        evo_rates.append({
            "species": dbd[i]["species"],
            "divergence_mya": dbd[i]["divergence_mya"],
            "dbd_rate": dbd[i]["sub_rate"],
            "tad_rate": tad[i]["sub_rate"],
            "ratio": bl_round(tad[i]["sub_rate"] / (dbd[i]["sub_rate"] + 0.001), 2),
        })
    write_tsv(evo_rates, "data/output/evolutionary_rates.tsv")
    for rate, title in [("dbd_rate", "DNA-binding domain evolutionary rate"),
                        ("tad_rate", "Transactivation domain evolutionary rate")]:
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.scatter([r["divergence_mya"] for r in evo_rates], [r[rate] for r in evo_rates])
        ax.set(xlabel="divergence_mya", ylabel=rate, title=title)
        save_svg(fig, f"data/output/rate_{rate[:3]}.svg")

    def domain_score(name):
        return [d for d in domain_cons if d["domain"] == name][0]["mean_conservation"]

    mean_ratio = sum(r["ratio"] for r in evo_rates) / len(evo_rates)
    lengths = [s["length_aa"] for s in seq_summary]

    summary_lines = [
        "=== Multi-Species TP53 Gene Family Analysis ===",
        "",
        f"Species analyzed: {n}",
        f"Vertebrate orthologs: {len(vertebrate_seqs)}",
        "",
        "Sequence lengths (aa):",
        f"  Min: {min(lengths)}",
        f"  Max: {max(lengths)}",
        f"  Mean: {bl_round(sum(lengths) / len(lengths), 1)}",
        "",
        "K-mer similarity to human (5-mer Jaccard):",
    ]
    summary_lines += [f"  {row['species']}: {row['kmer5_sim']}" for row in sim_table]
    summary_lines += [
        "",
        "Domain conservation (vertebrates, window = 10):",
        f"  N-terminal TAD: {domain_score('N-terminal_TAD')}",
        f"  Proline-rich: {domain_score('Proline-rich')}",
        f"  DNA-binding domain (to residue 250): {domain_score('DNA-binding')}",
        "",
        "Substitution rate vs human (DBD / TAD, ratio TAD:DBD):",
    ]
    summary_lines += [f"  {r['species']}: {r['dbd_rate']} / {r['tad_rate']}, ratio {r['ratio']}"
                      for r in evo_rates]
    summary_lines += [
        f"Mean ratio: {bl_round(mean_ratio, 2)}",
        "  (>1.0 means TAD evolves faster than DBD)",
        "",
        "Output files:",
        "  data/output/sequence_summary.tsv",
        "  data/output/similarity_table.tsv",
        "  data/output/distance_matrix.tsv",
        "  data/output/domain_conservation.tsv",
        "  data/output/domain_architecture.tsv",
        "  data/output/evolutionary_rates.tsv",
        "  data/output/dotplot_human_mouse.svg",
        "  data/output/dotplot_human_fly.svg",
        "  data/output/conservation_profile.svg",
        "  data/output/phylo_tree.svg",
        "  data/output/rate_dbd.svg",
        "  data/output/rate_tad.svg",
        "  data/output/summary.txt",
    ]

    with open("data/output/summary.txt", "w") as f:
        f.write("\n".join(summary_lines) + "\n")
    print("\n".join(summary_lines))


if __name__ == "__main__":
    main()
