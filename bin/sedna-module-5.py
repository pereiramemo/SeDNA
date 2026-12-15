#!/usr/bin/env python3
"""
SeDNA module 5: BGC embeddings from the dereplicated catalog.

- Represents every BGC by the CLUSTERS ITS ORFs FALL INTO, instead of by its
  annotated Pfam domains, so that the vocabulary is derived from the sequences
  themselves and no database is needed
- Reads the GBKs of the dereplicated catalog of each module 4 output directory
  given in --input_dirs, i.e. <input_dir>/dereplicated/<--derep_version>/gbks/
- Three steps:
    1. extract the ORFs of each BGC: the translations of the CDS features of
       its GenBank file
    2. cluster all the ORFs of all the BGCs together with MMseqs2, once per
       sequence-identity threshold
    3. write two vector representations of each BGC's SET of clusters:
         multi_hot  presence/absence over the clusters, as sparse triplets
         minhash    a 1-bit MinHash signature of the same set
- An identity may name ONE clustering ("0.4") or the UNION of several
  ("0.4+0.6"). The vocabularies of a union are pooled into one matrix, each
  cluster label prefixed with the identity it came from, so a BGC carries both
  a fine-grained and a coarse description at once
- The vectors are written UNNORMALISED, because the distance belongs to the
  script that uses them:
    multi_hot  a row of 1s; the cosine distance normalises the rows, which for
               a union is a JOINT normalisation over the pooled vocabulary
    minhash    the raw 0/1 bits; dividing by sqrt(n_bits / 2) makes the
               Euclidean distance estimate sqrt(1 - Jaccard)
- All the BGCs of all the samples are clustered together, so the vocabulary is
  shared and the vectors of different samples are comparable
- Outputs, in <output_dir>:
    orfs/<bgc_id>.faa                        the BGC's ORFs
    orfs/orfs.tsv                            bgc_id, n_orfs, n_without_translation
    clusters/orfs_id<identity>_cluster.tsv   MMseqs2's representative/member
    clusters/cluster_summary.tsv             identity, sequences, clusters, singletons
    vectors/multi_hot_<identity>.tsv         bgc_id, cluster  (one row per 1)
    vectors/minhash_<identity>.tsv           bgc_id, then n_bits columns of 0/1
"""

###############################################################################
# 1. Set env
###############################################################################

import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from utils import check_tools, prepare_output_dir, run

MINHASH_PRIME = 2147483647

###############################################################################
# 2. Define functions
###############################################################################

###############################################################################
# 2.1 Parse command-line arguments
###############################################################################

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=f"{os.path.basename(__file__)}: BGC embeddings from the dereplicated catalog",
        add_help=False)

    parser.add_argument("--help", action="help", help="print this help")

    parser.add_argument("--input_dirs", dest="input_dirs", nargs="+", required=True,
        help="module 4 output directories, each holding "
             "dereplicated/<derep_version>/gbks/")

    parser.add_argument("--derep_version", dest="derep_version", default="longest",
        choices=["longest", "core", "extended"],
        help="version of the dereplicated catalog the ORFs are taken from "
             "(default: longest)")

    parser.add_argument("--identities", dest="identities", default="0.4+0.6",
        help="comma-separated MMseqs2 --min-seq-id values; 'a+b' is the union "
             "of two clusterings (default: 0.4+0.6)")

    parser.add_argument("--coverage", dest="coverage", type=float, default=0.8,
        help="MMseqs2 -c, the fraction of the target that must align (default: 0.8)")

    parser.add_argument("--minhash_bits", dest="minhash_bits", type=int, default=4096,
        help="length of the MinHash signature (default: 4096)")

    parser.add_argument("--seed", dest="seed", type=int, default=2026,
        help="seed of the MinHash hash functions (default: 2026)")

    parser.add_argument("--nslots", dest="nslots", type=int, default=4,
        help="number of threads (default: 4)")

    parser.add_argument("--tmp_dir", dest="tmp_dir", default="mmseqs_tmp",
        help="MMseqs2 scratch directory (default: mmseqs_tmp)")

    parser.add_argument("--output_dir", dest="output_dir", required=True,
        help="directory to output generated data")

    parser.add_argument("--overwrite", dest="overwrite", action="store_true", default=False,
        help="overwrite previous folder if present (default: False)")

    return parser.parse_args()

###############################################################################
# 2.2 The ORFs of each BGC
###############################################################################

def find_gbks(input_dirs: list, derep_version: str) -> list:
    """The GBKs of the dereplicated catalog of every sample, sorted by file
    name, so that the input of MMseqs2 is identical between runs. The file name
    is the bgc_id, which carries the sample name and is therefore unique."""
    gbk_files = []
    for input_dir in input_dirs:
        gbks_dir = os.path.join(input_dir, "dereplicated", derep_version, "gbks")
        if not os.path.isdir(gbks_dir):
            print(f"No {gbks_dir}; skipping")
            continue
        for file_name in os.listdir(gbks_dir):
            if file_name.endswith(".gbk"):
                gbk_files.append(os.path.join(gbks_dir, file_name))
    return sorted(gbk_files, key=os.path.basename)


def extract_orfs(gbk_file: str, bgc_id: str, output_fasta: str) -> dict:
    """Write the translated CDS features of one GBK, in GenBank order. The
    header's first field is the bgc_id, which is how a cluster is later traced
    back to the BGCs that carry it."""
    from Bio import SeqIO

    n_orfs = 0
    n_without_translation = 0
    with open(output_fasta, "w") as out:
        for record in SeqIO.parse(gbk_file, "genbank"):
            for feature in record.features:
                if feature.type != "CDS":
                    continue
                translation = feature.qualifiers.get("translation")
                if translation is None:
                    n_without_translation += 1
                    continue

                n_orfs += 1
                protein_id = (feature.qualifiers.get("protein_id")
                              or feature.qualifiers.get("locus_tag")
                              or feature.qualifiers.get("gene")
                              or [f"{bgc_id}_{n_orfs}"])[0]
                start = int(feature.location.start)
                end = int(feature.location.end)
                out.write(f">{bgc_id}|{protein_id}|{start}-{end}|{n_orfs}\n"
                          f"{translation[0]}\n")

    return {"bgc_id": bgc_id, "n_orfs": n_orfs,
            "n_without_translation": n_without_translation}


def extract_all_orfs(gbk_files: list, orf_dir: str) -> list:
    """One FASTA per BGC. Returns one summary row per BGC, in bgc_id order."""
    rows = []
    for gbk_file in gbk_files:
        bgc_id = os.path.splitext(os.path.basename(gbk_file))[0]
        row = extract_orfs(gbk_file, bgc_id, os.path.join(orf_dir, bgc_id + ".faa"))
        rows.append(row)
    return rows

###############################################################################
# 2.3 Cluster every ORF of every BGC together
###############################################################################

def concatenate_fastas(orf_dir: str, output_fasta: str) -> int:
    """Every record of every <bgc_id>.faa, in bgc_id order, so that the input of
    MMseqs2 is identical between runs."""
    n_sequences = 0
    with open(output_fasta, "w") as out:
        for file_name in sorted(os.listdir(orf_dir)):
            if not file_name.endswith(".faa"):
                continue
            with open(os.path.join(orf_dir, file_name)) as handle:
                for line in handle:
                    if line.startswith(">"):
                        n_sequences += 1
                    out.write(line)
    return n_sequences


def run_mmseqs(input_fasta: str, output_prefix: str, identity: str, coverage: float,
               nslots: int, tmp_dir: str) -> str:
    """MMseqs2 easy-cluster. --cov-mode 1 asks for the coverage of the TARGET,
    which in the cascaded workflow is the cluster representative, so a shorter
    sequence may join a cluster it aligns to over most of the representative's
    length. Everything else is left at easy-cluster's defaults."""
    run(["mmseqs", "easy-cluster", input_fasta, output_prefix, tmp_dir,
         "--min-seq-id", identity,
         "-c", str(coverage),
         "--cov-mode", "1",
         "--threads", str(nslots),
         "-v", "1"])
    return output_prefix + "_cluster.tsv"


def summarise_clustering(cluster_tsv: str, identity: str) -> dict:
    members_of = {}
    with open(cluster_tsv) as handle:
        for line in handle:
            representative, member = line.rstrip("\n").split("\t")
            members_of.setdefault(representative, []).append(member)

    sizes = [len(members) for members in members_of.values()]
    return {"identity": identity, "sequences": sum(sizes), "clusters": len(sizes),
            "singletons": sum(1 for size in sizes if size == 1), "largest": max(sizes)}

###############################################################################
# 2.4 Which clusters each BGC carries
###############################################################################

def read_cluster_membership(cluster_tsv: str, prefix: str) -> dict:
    """bgc_id -> set of clusters. The member's header is cut back to its first
    field, the bgc_id. The cluster label is prefixed with the identity so that
    the vocabularies of a union stay distinct."""
    clusters_of = {}
    with open(cluster_tsv) as handle:
        for line in handle:
            representative, member = line.rstrip("\n").split("\t")
            bgc_id = member.split("|")[0]
            clusters_of.setdefault(bgc_id, set()).add(prefix + ":" + representative)
    return clusters_of


def pool_memberships(memberships: list) -> dict:
    """The union of several clusterings: one set per BGC, over the pooled
    vocabulary."""
    pooled = {}
    for clusters_of in memberships:
        for bgc_id, clusters in clusters_of.items():
            pooled.setdefault(bgc_id, set()).update(clusters)
    return pooled

###############################################################################
# 2.5 The two representations
###############################################################################

def write_multi_hot(clusters_of: dict, output_tsv: str) -> None:
    """Presence/absence, as one row per (BGC, cluster) pair. A BGC carrying the
    same cluster twice still contributes one row: the representation is the SET
    of clusters, with multiplicity discarded."""
    with open(output_tsv, "w") as out:
        out.write("bgc_id\tcluster\n")
        for bgc_id in sorted(clusters_of):
            for cluster in sorted(clusters_of[bgc_id]):
                out.write(f"{bgc_id}\t{cluster}\n")


def minhash_signatures(clusters_of: dict, n_bits: int, seed: int) -> tuple:
    """A 1-bit MinHash of each BGC's cluster set. For each of n_bits hash
    functions h(x) = (a x + b) mod p, the bit is the parity of the minimum of
    h over the set. Two BGCs then agree on a bit with probability (1 + J) / 2,
    where J is the Jaccard of their sets."""
    vocabulary = sorted({cluster for clusters in clusters_of.values()
                         for cluster in clusters})
    index_of = {cluster: i for i, cluster in enumerate(vocabulary)}

    generator = np.random.default_rng(seed)
    a = generator.integers(1, MINHASH_PRIME, size=n_bits, dtype=np.int64)
    b = generator.integers(1, MINHASH_PRIME, size=n_bits, dtype=np.int64)

    bgc_ids = sorted(clusters_of)
    bits = np.zeros((len(bgc_ids), n_bits), dtype=np.int8)
    for row, bgc_id in enumerate(bgc_ids):
        tokens = np.array([index_of[cluster] for cluster in clusters_of[bgc_id]],
                          dtype=np.int64)
        if tokens.size == 0:
            continue
        hashed = (np.outer(a, tokens) + b[:, None]) % MINHASH_PRIME
        bits[row] = (hashed.min(axis=1) % 2).astype(np.int8)

    return bgc_ids, bits


def write_minhash(bgc_ids: list, bits: "np.ndarray", output_tsv: str) -> None:
    with open(output_tsv, "w") as out:
        out.write("bgc_id\t" + "\t".join(f"bit{i}" for i in range(bits.shape[1])))
        out.write("\n")
        for row, bgc_id in enumerate(bgc_ids):
            out.write(bgc_id + "\t" + "\t".join(map(str, bits[row].tolist())) + "\n")

###############################################################################
# 3. Main
###############################################################################

def main() -> None:

    args = parse_args()
    identities = args.identities.split(",")

    ###########################################################################
    # 3.1 Sanity checks
    ###########################################################################

    check_tools(["mmseqs"])

    gbk_files = find_gbks(args.input_dirs, args.derep_version)
    if len(gbk_files) == 0:
        print("No GBK file found in the dereplicated catalogs; "
              "no embeddings written", file=sys.stderr)
        sys.exit(1)

    ###########################################################################
    # 3.2 Create output dirs
    ###########################################################################

    prepare_output_dir(args.output_dir, args.overwrite)
    orf_dir = os.path.join(args.output_dir, "orfs")
    cluster_dir = os.path.join(args.output_dir, "clusters")
    vector_dir = os.path.join(args.output_dir, "vectors")
    for directory in (orf_dir, cluster_dir, vector_dir, args.tmp_dir):
        os.makedirs(directory, exist_ok=True)

    ###########################################################################
    # 3.3 Extract the ORFs of every BGC
    ###########################################################################

    print(f"Extracting the ORFs of {len(gbk_files)} BGCs", flush=True)
    orf_rows = extract_all_orfs(gbk_files, orf_dir)
    with open(os.path.join(orf_dir, "orfs.tsv"), "w", newline="") as out:
        writer = csv.DictWriter(out, delimiter="\t", fieldnames=list(orf_rows[0]))
        writer.writeheader()
        writer.writerows(orf_rows)
    print("  %d BGCs, %d ORFs, %d CDSs without a translation"
          % (len(orf_rows), sum(row["n_orfs"] for row in orf_rows),
             sum(row["n_without_translation"] for row in orf_rows)), flush=True)

    ###########################################################################
    # 3.4 One clustering per single identity
    ###########################################################################

    concatenated = os.path.join(cluster_dir, "orfs_all.faa")
    n_sequences = concatenate_fastas(orf_dir, concatenated)
    print(f"\nClustering {n_sequences} ORFs with MMseqs2", flush=True)

    singles = sorted({part for identity in identities for part in identity.split("+")})
    summary_rows = []
    membership_of = {}
    for identity in singles:
        prefix = os.path.join(cluster_dir, f"orfs_id{identity}")
        cluster_tsv = run_mmseqs(concatenated, prefix, identity, args.coverage,
                                 args.nslots, args.tmp_dir)
        summary_rows.append(summarise_clustering(cluster_tsv, identity))
        membership_of[identity] = read_cluster_membership(cluster_tsv, identity)
        print("    %(clusters)d clusters, %(singletons)d singletons, "
              "largest %(largest)d" % summary_rows[-1], flush=True)

    with open(os.path.join(cluster_dir, "cluster_summary.tsv"), "w", newline="") as out:
        writer = csv.DictWriter(out, delimiter="\t", fieldnames=list(summary_rows[0]))
        writer.writeheader()
        writer.writerows(summary_rows)

    ###########################################################################
    # 3.5 The vectors of every configuration, unions included
    ###########################################################################

    print("\nWriting the vectors", flush=True)
    for identity in identities:
        clusters_of = pool_memberships([membership_of[part]
                                        for part in identity.split("+")])

        write_multi_hot(clusters_of, os.path.join(vector_dir,
                                                  f"multi_hot_{identity}.tsv"))
        bgc_ids, bits = minhash_signatures(clusters_of, args.minhash_bits, args.seed)
        write_minhash(bgc_ids, bits,
                      os.path.join(vector_dir, f"minhash_{identity}.tsv"))

        n_clusters = len({cluster for clusters in clusters_of.values()
                          for cluster in clusters})
        print("  %-8s %d BGCs, %d clusters, %.1f per BGC"
              % (identity, len(clusters_of), n_clusters,
                 sum(len(c) for c in clusters_of.values()) / len(clusters_of)),
              flush=True)

    print(f"{os.path.basename(__file__)} executed successfully")


if __name__ == "__main__":
    main()
