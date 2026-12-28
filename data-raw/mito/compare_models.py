#!/usr/bin/env python3
"""Compare covariance models for numbering mitochondrial tRNAs.

Aligns each tRNA to each model with `cmalign -g` and writes one row per tRNA
and model. It assigns no Sprinzl numbers and changes no bundled table.

  python3 data-raw/mito/compare_models.py --models DIR --fasta sacCer3.fa \\
      [--trnadb trnadb.json] --out sacCer3_models.tsv

--models  the lib/tRNAscan-SE/models folder of a tRNAscan-SE 2.0 install
--fasta   mature DNA sequences without CCA, named like mito-tRNA-Phe-GAA
--trnadb  optional: a tRNAdb API response, to check the base pairs against

Columns of the output:
  layout        "same" if the model's columns have the structure clover's list
                of positions expects; otherwise what differs. Only a "same"
                model can be used with that list.
  bits          cmalign bit score. Scores from different models are not on one
                scale, so they rank models only roughly.
  anticodon     bases in the columns for positions 34-36
  anticodon_ok  whether they are the anticodon in the tRNA's name
  acceptor, D, anticodon_stem, T
                base pairs formed (Watson-Crick or G-U) / pairs in the model
  failed_arms   arms with fewer pairs than MIN_PAIRS
  long_arm      bases in the columns of a long variable arm (e positions)
  stray_long_arm  whether those are bases of a variable loop of 5 nt or fewer,
                which has no long arm, so e positions would be wrong
  no_position   bases that clover's list has no position for
  trnadb_pairs  tRNAdb's base pairs that the alignment also has / all of them
"""

import argparse
import csv
import json
import os
import re
import subprocess
import sys
import tempfile

# Structure of the columns that build_cm_mapping() assigns positions to
LAYOUT = (
    "(((((((,,<<<<________>>>>,<<<<<_______>>>>>,,<<<<<<<____>>>>>>>,,"
    "<<<<<_______>>>>>)))))))"
)
MIN_PAIRS = {"acceptor": 5, "D": 2, "anticodon_stem": 3, "T": 3}
PAIRS = {"GC", "CG", "AU", "UA", "GU", "UG"}


def read_fasta(path):
    seqs = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in seqs:
                    sys.exit(f"{name} is in {path} twice")
                seqs[name] = ""
            else:
                seqs[name] += line.strip().upper().replace("T", "U")
    return seqs


def pick_models(folder, name):
    """Model label and file for each candidate that applies to one tRNA."""
    models = {
        "euk": "TRNAinf-euk.cm",
        "bact": "TRNAinf-bact.cm",
        "general": "TRNAinf.cm",
    }
    aa, codon = re.search(r"tRNA-(\w+)-(\w{3})", name).groups()
    aa = {"fMet": "Met", "iMet": "Met"}.get(aa, aa)
    codon = codon.replace("U", "T")
    for clade in ("vert", "mammal"):
        for suffix in (aa, aa + codon):
            path = f"TRNAinf-mito-{clade}-{suffix}.cm"
            if os.path.exists(os.path.join(folder, path)):
                models[f"mito-{clade}"] = path
    return {k: os.path.join(folder, v) for k, v in models.items()}


def align(seq, model):
    with tempfile.TemporaryDirectory() as tmp:
        fasta, sto, scores = (os.path.join(tmp, f) for f in ("q", "a", "s"))
        with open(fasta, "w") as handle:
            handle.write(f">q\n{seq}\n")
        subprocess.run(
            ["cmalign", "-g", "--notrunc", "--sfile", scores, "-o", sto]
            + [model, fasta],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        rows = {"q": "", "RF": "", "SS_cons": ""}
        with open(sto) as handle:
            for line in handle:
                part = line.split()
                if len(part) == 2 and part[0] == "q":
                    rows["q"] += part[1]
                elif len(part) == 3 and part[0] == "#=GC" and part[1] in rows:
                    rows[part[1]] += part[2]
        with open(scores) as handle:
            hit = [x.split() for x in handle if not x.startswith("#")][0]
    if "~" in rows["RF"]:
        sys.exit("cmalign made a local alignment, so columns can't be counted")
    return rows, float(hit[6])


def arms_of(ss):
    """Column pairs of each arm, and the anticodon columns (0-based)."""
    core = ss.rstrip(":")
    acceptor = [(i, len(core) - 1 - i) for i in range(7)]
    hairpins = []
    for hit in re.finditer(r"(<+)([_]+)(>+)", core):
        n = len(hit.group(1))
        hairpins.append(
            ([(hit.start() + i, hit.end() - 1 - i) for i in range(n)], hit)
        )
    names = ["D", "anticodon_stem", "long", "T"][-len(hairpins):]
    arms = {"acceptor": acceptor}
    for name, (pairs, hit) in zip(names, hairpins):
        arms[name] = pairs
        if name == "anticodon_stem":
            loop = hit.start(2)
    return arms, [loop + 2, loop + 3, loop + 4]


def describe_layout(ss):
    if ss.rstrip(":") == LAYOUT:
        return "same"
    hairpins = len(re.findall(r"<+_+>+", ss))
    note = f"{len(ss)} columns"
    return note + (", no D arm" if hairpins == 3 else "")


def trnadb_pairs(path):
    """Base pairs of each tRNA in a tRNAdb API response, by sequence."""
    known = {}
    if not path:
        return known
    with open(path) as handle:
        for hit in json.load(handle)["results"]:
            stack, pairs = [], set()
            for i, char in enumerate(hit["structure"]):
                if char == "(":
                    stack.append(i)
                elif char == ")":
                    pairs.add((stack.pop(), i))
            seq = hit["sequence"].upper().replace("T", "U")
            # Keep the oldest release, which did not use covariance models
            if seq not in known or hit["tRNAdb_version"] < known[seq][0]:
                known[seq] = (hit["tRNAdb_version"], pairs)
    return known


def compare(name, seq, label, model, known):
    rows, bits = align(seq, model)
    ss = "".join(s for s, r in zip(rows["SS_cons"], rows["RF"]) if r != ".")
    layout = describe_layout(ss)
    arms, anticodon = arms_of(ss)

    # Base and sequence index in each consensus column, and inserted bases
    column, index, inserts, pos = [], [], [], 0
    for char, ref in zip(rows["q"], rows["RF"]):
        base = char.upper() if char.isalpha() else ""
        if ref != ".":
            column.append(base)
            index.append(pos if base else None)
        elif base:
            inserts.append(len(column))
        pos += bool(base)

    out = {"trna": name, "length": len(seq), "model": label}
    out.update(layout=layout, bits=bits)
    out["anticodon"] = "".join(column[i] or "-" for i in anticodon)
    wanted = re.search(r"tRNA-\w+-(\w{3})", name).group(1).replace("T", "U")
    out["anticodon_ok"] = out["anticodon"] == wanted
    failed, found = [], set()
    for arm in ("acceptor", "D", "anticodon_stem", "T"):
        if arm not in arms:
            out[arm] = "no arm in model"
            continue
        good = [p for p in arms[arm] if column[p[0]] + column[p[1]] in PAIRS]
        found |= {(index[a], index[b]) for a, b in arms[arm]}
        out[arm] = f"{len(good)}/{len(arms[arm])}"
        if len(good) < MIN_PAIRS[arm]:
            failed.append(arm)
    out["failed_arms"] = ",".join(failed) or "none"
    out["long_arm"] = out["stray_long_arm"] = out["no_position"] = "NA"
    if layout == "same":
        out["long_arm"] = sum(bool(b) for b in column[45:63])
        loop = [i for i in index[43:65] if i is not None]
        size = loop[-1] - loop[0] + 1 if loop else 0
        out["stray_long_arm"] = out["long_arm"] > 0 and size <= 5
        # One insert after column 17 (17a), two after 20 (20a, 20b) and one
        # after 64 (47) have positions; any other inserted base has none
        room = {17: 1, 20: 2, 64: 1}
        out["no_position"] = sum(
            max(0, inserts.count(c) - room.get(c, 0)) for c in set(inserts)
        )
    if seq in known:
        release, pairs = known[seq]
        found |= {(index[a], index[b]) for a, b in arms.get("long", [])}
        out["trnadb_pairs"] = f"{len(pairs & found)}/{len(pairs)}"
        out["trnadb_release"] = release
    else:
        out["trnadb_pairs"] = out["trnadb_release"] = "NA"
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--models", required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--trnadb")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    known = trnadb_pairs(args.trnadb)
    table = [
        compare(name, seq, label, model, known)
        for name, seq in read_fasta(args.fasta).items()
        for label, model in pick_models(args.models, name).items()
    ]
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle, table[0], delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(table)

    for label in dict.fromkeys(row["model"] for row in table):
        rows = [r for r in table if r["model"] == label]
        clean = [
            r["layout"] == "same"
            and r["anticodon_ok"]
            and r["failed_arms"] == "none"
            and r["no_position"] == 0
            and not r["stray_long_arm"]
            for r in rows
        ]
        print(
            f"{label}: {len(rows)} tRNAs,",
            f"{sum(r['anticodon_ok'] for r in rows)} with the anticodon at",
            f"34-36, {sum(r['failed_arms'] == 'none' for r in rows)} with",
            f"every arm paired, {sum(clean)} with no problem found",
        )


if __name__ == "__main__":
    main()
