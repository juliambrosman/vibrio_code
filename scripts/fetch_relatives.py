#!/usr/bin/env python3
"""
Find, download and select public genomes related to your query genomes,
ready for annotation and phylogenomics.

Pure standard-library Python (3.6+). Needs internet access (run on a login node)
and Mash, taken from containers/mash.sif via Singularity unless `mash` is on PATH.

Strategy
  1. Download the NCBI RefSeq *reference* genome of every species in --taxon
     (about one genome per species for a genus such as Vibrio).
  2. Mash-compare your genomes against them; report the nearest species
     (Mash ANI ~ (1 - distance) * 100; >= ~95 % means the same species).
  3. For the --expand-species nearest species of each query, download up to
     --per-species additional complete/chromosome-level genomes (strain diversity).
  4. Select, for each query, the --n-closest nearest genomes (dereplicated so
     near-clones are not all picked), plus the reference genome of the
     --context-species next-nearest species, plus one outgroup genome.

Outputs (in --outdir)
  genomes/                 every downloaded genome (<accession>.fna), reused on re-runs
  selected/                the chosen genomes, named <id>.fna, the Nextflow input
  selected_genomes.tsv     metadata + Mash ANI to each query for the chosen genomes
  mash_nearest.tsv         top 25 nearest genomes per query across all candidates
  labels.tsv               id -> readable tree label (used to relabel trees)
  outgroup.txt             id of the outgroup (used to root trees)

Example
  module load singularity
  python3 scripts/fetch_relatives.py --queries genomes/*.fasta --outdir relatives
"""
import argparse
import csv
import gzip
import json
import os
import random
import re
import shlex
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2"
FTP = "https://ftp.ncbi.nlm.nih.gov/genomes/all"
USER_AGENT = "genome-fetch/1.0 (python-urllib)"
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_MASH_SIF = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "containers", "mash.sif"))
LEVEL_RANK = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}


# --------------------------------------------------------------------------- utils
def log(msg):
    print("[{}] {}".format(time.strftime("%H:%M:%S"), msg), file=sys.stderr, flush=True)


def safe_id(name):
    """Same rule as main.nf: text before the first '.', non [A-Za-z0-9_-] -> '_'."""
    return re.sub(r"[^A-Za-z0-9_-]", "_", os.path.basename(name).split(".")[0])


def acc_id(accession):
    return accession.replace(".", "_")


def http_get(url, headers=None, retries=5, timeout=300):
    hdrs = {"User-Agent": USER_AGENT}
    hdrs.update(headers or {})
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers=hdrs)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except urllib.error.HTTPError as e:
            if e.code in (400, 404) or attempt == retries:
                raise
            err = e
        except Exception as e:  # network hiccups, timeouts, truncated reads
            if attempt == retries:
                raise
            err = e
        wait = 2 ** attempt
        log("  retry {}/{} in {}s ({})".format(attempt, retries, wait, err))
        time.sleep(wait)


# --------------------------------------------------------------------------- NCBI
def parse_report(r):
    ai = r.get("assembly_info") or {}
    org = r.get("organism") or {}
    st = r.get("assembly_stats") or {}
    ck = r.get("checkm_info") or {}
    name = org.get("organism_name", "")
    return {
        "accession": r.get("accession", ""),
        "organism": name,
        "species": " ".join(name.split()[:2]),
        "strain": (org.get("infraspecific_names") or {}).get("strain", ""),
        "assembly_level": ai.get("assembly_level", ""),
        "refseq_category": ai.get("refseq_category", ""),
        "type_material": (r.get("type_material") or {}).get("type_label", ""),
        "checkm_completeness": ck.get("completeness", ""),
        "checkm_contamination": ck.get("contamination", ""),
        "genome_size": st.get("total_sequence_length", ""),
        "ani_check": (r.get("average_nucleotide_identity") or {}).get("taxonomy_check_status", ""),
    }


def _paged_reports(base, query, api_key):
    headers = {"api-key": api_key} if api_key else {}
    out, token = [], None
    while True:
        q = query + ([("page_token", token)] if token else [])
        data = json.loads(http_get(base + "?" + urllib.parse.urlencode(q), headers))
        out.extend(parse_report(r) for r in data.get("reports", []))
        token = data.get("next_page_token")
        if not token:
            return out
        time.sleep(0.35)  # stay under NCBI's 3-5 requests/second


def search_taxon(taxon, reference_only, levels, api_key, source="refseq"):
    base = "{}/genome/taxon/{}/dataset_report".format(DATASETS, urllib.parse.quote(str(taxon), safe=""))
    q = [("page_size", "1000"), ("filters.assembly_source", source),
         ("filters.exclude_atypical", "true")]
    if reference_only:
        q.append(("filters.reference_only", "true"))
    q += [("filters.assembly_level", lv) for lv in levels]
    try:
        return _paged_reports(base, q, api_key)
    except urllib.error.HTTPError as e:
        log("  NCBI search for '{}' failed ({}); skipping".format(taxon, e))
        return []


def reports_by_accession(accessions, api_key):
    out = []
    for i in range(0, len(accessions), 100):
        chunk = ",".join(accessions[i:i + 100])
        base = "{}/genome/accession/{}/dataset_report".format(DATASETS, urllib.parse.quote(chunk, safe=""))
        out.extend(_paged_reports(base, [("page_size", "1000")], api_key))
    return out


def ftp_genome_url(acc):
    m = re.match(r"^(GC[AF])_(\d{3})(\d{3})(\d{3})\.\d+$", acc)
    if not m:
        raise ValueError("unexpected accession format: " + acc)
    base = "{}/{}/{}/{}/{}/".format(FTP, m.group(1), m.group(2), m.group(3), m.group(4))
    listing = http_get(base).decode("utf-8", "replace")
    dirs = sorted(set(re.findall(r'href="({}_[^"/]+)/?"'.format(re.escape(acc)), listing)))
    if not dirs:
        raise RuntimeError("no FTP folder for " + acc)
    return "{}{}/{}_genomic.fna.gz".format(base, dirs[0], dirs[0])


def download_one(acc, outdir):
    out = os.path.join(outdir, acc + ".fna")
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return acc, out
    try:
        data = gzip.decompress(http_get(ftp_genome_url(acc)))
        tmp = out + ".part"
        with open(tmp, "wb") as fh:
            fh.write(data)
        os.replace(tmp, out)
        return acc, out
    except Exception as e:
        log("  FAILED to download {}: {}".format(acc, e))
        return acc, None


def download_many(accessions, outdir, threads=4):
    os.makedirs(outdir, exist_ok=True)
    todo = sorted(set(accessions))
    log("Downloading {} genomes into {} (already-present files are reused)".format(len(todo), outdir))
    with ThreadPoolExecutor(max_workers=threads) as pool:
        results = list(pool.map(lambda a: download_one(a, outdir), todo))
    return {a: p for a, p in results if p}


# --------------------------------------------------------------------------- Mash
def _collapse_binds(dirs):
    dirs = sorted(set(os.path.realpath(d) for d in dirs))
    kept = []
    for d in dirs:
        if not any(d == k or d.startswith(k + os.sep) for k in kept):
            kept.append(d)
    return kept


def mash_command(args, bind_dirs):
    if args.mash_cmd:
        return shlex.split(args.mash_cmd)
    if shutil.which("mash"):
        return ["mash"]
    sing = shutil.which("singularity") or shutil.which("apptainer")
    if not sing:
        sys.exit("ERROR: neither mash nor singularity found. Run `module load singularity` first.")
    if not os.path.exists(args.mash_sif):
        sys.exit("ERROR: {} not found. Run setup.sh first or pass --mash-sif.".format(args.mash_sif))
    return [sing, "exec", "--bind", ",".join(_collapse_binds(bind_dirs)), args.mash_sif, "mash"]


def mash_all_vs_all(mash, id2path, workdir, threads, sketch_size):
    """Return {(id_a, id_b): distance} for every pair (both orders)."""
    os.makedirs(workdir, exist_ok=True)
    path2id = {os.path.realpath(p): i for i, p in id2path.items()}
    listfile = os.path.join(workdir, "mash_inputs.txt")
    with open(listfile, "w") as fh:
        fh.write("\n".join(os.path.realpath(p) for p in id2path.values()) + "\n")
    prefix = os.path.join(workdir, "all")
    log("Mash: sketching {} genomes".format(len(id2path)))
    subprocess.run(mash + ["sketch", "-p", str(threads), "-s", str(sketch_size), "-o", prefix, "-l", listfile],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    res = subprocess.run(mash + ["dist", "-p", str(threads), prefix + ".msh", prefix + ".msh"],
                         check=True, stdout=subprocess.PIPE, universal_newlines=True)
    dist = {}
    for line in res.stdout.splitlines():
        a, b, d = line.split("\t")[:3]
        a, b = path2id.get(os.path.realpath(a)), path2id.get(os.path.realpath(b))
        if a and b:
            dist[(a, b)] = dist[(b, a)] = float(d)
    return dist


def ani(d):
    return round((1.0 - d) * 100, 2)


# --------------------------------------------------------------------------- main
def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--queries", nargs="+", required=True, help="your assembled genomes (FASTA)")
    p.add_argument("--outdir", default="relatives")
    p.add_argument("--taxon", default="Vibrio", help="NCBI taxon name or taxid to search (default: Vibrio, taxid 662)")
    p.add_argument("--outgroup-taxon", default="Photobacterium",
                   help="taxon to take one outgroup genome from (default: Photobacterium); '' to skip")
    p.add_argument("--n-closest", type=int, default=15, help="nearest genomes to keep per query (default 15)")
    p.add_argument("--context-species", type=int, default=10,
                   help="reference genomes of the next-nearest species to add for context (default 10)")
    p.add_argument("--expand-species", type=int, default=2,
                   help="nearest species per query to fetch extra strains for (default 2)")
    p.add_argument("--per-species", type=int, default=25, help="max extra strains per expanded species (default 25)")
    p.add_argument("--strain-levels", default="complete_genome,chromosome",
                   help="assembly levels allowed for extra strains (default complete_genome,chromosome)")
    p.add_argument("--derep-dist", type=float, default=0.001,
                   help="skip a genome closer than this Mash distance to one already chosen (default 0.001, ~99.9%% ANI)")
    p.add_argument("--include", default=None, help="file of extra NCBI accessions to always include, one per line")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--sketch-size", type=int, default=10000)
    p.add_argument("--seed", type=int, default=42, help="random seed for subsampling strains")
    p.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"), help="NCBI API key (or env NCBI_API_KEY)")
    p.add_argument("--mash-sif", default=DEFAULT_MASH_SIF)
    p.add_argument("--mash-cmd", default=None, help="override the mash command, e.g. 'mash' or 'singularity exec x.sif mash'")
    return p.parse_args()


def main():
    args = parse_args()
    outdir = os.path.abspath(args.outdir)
    gdir, sdir, wdir = (os.path.join(outdir, d) for d in ("genomes", "selected", "work"))
    for d in (gdir, wdir):
        os.makedirs(d, exist_ok=True)

    queries = {}
    for q in args.queries:
        qid = safe_id(q)
        if qid in queries:
            sys.exit("ERROR: two query files map to the same id '{}'".format(qid))
        queries[qid] = os.path.abspath(q)
    log("Queries: " + ", ".join(queries))

    mash = mash_command(args, [outdir] + [os.path.dirname(p) for p in queries.values()])
    meta = {}  # accession -> metadata

    # ---- Stage 1: one reference genome per species --------------------------
    log("Searching NCBI RefSeq reference genomes for taxon '{}'".format(args.taxon))
    refs = search_taxon(args.taxon, True, [], args.api_key)
    if not refs:
        sys.exit("ERROR: no reference genomes found for '{}'".format(args.taxon))
    for r in refs:
        meta[r["accession"]] = r
    log("  {} reference genomes found".format(len(refs)))
    paths = download_many([r["accession"] for r in refs], gdir, args.threads)
    stage1 = {acc_id(a): p for a, p in paths.items()}
    id2acc = {acc_id(a): a for a in meta}

    D = mash_all_vs_all(mash, dict(queries, **stage1), os.path.join(wdir, "stage1"), args.threads, args.sketch_size)
    expand = []
    for q in queries:
        ranked = sorted(stage1, key=lambda c: D.get((q, c), 1.0))
        log("Nearest species references to {}:".format(q))
        for c in ranked[:8]:
            m = meta[id2acc[c]]
            log("    {:6.2f}% ANI  {:<18} {} {}".format(ani(D.get((q, c), 1.0)), m["accession"], m["organism"],
                                                     "[type]" if m["type_material"] else ""))
        picked = []
        for c in ranked:
            sp = meta[id2acc[c]]["species"]
            if sp and " sp." not in sp + " " and sp not in picked:
                picked.append(sp)
            if len(picked) >= args.expand_species:
                break
        expand.extend(s for s in picked if s not in expand)

    # ---- Stage 2: extra strains of the nearest species -----------------------
    rng = random.Random(args.seed)
    levels = [s for s in args.strain_levels.split(",") if s]
    extra = []
    for sp in expand:
        log("Searching extra strains of {}".format(sp))
        recs = [r for r in search_taxon(sp, False, levels, args.api_key)
                if r["accession"] not in meta and not r["ani_check"].lower().startswith("fail")
                and r["species"] == sp]
        complete = [r for r in recs if r["assembly_level"] == "Complete Genome"]
        pool = complete if len(complete) >= args.per_species else recs
        chosen = [r for r in pool if r["type_material"]]
        rest = [r for r in pool if not r["type_material"]]
        chosen += rng.sample(rest, max(0, min(len(rest), args.per_species - len(chosen))))
        log("  {} available, taking {}".format(len(recs), len(chosen)))
        for r in chosen:
            meta[r["accession"]] = r
            extra.append(r["accession"])

    forced = []
    if args.include:
        with open(args.include) as fh:
            want = [l.strip() for l in fh if l.strip() and not l.startswith("#")]
        for r in reports_by_accession(want, args.api_key):
            meta[r["accession"]] = r
            forced.append(r["accession"])
        missing = set(want) - set(forced)
        if missing:
            log("WARNING: no NCBI record for: " + ", ".join(sorted(missing)))

    outgroup = None
    if args.outgroup_taxon:
        log("Searching outgroup genome in '{}'".format(args.outgroup_taxon))
        og = search_taxon(args.outgroup_taxon, True, ["complete_genome", "chromosome"], args.api_key)
        og.sort(key=lambda r: (LEVEL_RANK.get(r["assembly_level"], 9), not r["type_material"], r["accession"]))
        if og:
            outgroup = og[0]["accession"]
            meta[outgroup] = og[0]
            log("  outgroup: {} {}".format(outgroup, og[0]["organism"]))
        else:
            log("  WARNING: no outgroup found; trees will be unrooted")

    paths.update(download_many(extra + forced + ([outgroup] if outgroup else []), gdir, args.threads))
    forced = [a for a in forced if a in paths]
    if outgroup and outgroup not in paths:
        log("  WARNING: outgroup download failed; trees will be unrooted")
        outgroup = None
    id2acc = {acc_id(a): a for a in meta}
    cands = {acc_id(a): p for a, p in paths.items() if a != outgroup}

    # ---- Final Mash and selection --------------------------------------------
    D = mash_all_vs_all(mash, dict(queries, **cands), os.path.join(wdir, "final"), args.threads, args.sketch_size)
    roles, selected = {}, []

    def too_close(c):
        return any(D.get((c, s), 1.0) < args.derep_dist for s in selected)

    for a in forced:
        selected.append(acc_id(a))
        roles[acc_id(a)] = "user_included"
    for q in queries:
        n = 0
        for c in sorted(cands, key=lambda c: D.get((q, c), 1.0)):
            if n >= args.n_closest:
                break
            if c in roles:
                n += 1
            elif not meta[id2acc[c]]["ani_check"].lower().startswith("fail") and not too_close(c):
                selected.append(c)
                roles[c] = "close_relative"
                n += 1

    min_q = lambda c: min(D.get((q, c), 1.0) for q in queries)
    seen = {meta[id2acc[s]]["species"] for s in selected}
    n_ctx = 0
    for c in sorted((c for c in stage1 if c in cands), key=min_q):
        if n_ctx >= args.context_species:
            break
        sp = meta[id2acc[c]]["species"]
        if c in roles or sp in seen or " sp." in sp + " ":
            continue
        selected.append(c)
        roles[c] = "species_context"
        seen.add(sp)
        n_ctx += 1
    if outgroup:
        selected.append(acc_id(outgroup))
        roles[acc_id(outgroup)] = "outgroup"

    # ---- Write outputs ---------------------------------------------------------
    if os.path.isdir(sdir):
        shutil.rmtree(sdir)
    os.makedirs(sdir)
    for c in selected:
        shutil.copyfile(paths[id2acc[c]], os.path.join(sdir, c + ".fna"))

    cols = ["id", "accession", "role", "organism", "strain", "assembly_level", "type_material",
            "refseq_category", "checkm_completeness", "checkm_contamination", "genome_size", "ani_check"]
    qcols = ["mash_ani_to_" + q for q in queries]
    with open(os.path.join(outdir, "selected_genomes.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols + qcols)
        for c in selected:
            m = meta[id2acc[c]]
            w.writerow([c, m["accession"], roles[c]] + [m[k] for k in cols[3:]] +
                       [ani(D[(q, c)]) if (q, c) in D else "" for q in queries])

    with open(os.path.join(outdir, "mash_nearest.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["query", "rank", "id", "accession", "organism", "mash_distance", "mash_ani", "selected"])
        for q in queries:
            for i, c in enumerate(sorted(cands, key=lambda c: D.get((q, c), 1.0))[:25], 1):
                m = meta[id2acc[c]]
                w.writerow([q, i, c, m["accession"], m["organism"], D.get((q, c), ""), ani(D.get((q, c), 1.0)),
                            "yes" if c in roles else "no"])

    with open(os.path.join(outdir, "labels.tsv"), "w") as fh:
        for q in queries:
            fh.write("{}\t{} (this study)\n".format(q, q))
        for c in selected:
            m = meta[id2acc[c]]
            name = m["organism"]
            if m["strain"] and m["strain"] not in name:
                name += " " + m["strain"]
            if m["type_material"]:
                name += " T"
            fh.write("{}\t{} ({})\n".format(c, name, m["accession"]))

    with open(os.path.join(outdir, "outgroup.txt"), "w") as fh:
        fh.write((acc_id(outgroup) if outgroup else "") + "\n")

    counts = {r: list(roles.values()).count(r) for r in set(roles.values())}
    log("Selected {} genomes {} -> {}".format(len(selected), counts, sdir))
    log("Review {} before running the pipeline.".format(os.path.join(outdir, "selected_genomes.tsv")))


if __name__ == "__main__":
    main()
