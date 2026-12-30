#!/usr/bin/env python
"""Hand-over folder: CPR sequences and non-CPR ("candidate host") sequences that share an LSR (large serine
recombinase) element at high nucleotide identity (pair ids L1..L12 of section E of
ladder/reports/cpr_host_linkages_table_2026-11-27.md).

usage: /home/shuaiw/miniconda3/envs/finddel/bin/python bench/export_cpr_host_pairs.py
           [--out /groups/banfield/projects/multienv/findel/share/cpr_host_pairs_2026-11-27] [--min-identity 0.95]
           [--min-len 2000] [--threads 4]

Pair rows come from two tables (F = /groups/banfield/projects/multienv/findel):
  (a) F/cpr_habitat_screen/2026-11-21/big_table.tsv (one row per block; release 2026-11-20). Filter: partner_class ==
      non_cpr; cpr_lsr and partner_lsr == in_block; identity >= --min-identity; block_len >=
      --min-len; partner_block_at_contig_end == no; rrna empty. Expected: 34 rows in 7 families (stops otherwise).
      `partial_in_block` of the screen is NOT an LSR partly inside the block: it is a Resolvase-only gene (141-213 aa,
      no Recombinase domain) inside the block. The first export (2026-11-27 morning) took it in by mistake and so
      held three pairs without a full LSR on both sides: L5 (host side), L8 and L9 (both sides); they are out.
  (b) F/cpr_host_screen/2026-11-24_lsr_elements/pairs.tsv (one row per CPR LSR element x non-CPR partner; release
      2026-11-24). Filter: identity >= --min-identity, lsr_in_block == 1, aligned_cols >= --min-len. Expected: R21093 (1
      host) and R23731 (3 hosts). The CPR side of (b) is a release INSERTION record (queries.tsv: element -> record_uid;
      complete_indels_ge500bp.fna / .tsv): the element is cut from the release record sequence. Whether the element is in
      the written CPR genome is decided by mapping it to the genome (>= 90 % of the element aligned in one primary
      alignment = in the assembly). If not (empty site, the insertion is an allele), cpr_block_start = cpr_block_end =
      the base before the insertion (VCF POS of the record) and cpr_block_in_assembly = no.
The pair id of a row comes from a small documented dict (PAIR_A / PAIR_B below); coordinates, identities, names, lengths and
taxonomy come from the tables (manifest.tsv, cpr_contigs.tsv, release genomes.tsv, the GTDB tables of the manifest).

Writes into --out:
  cpr_genomes.fasta   every CPR sequence once (circular release genome = the genome FASTA; any other contig = cut from its
                      sample's assembly, streamed or through an existing .fai, no index is written)
  host_genomes.fasta  every non-CPR partner sequence once (same rule); most are single contigs, not genomes (host_type)
  shared_blocks.fasta per pair row two records (L6|cpr|ID:START-END|host=ID, L6|host|ID:START-END|cpr=ID), the host block in
                      the orientation of the CPR block (rev-comp when strand is -)
  pairs.tsv           one row per block (sorted by pair id, identity descending), 1-based closed coordinates
  sequences.tsv       one row per FASTA record of the two genome files
Checks printed at the end: ids / lengths / coordinates against the tables, a mappy asm20 re-alignment of the two block
records of every row (identity within 0.5 percentage points and aligned length >= 90 % of block_len, else listed, never
dropped), CPR block present in the written CPR sequence, totals.
Contig names: the table name is the assembly name; for the CoronaMine assemblies (susan, susan2) the id is
<sample>_<number>_<C|L> (as in the release); the assembly name is kept in cpr_contig_in_assembly / host_contig_in_assembly.
"""
import argparse
import collections
import csv
import gzip
import os
import re
import sys

import mappy
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import strip_id_prefix

csv.field_size_limit(sys.maxsize)

F = "/groups/banfield/projects/multienv/findel"
BIG = F + "/cpr_habitat_screen/2026-11-21/big_table.tsv"
MANIFEST = F + "/cpr_habitat_screen/2026-11-21/manifest.tsv"
PAIRS_B = F + "/cpr_host_screen/2026-11-24_lsr_elements/pairs.tsv"
BLOCKS_B = F + "/cpr_host_screen/2026-11-24_lsr_elements/blocks.tsv"
QUERIES_B = F + "/cpr_host_screen/2026-11-24_lsr_elements/queries.tsv"
LSRGENES_B = F + "/cpr_host_screen/2026-11-24_lsr_elements/lsr_genes.tsv"
REL = F + "/release/complete_indels_2026-11-24"
GENOMES = REL + "/genomes.tsv"
REC_TSV = REL + "/complete_indels_ge500bp.tsv"
REC_FNA = REL + "/complete_indels_ge500bp.fna"
OK_LSR = {"in_block"}          # a full LSR gene (Resolvase + Recombinase) in the block; partial_in_block = Resolvase only

# pair id of the block rows of table (a): (family, key) -> id. key = a CPR contig set (H0069), a partner genus (H0681) or
# None (the family is one pair).
PAIR_A = {
    "wastewater_sludge_H0069": {"madison_191009a_106_C": "L1", "madison_210120a_413_C": "L2", "madison_210127a_74_C": "L2"},
    "wastewater_sludge_H0681": {"Syntrophorhabdus": "L4", "UBA4810": "L5"},      # keyed by partner genus
    "wastewater_sludge_H0799": "L6", "wastewater_sludge_H0004": "L7", "wastewater_sludge_H0031": "L8",
    "panda_gut_H0004": "L9", "mine_CoronaMine_H0006": "L10", "pig_gut_H0006": "L11", "wastewater_sludge_H0908": "L12",
}
PAIR_B = {"R21093": "L3", "R23731": "L4"}                                         # element -> id
EXPECT_A = {"wastewater_sludge_H0069": 18, "wastewater_sludge_H0681": 6, "wastewater_sludge_H0799": 4,
            "wastewater_sludge_H0004": 3, "mine_CoronaMine_H0006": 1, "pig_gut_H0006": 1, "wastewater_sludge_H0908": 1}
EXPECT_B = {"R21093": 1, "R23731": 3}

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def rc(s):
    return s.translate(COMP)[::-1]


def tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def pair_num(p):
    return int(p[1:])


# ---------------------------------------------------------------- FASTA access without writing an index
class FastaSource:
    """Fetch named records from one FASTA: through an existing .fai (offset seek) or by streaming (stops when all found)."""

    def __init__(self, path):
        self.path = path
        self.fai = None
        if os.path.exists(path + ".fai"):
            self.fai = {}
            for ln in open(path + ".fai"):
                p = ln.rstrip("\n").split("\t")
                self.fai[p[0]] = (int(p[1]), int(p[2]), int(p[3]), int(p[4]))

    def fetch(self, names):
        names = set(names)
        out = {}
        if self.fai is not None:
            with open(self.path, "rb") as f:
                for n in names:
                    if n not in self.fai:
                        continue
                    ln, off, lb, lw = self.fai[n]
                    nbytes = ln + (ln // lb) * (lw - lb) + (lw - lb)
                    f.seek(off)
                    out[n] = f.read(nbytes).decode().replace("\n", "").replace("\r", "")[:ln].upper()
            return out
        opener = gzip.open if self.path.endswith(".gz") else open
        cur, buf = None, []
        with opener(self.path, "rt") as f:
            for ln in f:
                if ln.startswith(">"):
                    if cur in names:
                        out[cur] = "".join(buf).upper()
                        if len(out) == len(names):
                            return out
                    cur = ln[1:].split()[0]
                    buf = []
                elif cur in names:
                    buf.append(ln.strip())
            if cur in names:
                out[cur] = "".join(buf).upper()
        return out


def first_record(path):
    name, buf = None, []
    with open(path) as f:
        for ln in f:
            if ln.startswith(">"):
                if name is not None:
                    break
                name = ln[1:].split()[0]
            else:
                buf.append(ln.strip())
    return name, "".join(buf).upper()


def gc(s):
    s = s.upper()
    n = sum(s.count(b) for b in "ACGT")
    return (s.count("G") + s.count("C")) / n if n else 0.0


def wrap(s, w=80):
    return "\n".join(s[i:i + w] for i in range(0, len(s), w))


# ---------------------------------------------------------------- naming, samples, taxonomy
def seq_id(sample, contig):
    """Id of a contig: the assembly name, except the CoronaMine assemblies (<sample>_<num>_<C|L>, as in the release)."""
    if contig.startswith(sample + "_"):
        return contig
    m = re.search(r"_PB_(\d+_[CL])$", contig)
    if m:
        return f"{sample}_{m.group(1)}"
    return contig


def sample_of(contig_id, samples):
    m = re.match(r"^(.*)_\d+_[CL]$", contig_id)
    if m and m.group(1) in samples:
        return m.group(1)
    raise SystemExit(f"cannot derive the sample of {contig_id}")


class Taxo:
    """GTDB classification of a contig: release genomes.tsv first, else the GTDB tables of the sample's manifest row."""

    def __init__(self, manifest, genomes):
        self.manifest = manifest
        self.rel = {g["genome_id"]: g for g in genomes}
        self.cache = {}

    def tables(self, sample):
        if sample not in self.cache:
            cls = {}
            for t in self.manifest[sample]["gtdb_tables"].split(","):
                if t and os.path.exists(t):
                    for r in tsv(t):
                        cls[r["user_genome"]] = r["classification"]
            self.cache[sample] = cls
        return self.cache[sample]

    def get(self, sample, contig_id, contig_name):
        if contig_id in self.rel:
            return self.rel[contig_id]["taxonomy"]
        cls = self.tables(sample)
        return cls.get(contig_name) or cls.get(contig_id) or ""


def tax_rank(tax, p):
    m = re.search(p + r"__([^;]*)", tax or "")
    return m.group(1) if m else ""


# ---------------------------------------------------------------- the pair rows
def rows_a(min_id, min_len):
    big = tsv(BIG)
    sel = [r for r in big if r["partner_class"] == "non_cpr" and r["cpr_lsr"] in OK_LSR and r["partner_lsr"] in OK_LSR
           and float(r["identity"]) >= min_id and int(r["block_len"]) >= min_len
           and r["partner_block_at_contig_end"] == "no" and r["rrna"] == ""]
    cnt = collections.Counter(r["family"] for r in sel)
    if len(sel) != 34 or dict(cnt) != EXPECT_A:
        raise SystemExit(f"table (a) filter gives {len(sel)} rows / {dict(cnt)}; expected 34 rows / {EXPECT_A}")
    out = []
    for r in sel:
        m = PAIR_A[r["family"]]
        if isinstance(m, str):
            pid = m
        elif r["family"] == "wastewater_sludge_H0069":
            pid = m[r["cpr_contig"]]
        else:
            g = tax_rank(r["partner_gtdb"], "g")
            pid = m[g]
        out.append(dict(src="cpr_habitat_screen/big_table.tsv", pair=pid, row=r))
    return out


def rows_b(min_id, min_len):
    pr = [r for r in tsv(PAIRS_B) if r["identity"] and float(r["identity"]) >= min_id and r["lsr_in_block"] == "1"
          and r["aligned_cols"] and int(r["aligned_cols"]) >= min_len]
    cnt = collections.Counter(r["element"] for r in pr)
    if dict(cnt) != EXPECT_B:
        raise SystemExit(f"table (b) filter gives {dict(cnt)}; expected {EXPECT_B}")
    blocks = {(r["element"], r["partner"]): r for r in tsv(BLOCKS_B)}
    return [dict(src="cpr_host_screen/2026-11-24_lsr_elements/pairs.tsv", pair=PAIR_B[r["element"]], row=r,
                 blk=blocks[(r["element"], r["partner"])]) for r in pr]


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default=F + "/share/cpr_host_pairs_2026-11-27")
    ap.add_argument("--min-identity", type=float, default=0.95)
    ap.add_argument("--min-len", type=int, default=2000)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    manifest = {r["sample"]: r for r in tsv(MANIFEST)}
    genomes = tsv(GENOMES)
    rel = {g["genome_id"]: g for g in genomes}
    taxo = Taxo(manifest, genomes)
    ra, rb = rows_a(a.min_identity, a.min_len), rows_b(a.min_identity, a.min_len)
    print(f"table (a): {len(ra)} rows; table (b): {len(rb)} rows")

    # ---- the sequence list: id -> dict(role, sample, contig, release?)
    seqs = {}            # (role, id) -> info

    def want(role, sample, contig, tbl_len, cpr_circular=None):
        sid = seq_id(sample, contig)
        key = (role, sid)
        if key not in seqs:
            in_rel = sid in rel and sid.endswith("_C")
            typ = "circular_genome" if in_rel else ("circular_contig" if sid.endswith("_C") else "linear_contig")
            seqs[key] = dict(id=sid, role=role, sample=sample, contig=contig, in_release=in_rel, type=typ, pairs=set(),
                             table_len=set())
        if tbl_len:
            seqs[key]["table_len"].add(int(tbl_len))
        return sid

    prs = []             # pair rows (dicts)
    for x in ra:
        r = x["row"]
        cs, ps = r["cpr_sample"], r["partner_sample"]
        cid = want("CPR", cs, r["cpr_contig"], r["cpr_length"])
        hid = want("host", ps, r["partner_contig"], r["partner_length"])
        prs.append(dict(pair=x["pair"], src=x["src"], cpr=cid, host=hid, cs=cs, hs=ps,
                        cstart=int(r["cpr_start"]), cend=int(r["cpr_end"]), hstart=int(r["partner_start"]),
                        hend=int(r["partner_end"]), strand=r["strand"], blen=int(r["block_len"]),
                        ident=float(r["identity"]), same="yes" if r["same_sample"] == "yes" else "no",
                        cgene=r["cpr_lsr_genes"], hgene=r["partner_lsr_genes"],
                        crec=r["cpr_complete_records"], hrec=r["partner_complete_records"],
                        cgid=r["cpr_release_genome_id"], hgid=r["partner_release_genome_id"],
                        cname=r["cpr_contig"], hname=r["partner_contig"], cgtdb=r["cpr_gtdb"], hgtdb=r["partner_gtdb"],
                        kind="a", genes_b=None))
    queries = {r["element"]: r for r in tsv(QUERIES_B)}
    lsrg = collections.defaultdict(list)
    for g in tsv(LSRGENES_B):
        lsrg[g["rec"]].append(f"{g['start']}-{g['end']}:{g['strand']}:{g['aa_len']}aa:{g['pfam'].replace(';', '+')}")
    samples = set(manifest)
    for x in rb:
        r, b = x["row"], x["blk"]
        q = queries[r["element"]]
        cid_name, hid_name = r["cpr_genome"], r["partner"]
        cs, hs = sample_of(cid_name, samples), sample_of(hid_name, samples)
        cid = want("CPR", cs, cid_name, rel[cid_name]["genome_length"] if cid_name in rel else None)
        hid = want("host", hs, hid_name, b["target_len"])
        prs.append(dict(pair=x["pair"], src=x["src"], cpr=cid, host=hid, cs=cs, hs=hs, cstart=None, cend=None,
                        hstart=int(r["target_start"]), hend=int(r["target_end"]), strand=r["strand"],
                        blen=int(r["aligned_cols"]), ident=float(r["identity"]),
                        same="yes" if r["same_sample"] == "1" else "no",
                        cgene="element:" + ";".join(lsrg[r["element"]]), hgene="",
                        crec=q["record_uid"], hrec=r["partner_records"], cgid=cid_name, hgid=hid_name if hid_name in rel else "",
                        cname=cid_name, hname=hid_name, cgtdb="", hgtdb="", kind="b", element=r["element"],
                        record=q["record_uid"], elen=int(q["element_len"])))
    for p in prs:
        seqs[("CPR", p["cpr"])]["pairs"].add(p["pair"])
        seqs[("host", p["host"])]["pairs"].add(p["pair"])

    # ---- read the sequences
    seqtxt = {}
    by_asm = collections.defaultdict(list)
    for key, s in seqs.items():
        if s["in_release"]:
            g = rel[s["id"]]
            name, txt = first_record(g["genome_fasta"])
            s["source"] = g["genome_fasta"]
            seqtxt[key] = txt
            if int(g["genome_length"]) != len(txt):
                print(f"WARNING release genome length {s['id']}: genomes.tsv {g['genome_length']} vs FASTA {len(txt)}")
        else:
            asm = manifest[s["sample"]]["assembly"]
            s["source"] = asm
            by_asm[asm].append(key)
    for asm, keys in by_asm.items():
        got = FastaSource(asm).fetch([seqs[k]["contig"] for k in keys])
        for k in keys:
            c = seqs[k]["contig"]
            if c not in got:
                raise SystemExit(f"contig {c} ({k}) not found in {asm}")
            seqtxt[k] = got[c]
    print(f"{len(seqs)} sequences read ({sum(1 for s in seqs.values() if s['in_release'])} from release genome FASTAs)")

    # ---- table (b): the CPR block from the release record, in-assembly test, block coordinates
    rectsv = {r["record_uid"]: r for r in tsv(REC_TSV)}
    recfa = FastaSource(REC_FNA)
    notes = []
    for p in prs:
        p["cpr_in_asm"] = "yes"
        if p["kind"] != "b":
            continue
        uid = p["record"]
        rec = rectsv[uid]
        ins = recfa.fetch([uid]).get(uid)
        if ins is None:
            raise SystemExit(f"record {uid} not in {REC_FNA}")
        p["cblock_seq"] = ins
        p["blen_cpr_rec"] = len(ins)
        gseq = seqtxt[("CPR", p["cpr"])]
        al = mappy.Aligner(seq=gseq, preset="asm20", n_threads=a.threads)
        hits = [h for h in al.map(ins) if h.is_primary]
        cov = max((h.q_en - h.q_st for h in hits), default=0) / len(ins)
        if cov >= 0.9:
            h = max(hits, key=lambda h: h.q_en - h.q_st)
            p["cpr_in_asm"] = "yes"
            p["cstart"], p["cend"] = h.r_st + 1, h.r_en
            notes.append(f"{p['pair']} {uid}: element aligns to the written genome ({cov:.3f} of {len(ins)} bp, "
                         f"{p['cpr']}:{h.r_st + 1}-{h.r_en})")
        else:
            p["cpr_in_asm"] = "no"
            p["cstart"] = p["cend"] = int(rec["vcf_pos"])
            notes.append(f"{p['pair']} {uid}: element NOT in the written genome (best primary hit {cov:.3f} of {len(ins)} bp): "
                         f"insertion allele after {p['cpr']}:{rec['vcf_pos']}, release record sequence used as the CPR block")

    # ---- blocks, FASTA, re-alignment
    for p in prs:
        cs_ = seqtxt[("CPR", p["cpr"])]
        hs_ = seqtxt[("host", p["host"])]
        if p["cpr_in_asm"] == "yes" and p["kind"] == "a":
            p["cblock"] = cs_[p["cstart"] - 1:p["cend"]]
        elif p["kind"] == "b":
            p["cblock"] = p["cblock_seq"] if p["cpr_in_asm"] == "no" else cs_[p["cstart"] - 1:p["cend"]]
        hb = hs_[p["hstart"] - 1:p["hend"]]
        p["hblock"] = rc(hb) if p["strand"] == "-" else hb
        al = mappy.Aligner(seq=p["cblock"], preset="asm20", n_threads=a.threads)
        hits = list(al.map(p["hblock"]))
        # non-overlapping best chain on the host block: primaries + supplementaries, summed on the query span
        tot_m = tot_b = tot_q = 0
        used = []
        for h in sorted(hits, key=lambda h: -(h.q_en - h.q_st)):
            if any(min(h.q_en, e) - max(h.q_st, s) > 0.5 * (h.q_en - h.q_st) for s, e in used):
                continue
            used.append((h.q_st, h.q_en))
            tot_m += h.mlen
            tot_b += h.blen
            tot_q += h.q_en - h.q_st
        p["re_ident"] = tot_m / tot_b if tot_b else 0.0
        p["re_len"] = tot_q

    # ---- metadata
    def meta(role, key):
        s = seqs[key]
        sm = s["sample"]
        s["environment"] = manifest[sm]["environment"]
        tax = ""
        for p in prs:
            if (role == "CPR" and p["cpr"] == s["id"]) or (role == "host" and p["host"] == s["id"]):
                tax = p["cgtdb"] if role == "CPR" else p["hgtdb"]
                if tax:
                    break
        s["taxonomy"] = tax or taxo.get(sm, s["id"], s["contig"])
        s["length"] = len(seqtxt[key])
        s["gc"] = gc(seqtxt[key])

    for key in seqs:
        meta(key[0], key)

    # ---- write FASTAs
    def hdr(s):
        return (f">{s['id']} role={s['role'] if s['role'] == 'CPR' else 'host'} pairs={','.join(sorted(s['pairs'], key=pair_num))} "
                f"sample={s['sample']} type={s['type']} length={s['length']} taxonomy={s['taxonomy']}")

    def sort_ids(role):
        return sorted((k for k in seqs if k[0] == role), key=lambda k: (min(pair_num(x) for x in seqs[k]["pairs"]), k[1]))

    files = {"CPR": "cpr_genomes.fasta", "host": "host_genomes.fasta"}
    totals = {}
    for role, fn in files.items():
        tot = 0
        with open(f"{a.out}/{fn}", "w") as f:
            for k in sort_ids(role):
                f.write(hdr(seqs[k]) + "\n" + wrap(seqtxt[k]) + "\n")
                tot += len(seqtxt[k])
        totals[role] = tot

    used_ids = collections.Counter()
    prs.sort(key=lambda p: (pair_num(p["pair"]), -p["ident"], p["cpr"], p["host"]))
    with open(f"{a.out}/shared_blocks.fasta", "w") as f:
        for p in prs:
            cid = f"{p['pair']}|cpr|{p['cpr']}:{p['cstart']}-{p['cend']}|host={p['host']}"
            hid = f"{p['pair']}|host|{p['host']}:{p['hstart']}-{p['hend']}|cpr={p['cpr']}"
            used_ids[cid] += 1
            if used_ids[cid] > 1:
                raise SystemExit(f"two blocks with the same id {cid} (same CPR and host sequence, same coordinates)")
            p["block_id_cpr"], p["block_id_host"] = cid, hid
            csrc = ("block cut from the CPR sequence" if p["cpr_in_asm"] == "yes"
                    else f"block = release record {p['record']} (insertion allele; empty site in the written genome)")
            f.write(f">{cid} role=CPR_block pair={p['pair']} length={len(p['cblock'])} identity={p['ident']} {csrc.replace(' ', '_')}\n"
                    f"{wrap(p['cblock'])}\n")
            f.write(f">{hid} role=host_block pair={p['pair']} length={len(p['hblock'])} strand={p['strand']} "
                    f"orientation=of_the_CPR_block\n{wrap(p['hblock'])}\n")

    # ---- pairs.tsv
    cols = ["pair_id", "cpr_sequence", "cpr_sample", "cpr_environment", "cpr_taxonomy", "cpr_class", "cpr_type", "cpr_length",
            "cpr_block_start", "cpr_block_end", "host_sequence", "host_sample", "host_environment", "host_taxonomy",
            "host_phylum", "host_genus", "host_type", "host_length", "host_block_start", "host_block_end", "strand",
            "block_length", "identity", "same_sample", "cpr_lsr_gene", "host_lsr_gene", "cpr_findel_record",
            "host_findel_record", "cpr_block_in_assembly", "source_table", "realigned_identity", "realigned_length",
            "cpr_contig_in_assembly", "host_contig_in_assembly", "cpr_block_id", "host_block_id"]

    def recs(txt, gid, kind):
        if not txt:
            return ""
        if kind == "b":
            return txt
        return ";".join(f"{gid}|{strip_id_prefix(e.split(':')[0])}" for e in txt.split(";") if e)   # prefix-free join key

    with open(f"{a.out}/pairs.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for p in prs:
            c, h = seqs[("CPR", p["cpr"])], seqs[("host", p["host"])]
            row = [p["pair"], p["cpr"], c["sample"], c["environment"], c["taxonomy"], tax_rank(c["taxonomy"], "c"),
                   c["type"], c["length"], p["cstart"], p["cend"], p["host"], h["sample"], h["environment"], h["taxonomy"],
                   tax_rank(h["taxonomy"], "p"), tax_rank(h["taxonomy"], "g"), h["type"], h["length"], p["hstart"],
                   p["hend"], p["strand"], p["blen"], p["ident"], p["same"], p["cgene"], p["hgene"],
                   recs(p["crec"], p["cgid"], p["kind"]) if p["kind"] == "a" else p["crec"],
                   recs(p["hrec"], p["hgid"] or p["host"], p["kind"]) if p["kind"] == "a" else p["hrec"],
                   p["cpr_in_asm"], p["src"], f"{p['re_ident']:.4f}", p["re_len"], c["contig"], h["contig"],
                   p["block_id_cpr"], p["block_id_host"]]
            f.write("\t".join(str(v) for v in row) + "\n")

    # ---- sequences.tsv
    with open(f"{a.out}/sequences.tsv", "w") as f:
        f.write("\t".join(["sequence_id", "role", "file", "sample", "environment", "taxonomy", "type", "length", "gc",
                           "pair_ids", "source_path", "contig_in_assembly"]) + "\n")
        for role, fn in files.items():
            for k in sort_ids(role):
                s = seqs[k]
                f.write("\t".join(str(v) for v in [s["id"], role, fn, s["sample"], s["environment"], s["taxonomy"], s["type"],
                                                   s["length"], f"{s['gc']:.4f}",
                                                   ",".join(sorted(s["pairs"], key=pair_num)), s["source"],
                                                   s["contig"]]) + "\n")

    # ---- checks
    print("\n== checks ==")
    for n in notes:
        print("(b)", n)
    bad = []
    for key, s in seqs.items():
        if s["table_len"] and s["table_len"] != {s["length"]}:
            bad.append(f"length: {s['role']} {s['id']} table {sorted(s['table_len'])} vs written {s['length']}")
    for p in prs:
        c, h = seqs[("CPR", p["cpr"])], seqs[("host", p["host"])]
        if p["cpr_in_asm"] == "yes" and not (1 <= p["cstart"] <= p["cend"] <= c["length"]):
            bad.append(f"cpr block outside sequence: {p['pair']} {p['cpr']} {p['cstart']}-{p['cend']} / {c['length']}")
        if not (1 <= p["hstart"] <= p["hend"] <= h["length"]):
            bad.append(f"host block outside sequence: {p['pair']} {p['host']} {p['hstart']}-{p['hend']} / {h['length']}")
        # block_len of the tables = alignment columns (indels counted), not the CPR span: allowed to differ by 2 %
        if p["cpr_in_asm"] == "yes" and abs(len(p["cblock"]) - p["blen"]) > 0.02 * p["blen"]:
            bad.append(f"block_len: {p['pair']} {p['cpr']} {p['host']} table {p['blen']} vs cut {len(p['cblock'])}")
    # ids unique in the FASTA of their role
    for role, fn in files.items():
        ids = [ln[1:].split()[0] for ln in open(f"{a.out}/{fn}") if ln.startswith(">")]
        dup = [i for i, n in collections.Counter(ids).items() if n > 1]
        if dup:
            bad.append(f"duplicate ids in {fn}: {dup}")
        used = {p["cpr"] if role == "CPR" else p["host"] for p in prs}
        if used != set(ids):
            bad.append(f"ids of pairs.tsv and {fn} differ: {sorted(used ^ set(ids))}")
    for b in bad:
        print("FAIL", b)
    print(f"id / length / coordinate failures: {len(bad)}")
    disagree = []
    for p in prs:
        ok_id = abs(p["re_ident"] - p["ident"]) <= 0.005
        ok_len = p["re_len"] >= 0.9 * p["blen"]
        if not (ok_id and ok_len):
            disagree.append(p)
            print(f"DISAGREE {p['pair']} {p['cpr']} {p['host']}: table identity {p['ident']} len {p['blen']}, realigned "
                  f"{p['re_ident']:.4f} / {p['re_len']}")
    print(f"re-alignment disagreements: {len(disagree)} of {len(prs)} rows")
    notin = [p for p in prs if p["cpr_in_asm"] == "no"]
    print(f"rows whose CPR block is NOT in the written CPR sequence: {len(notin)}: "
          + ", ".join(sorted({f'{p["pair"]} {p["cpr"]}' for p in notin})))
    cnt = collections.Counter(p["pair"] for p in prs)
    print("rows per pair id:", ", ".join(f"{k}={cnt[k]}" for k in sorted(cnt, key=pair_num)))
    ncpr = sum(1 for k in seqs if k[0] == "CPR")
    print(f"CPR sequences {ncpr} ({totals['CPR']} bp), host sequences {len(seqs) - ncpr} ({totals['host']} bp)")
    print("host types:", dict(collections.Counter(s["type"] for s in seqs.values() if s["role"] == "host")))
    print("CPR types:", dict(collections.Counter(s["type"] for s in seqs.values() if s["role"] == "CPR")))


if __name__ == "__main__":
    main()
