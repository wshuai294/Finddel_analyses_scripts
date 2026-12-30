"""Named layouts of the isolate folder used by the isolate-pair benchmark scripts (select_strain_sets, select_isolate_pairs,
pair_truth, build_pair_case): where the isolates' assemblies and reads live, the species table, the output root.

  hifi  (default)  PacBio HiFi isolates of batch 2: today's paths, unchanged.
  ont              public Oxford Nanopore R10.4.1 isolates (complete public assemblies renamed by
                   bench/ont_isolates/prepare_public_isolates.py): no hifiasm alternate contigs, no mapped-read ratio
                   (reads arrive later), no GTDB table.

Selection: environment variable FINDDEL_ISO_LAYOUT (hifi | ont), or `--layout` of select_isolate_pairs.py / the other
CLIs (they call set_layout). Modules call current() at call time, never at import time.
"""
from __future__ import annotations

import os
from dataclasses import dataclass

FINDDEL = "/groups/banfield/projects/multienv/findel"


@dataclass(frozen=True)
class Layout:
    name: str
    root: str                  # <root>/<iso>/...
    asm_pattern: str           # {iso}
    reads_pattern: str
    species_table: str
    out_root: str              # the pair benchmark's output root (pairs_todo, truth, cases)
    has_actg: bool             # hifiasm alternate contigs exist (gate actg_bp)
    has_map_ratio: bool        # <iso>.align.count.csv exists (gate map_ratio)
    has_gtdb: bool

    def asm(self, iso: str) -> str:
        return os.path.join(self.root, iso, self.asm_pattern.format(iso=iso))

    def reads(self, iso: str) -> str:
        return os.path.join(self.root, iso, self.reads_pattern.format(iso=iso))


LAYOUTS = {
    "hifi": Layout("hifi", "/home/shuaiw/borg/paper/isolation/batch2_results", "{iso}.hifiasm.p_ctg.rename.fa",
                   "{iso}.hifi.qc.fq.gz", f"{FINDDEL}/results/isolates_batch2/species_choice.tsv",
                   f"{FINDDEL}/sim/iso_pair_v1", True, True, True),
    "ont": Layout("ont", f"{FINDDEL}/ont_isolates/iso", "{iso}.asm.rename.fa", "{iso}.ont.qc.fq.gz",
                  f"{FINDDEL}/ont_isolates/species_choice.tsv", f"{FINDDEL}/sim/iso_pair_ont_v1", False, False, False),
}
_name: str | None = None


def set_layout(name: str) -> None:
    global _name
    if name not in LAYOUTS:
        raise SystemExit(f"unknown layout {name!r}; choose from {sorted(LAYOUTS)}")
    _name = name


def current() -> Layout:
    name = _name or os.environ.get("FINDDEL_ISO_LAYOUT", "hifi")
    if name not in LAYOUTS:
        raise SystemExit(f"FINDDEL_ISO_LAYOUT={name!r}: choose from {sorted(LAYOUTS)}")
    return LAYOUTS[name]


def preparse_layout(argv=None) -> None:
    """Honour `--layout NAME` found anywhere in argv (before the module's own parser builds its defaults)."""
    import sys
    a = list(sys.argv[1:] if argv is None else argv)
    for i, x in enumerate(a):
        if x == "--layout" and i + 1 < len(a):
            set_layout(a[i + 1])
        elif x.startswith("--layout="):
            set_layout(x.split("=", 1)[1])
