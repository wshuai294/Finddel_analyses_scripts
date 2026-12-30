#!/usr/bin/env python
"""The lineage name of a CPR sequence = its ggKbase BROAD group (shuai 2026-12-18, with the table of group levels: "cpr lineage
name use the broad group name"). History: 2026-12-08 the ggKbase group for the Figure 5 pairs; 2026-12-18 (morning) the ggKbase
group for every CPR genome ("in all figures and results, use such names"; bench/cpr_ggkbase_groups_release.tsv, in git until the
commit that brought this text: 30 names, the lineages within Parcubacteria on their own); the same day the levels table, which
puts those lineages under Parcubacteria as subgroups. This module is the ONE reader of the two tables shuai gave, both verbatim:

  bench/cpr_ggkbase_group_levels_release.tsv  genome_id, ggkbase_broad_group, ggkbase_subgroup, subgroup_status: the 219 circular
                                              CPR genomes of release complete_indels_2026-12-13. 11 broad groups (Parcubacteria
                                              127, Saccharibacteria 35, Microgenomates 24, Gracilibacteria 11, Absconditabacteria
                                              9, Dojkabacteria 4, Berkelbacteria 3, Doudnabacteria 3, Howlettbacteria,
                                              Katanobacteria, Peregrinibacteria 1 each); a subgroup only within Parcubacteria
                                              (19 subgroups, 110 genomes: Supported 109, Provisional 1)
  bench/cpr_ggkbase_groups.tsv                linkage, CPR_sequences, ggkbase_group: the 15 CPR sequences of the Figure 5 pairs,
                                              named at the finer level (Yanofskybacteria, Nomurabacteria, Uhrbacteria = subgroups
                                              of Parcubacteria); the only source for their 8 linear contigs. Its name is mapped
                                              to the broad group through the levels table

`group()` is the lineage name (the broad group), `subgroup()` the subgroup ('' when there is none): tables and source data only,
never a figure label, with ONE exception: Figure 5, its tables and its supplements keep the names they had, the finer ones of the
pair table (`fine()` = the subgroup where there is one, else the broad group; shuai 2026-12-18, after seeing Figure 5 with the
broad names: "Figure 5 的结果不要变，就用原来的，毕竟原来已经是对的cpr name了"). A sequence in neither table has no name here: `group()` raises KeyError, it never falls back to a GTDB
name. Ask shuai for the group.

A GTDB class is NOT a group under another name: Saccharimonadia = Saccharibacteria and Microgenomatia = Microgenomates hold the
same genomes, but the GTDB class Gracilibacteria = the groups Gracilibacteria + Absconditabacteria + Peregrinibacteria, and
Parcubacteria = most of Minisyncoccia and of Patescibacteriia. A figure that groups CPR genomes therefore groups by `group()`.

SHOWN / GROUP_COLOR: the groups that stand on their own in the figures (a row of Figure 2, a colour in ring 3 of Figure 3 c and
in the bar of Figure 4 supplement 1 b) and their one colour. The rule is Figure 2's: a group with at least 6 genomes in the model
set (one genome per strain cluster; bench/indel_landscape_data.py --min-genomes, which asserts that its rows are SHOWN). Every
other group is drawn as OTHER.

  python bench/cpr_names.py --check [--release <release folder>]
"""
import argparse
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
RELEASE_TABLE = os.path.join(HERE, "cpr_ggkbase_group_levels_release.tsv")
PAIR_TABLE = os.path.join(HERE, "cpr_ggkbase_groups.tsv")
TABLES = (RELEASE_TABLE, PAIR_TABLE)
RELEASE = "/groups/banfield/projects/multienv/findel/release/complete_indels_2026-12-13"

# in the order of the model-set genome counts of release 2026-12-13 (100, 28, 19, 9, 8; the six other groups have 11 together)
SHOWN = ["Parcubacteria", "Saccharibacteria", "Microgenomates", "Absconditabacteria", "Gracilibacteria"]
OTHER = "other CPR"
# Saccharibacteria, Microgenomates and Gracilibacteria keep the colours their GTDB classes had in Figure 3 until 2026-12-18 and
# Parcubacteria takes that of Minisyncoccia, the class most of its genomes are in. No group takes the orange of the gene cells of
# the T4SS matrix (Figure 4 supplement 1 b; #D55E00 and its tint), the rule that matrix had for its classes, and none a purple:
# rings 1 and 2 of the Figure 3 tree are a purple scale (inverted repeat length) next to the lineage ring
GROUP_COLOR = {"Parcubacteria": "#F4B6D2", "Saccharibacteria": "#F0E442", "Microgenomates": "#1B9E8A", "Absconditabacteria": "#56B4E9",
               "Gracilibacteria": "#6B3A0A", OTHER: "#BDBDBD"}
assert list(GROUP_COLOR) == SHOWN + [OTHER]


def _rows(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load():
    """sequence id -> (broad group = the lineage name, subgroup or '', subgroup status or '')."""
    names = {r["genome_id"]: (r["ggkbase_broad_group"], r["ggkbase_subgroup"] or "", r["subgroup_status"] or "") for r in _rows(RELEASE_TABLE)}
    broad_of = {}                       # a subgroup has one broad group
    for b, sub, st in names.values():
        assert bool(sub) == bool(st) and b
        if sub:
            assert broad_of.setdefault(sub, b) == b, f"{sub}: under {broad_of[sub]} and {b}"
    broad = {b for b, _, _ in names.values()}
    assert not broad & set(broad_of), "a name is a broad group and a subgroup"
    for r in _rows(PAIR_TABLE):         # named at the finer level: a subgroup, or a broad group without one
        s, g = r["CPR_sequences"], r["ggkbase_group"]
        assert g in broad_of or g in broad, f"{s}: {g} of the pair table is no group of the levels table; ask shuai for its broad group"
        b, sub = (broad_of[g], g) if g in broad_of else (g, "")
        if s in names:
            assert names[s][:2] == (b, sub), f"{s}: {names[s][:2]} in the levels table, {g} in the pair table"
        else:
            names[s] = (b, sub, "")
    assert all(b == b.strip() and sub == sub.strip() for b, sub, _ in names.values())
    assert all((names[r["CPR_sequences"]][1] or names[r["CPR_sequences"]][0]) == r["ggkbase_group"] for r in _rows(PAIR_TABLE))   # fine() = the pair table's name
    return names


_NAMES = None


def _names():
    global _NAMES
    if _NAMES is None:
        _NAMES = load()
    return _NAMES


def group(seq_id):
    """The ggKbase broad group of a CPR sequence = its lineage name; KeyError when shuai's tables do not hold it."""
    try:
        return _names()[seq_id][0]
    except KeyError:
        raise KeyError(f"{seq_id}: no ggKbase group in {RELEASE_TABLE} or {PAIR_TABLE}; ask shuai, do not use a GTDB name") from None


def subgroup(seq_id):
    """The ggKbase subgroup (a lineage within Parcubacteria), '' when the sequence has none. For tables, not for figure labels."""
    group(seq_id)
    return _names()[seq_id][1]


def fine(seq_id):
    """The name at the finer level: the subgroup where the sequence has one, else the broad group. For a sequence of the pair
    table this is the name written there. Figure 5, its tables and supplements only (see the module text)."""
    return subgroup(seq_id) or group(seq_id)


def status(seq_id):
    """Supported / Provisional for the subgroup, '' when there is none."""
    group(seq_id)
    return _names()[seq_id][2]


def shown(seq_id):
    """The group as a figure draws it: itself when it is one of SHOWN, else OTHER."""
    g = group(seq_id)
    return g if g in SHOWN else OTHER


def check(release):
    names = load()
    rel = {r["genome_id"] for r in _rows(os.path.join(release, "genomes.tsv")) if r["host_group"] == "CPR"}
    tab = {r["genome_id"] for r in _rows(RELEASE_TABLE)}
    assert tab == rel, f"only in the table: {sorted(tab - rel)[:5]}; only in the release: {sorted(rel - tab)[:5]}"
    pair = {r["CPR_sequences"] for r in _rows(PAIR_TABLE)}
    groups = sorted({v[0] for v in names.values()})
    assert set(SHOWN) <= set(groups)
    n_group, n_status = {}, {}
    for s in tab:
        n_group[names[s][0]] = n_group.get(names[s][0], 0) + 1
        n_status[names[s][2]] = n_status.get(names[s][2], 0) + 1
    print(f"{len(tab)} CPR genomes of {release} = the levels table; {len(pair & tab)} of the {len(pair)} pair-table sequences are in it "
          f"with the same name, {len(pair - tab)} only in the pair table; {len(groups)} broad groups {dict(sorted(n_group.items(), key=lambda x: -x[1]))}; "
          f"{len({v[1] for v in names.values() if v[1]})} subgroups; subgroup status {n_status}")
    for s in sorted(pair - tab):
        print(f"  {s}: {names[s][0]}" + (f" ({names[s][1]})" if names[s][1] else ""))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--release", default=RELEASE)
    a = ap.parse_args()
    if a.check:
        check(a.release)
