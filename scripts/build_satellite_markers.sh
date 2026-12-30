#!/bin/bash
# Build the satellite-marker HMM set that `finddel annotate` searches (finddel/satellite.py, the phage_satellite class,
# 2026-11-09). One profile per family, one category per profile, written once into the data dir:
#   <out>/satellite_markers.hmm (+ hmmpress)   the profiles
#   <out>/markers.tsv                          name, accession, category, cutoff (ga | evalue), source
# Sources: (a) Pfam 36 (/shared/db/pfam/36/Pfam-A.hmm) fetched by ACCESSION; 125 of SatelliteFinder's 143 profiles are
# older versions of Pfam families, so Pfam 36 is taken once and never two copies of one family; (b) the 18
# SatelliteFinder profiles that are no Pfam family (sid, the PLE_* markers) from the container's model folder
# (db/satellite_finder/models/SatelliteFinder/profiles/, copied out of gempasteur/satellite_finder:0.9.1).
# Categories = the vocabulary of finddel/satellite.py. Pfam profiles are used at their GA cut-off, the custom ones at
# i-evalue <= 0.01 and profile coverage >= 0.4 (SatelliteFinder's model_conf.xml). The build aborts on any missing
# accession. Usage: bash scripts/build_satellite_markers.sh [out dir]
set -euo pipefail
export PATH=/shared/software/bin:$PATH
PFAM=/shared/db/pfam/36/Pfam-A.hmm
SF=/groups/banfield/projects/multienv/findel/db/satellite_finder/models/SatelliteFinder
OUT=${1:-/groups/banfield/projects/multienv/findel/db/satellite_markers}
mkdir -p $OUT; cd $OUT
# Pfam name -> accession index (NAME / ACC pairs of the HMM file)
awk '/^NAME/{n=$2} /^ACC/{print n"\t"$2}' $PFAM > pfam36_name_acc.tsv
# name<TAB>category: the families by name (globs expand against the index), by category
cat > request.tsv <<'EOF'
Phage_integrase	int_tyr
Resolvase	int_ser
Recombinase	int_ser
Phage_AlpA	alpA
HTH_17	regulator
HTH_3	regulator
Prim-Pol	prirep
PriCT_1	prirep
PriCT_2	prirep
D5_N	prirep
Pox_D5	prirep
AAA_25	prirep_weak
Toprim	toprim
zf-CHC2	zf_chc2
Terminase_2	terS
Terminase_4	terS
Phage_Nu1	terS
Phage_term_sma	terS
Psu	psu
Ogr_Delta	ogr_delta
Phage_ASH	ash
Phage_capsid	capsid
Phage_cap_E	capsid
TerL_ATPase	terL
Terminase_3	terL
Terminase_6N	terL
Terminase_6C	terL
GpA_ATPase	terL
DNA_pack_N	terL
Phage_portal	portal
Portal_Gp20	portal
Phage_prot_Gp6	portal
Phage_connect_1	headtail
Phage_H_T_join	headtail
Head-tail_con	headtail
Sipho_tail	tail
Tape_meas_lam_C	tail
Baseplate_J	tail
Phage_base_V	tail
Phage_GPD	tail
Phage_T7_tail	tail
phage_tail_N	tail
Phage_min_tail	tail
HK97-gp10_like	tail
Caudo_TAP	tail
Phage_T4_gp36	tail
Phage_tail_*	tail
Phage_TTP_*	tail
Phage_sheath*	tail
Phage_tube*	tail
Phage_fiber*	tail
Phage_holin*	holin
Holin_*	holin
Relaxase	relaxase
MobA_MobL	relaxase
Mob_Pre	relaxase
TrwC	relaxase
CagE_TrbE_VirB	t4ss
TrbL	t4ss
T4SS-DNA_transf	t4ss
TraG_N	t4ss
ParE_toxin	ta
ParD_antitoxin	ta
RelE	ta
RelB	ta
HigB_toxin	ta
YafQ_toxin	ta
YoeB_toxin	ta
PhdYeFM_antitox	ta
MazE_antitoxin	ta
PemK_toxin	ta
VapB_antitoxin	ta
HicA_toxin	ta
HicB	ta
EOF
python3 - <<'EOF'
import fnmatch, re, sys, subprocess, os
idx = {}
for l in open("pfam36_name_acc.tsv"):
    n, a = l.rstrip("\n").split("\t"); idx[n] = a
rows, missing = [], []
for l in open("request.tsv"):
    if not l.strip(): continue
    pat, cat = l.rstrip("\n").split("\t")
    names = [n for n in idx if fnmatch.fnmatchcase(n, pat)] if any(c in pat for c in "*?") else ([pat] if pat in idx else [])
    if not names:
        missing.append(pat); continue
    for n in sorted(names):
        rows.append((n, idx[n], cat, "ga", "Pfam36"))
# the tail families of SatelliteFinder's PICI model, by accession (names may have changed since their Pfam version)
acc2name = {a.split(".")[0]: n for n, a in idx.items()}
for m in re.finditer(r'name="(tail|holin)_(PF\d+)\.\d+"', open(os.environ["SF"] + "/definitions/PICI.xml").read()):
    cat, acc = ("tail" if m.group(1) == "tail" else "holin"), m.group(2)
    n = acc2name.get(acc)
    if n is None:
        missing.append(f"{m.group(1)}_{acc} (PICI model)"); continue
    if not any(r[1].split(".")[0] == acc for r in rows):
        rows.append((n, idx[n], cat, "ga", "Pfam36 (SatelliteFinder PICI model)"))
if missing:
    sys.exit("MISSING in Pfam 36: " + ", ".join(missing))
seen = set(); uniq = []
for r in rows:
    if r[1] not in seen:
        seen.add(r[1]); uniq.append(r)
with open("pfam_accessions.txt", "w") as fh:
    fh.write("\n".join(r[1] for r in uniq) + "\n")
# the non-Pfam SatelliteFinder profiles
custom = []
for f in sorted(os.listdir(os.environ["SF"] + "/profiles")):
    if "_PF" in f: continue
    name = f[:-4]
    cat = "sid" if name == "sid" else "ple"
    custom.append((name, "", cat, "evalue", "SatelliteFinder 0.9.1"))
with open("markers.tsv", "w") as fh:
    fh.write("name\taccession\tcategory\tcutoff\tsource\n")
    for r in uniq + custom:
        fh.write("\t".join(r) + "\n")
open("custom_files.txt", "w").write("\n".join(os.environ["SF"] + "/profiles/" + c[0] + ".hmm" for c in custom) + "\n")
print(f"{len(uniq)} Pfam families, {len(custom)} custom profiles")
EOF
hmmfetch -f $PFAM pfam_accessions.txt > pfam_part.hmm
# a Pfam HMM's NAME line is the family name; the custom profiles keep their own names (sid, PLE_*)
cat pfam_part.hmm $(cat custom_files.txt) > satellite_markers.hmm
rm -f satellite_markers.hmm.h3?; hmmpress satellite_markers.hmm > /dev/null
echo "profiles in file: $(grep -c '^NAME' satellite_markers.hmm); rows in markers.tsv: $(($(wc -l < markers.tsv) - 1))"
[ "$(grep -c '^NAME' satellite_markers.hmm)" -eq "$(($(wc -l < markers.tsv) - 1))" ] || { echo "COUNT MISMATCH"; exit 1; }
cat >> /groups/banfield/projects/multienv/findel/db/README.md <<EOF
- satellite_markers/ ($(date +%F)): the satellite-marker HMM set of \`finddel annotate\` (finddel/satellite.py): Pfam 36 families by accession + the 18 non-Pfam SatelliteFinder profiles; built by scripts/build_satellite_markers.sh; markers.tsv = profile -> category.
EOF
echo done
