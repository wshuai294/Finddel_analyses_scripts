"""CPR element novelty: IMG/VR host taxonomy / quality of the top UViG of every element (tool_recognition.tsv imgvr_top_target_id50).
Needs pyarrow (env dna). usage: /home/shuaiw/miniconda3/envs/dna/bin/python novelty_imgvr_hosts.py <novelty dir>"""
import sys
import pandas as pd
import pyarrow.parquet as pq

ND = sys.argv[1]
T = pd.read_csv(f"{ND}/tool_recognition.tsv", sep="\t", low_memory=False)
u = set(T.imgvr_top_target_id50.dropna()) | set(T.imgvr_top_target.dropna())
m = pq.read_table("/shared/db/imgvr/v5_IMG_VR_2026-11-05/METAVR_main_table.parquet",
                  columns=["uvig", "host_taxonomy", "quality", "length", "n_virus_hallmarks", "ictv_taxonomy", "Ecosystem"]).to_pandas()
m = m[m.uvig.isin(u)].drop_duplicates("uvig")
m.to_csv(f"{ND}/work/imgvr_top_uvig_meta.tsv", sep="\t", index=False)
print(len(u), len(m))
