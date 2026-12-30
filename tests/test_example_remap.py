"""Regression test on the real example (RHZ metagenome contig, 1,241 HiFi reads re-mapped with minimap2 map-hifi).
The known event is a 10,009 bp deletion at 173234-183242 (1-based closed) carried by reads 130619292 and 241959053."""
import pathlib
import pytest
from finddel.signals import iter_signals, CIGAR_DEL
from finddel.candidates import load_signals, big_events, contig_lengths_from_bam
import pandas as pd

BAM = pathlib.Path("/groups/banfield/projects/multienv/findel/results/geneious_example/remap.bam")


@pytest.mark.skipif(not BAM.exists(), reason="example BAM not available")
def test_known_10kb_deletion_found():
    sig = [s for s in iter_signals(str(BAM)) if s.kind == CIGAR_DEL and s.size >= 10000]
    assert {s.read_id.split("/")[1] for s in sig} == {"130619292", "241959053"}
    assert all(s.pos == 173234 and s.end == 183242 and s.size == 10009 for s in sig)
    df = pd.DataFrame([s.to_row() for s in iter_signals(str(BAM))]).drop(columns=["clip_seq"])
    ev = big_events(df, contig_lengths_from_bam(str(BAM)), min_size=10000, min_support=2, ref_fasta=str(BAM.parent / "ref.fa"))
    # big-events describes each molecule's haplotype (molecules.py, haplotype-first series): a row's type is the event
    # (DEL), no longer the signal kind that found it (BIG_CIGAR_DEL)
    dels = ev[ev["type"] == "DEL"]
    assert len(dels) == 1 and int(dels.iloc[0].start) == 173234 and int(dels.iloc[0].end) == 183242
    assert int(dels.iloc[0]["size"]) == 10009 and int(dels.iloc[0].support) == 2
    assert dels.iloc[0].id_min >= 0.998  # both carriers align at >= 99.9% identity outside the deletion
