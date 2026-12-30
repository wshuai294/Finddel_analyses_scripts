import os
import pathlib
import pytest

SUBSETS = pathlib.Path("/groups/banfield/projects/multienv/findel/subsets")


@pytest.fixture(scope="session")
def slice_bam():
    ctg_file = SUBSETS / "test_contig.txt"
    if not ctg_file.exists():
        pytest.skip("test BAM slice not available")
    ctg = ctg_file.read_text().strip()
    bam = SUBSETS / f"asthma_1_{ctg}.bam"
    if not bam.exists():
        pytest.skip("test BAM slice not available")
    return str(bam), ctg
