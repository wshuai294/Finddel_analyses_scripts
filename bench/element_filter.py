"""The ">= N genes" rule of the paper's indel elements (shuai, 2026-12-28: the study only looks at indels with >= 3 genes).

The rule (shuai 2026-12-28, "统一用 3500"): a non-redundant element is kept when its representative (element_rep == 1 of
bench/indel_landscape_data.py: PASS first, then the longest record of the sequence cluster) has n_genes_in >= N. Of a kept
element, the events with n_genes_in >= N are kept; the representative is among them and stays the representative. N = 0
is no filter. With N = 3 the survey holds 3,500 elements with a recombinase (CPR 372, DPANN 29, other archaea 244, other
bacteria 2,855), the number of the text, of Figure 2 c (the gene bins of the representatives) and of the lineage shares.

Not the rule "an element with any event of >= N genes": 115 elements (7 with a recombinase, all of other bacteria; 108
with a transposase only) have such an event while their representative has fewer genes. They are out (3,507 would be
the count with them).

Figure 2 d (bench/plot_indel_landscape.py --min-genes 3) and the Figure 3 chain (bench/fig3_cpr_data.py,
bench/fig3_lsr_tree.py) read the rule from here.

The chosen record of an element (the user's rule of 2026-12-28): the event with element_rep == 1. Once it is chosen, every
analysis of the element works on that record; no script picks its own. records.tsv of bench/release_ie_classify.py has a
column is_representative: that is the seed of the sequence cluster, NOT the element's record. A script takes the record
from the events table (kept_events), or from a table derived from it (fig3_elements.csv: element, record_uid, side of the
chosen records), and reads its rows of records.tsv with record_rows.

`ev` is a pandas table of the counted survey events (panel_b_events.csv of bench/indel_landscape_data.py, set ==
survey), with the columns set, element, n_genes_in, element_rep.
"""
import numpy as np

MIN_GENES = 3                                               # the paper's N

def _kept_keys(ev, n):
    rep = ev[ev.element_rep == 1]
    assert not rep.duplicated(["set", "element"]).any() and len(rep) == len(ev.drop_duplicates(["set", "element"])), \
        "every element needs exactly one representative"
    rep = rep[rep.n_genes_in >= n] if n > 0 else rep
    return set(zip(rep["set"], rep.element))


def kept_elements(ev, n):
    """Ids of the elements whose representative has n_genes_in >= n."""
    return {e for _, e in _kept_keys(ev, n)}


def kept_events(events_csv, n=MIN_GENES):
    """The kept survey events of panel_b_events.csv; element_rep == 1 marks the chosen record of each element."""
    import pandas as pd
    ev = pd.read_csv(events_csv, low_memory=False, dtype={"sample": str})
    return representatives(ev[ev.set == "survey"], n)


def record_rows(records, picked):
    """The rows of records.tsv (dicts, in table order) of the record sides in `picked` (mappings with record_uid, side,
    element, element_rep: rows of kept_events or of fig3_elements.csv), each with `element` and `element_rep` (int)."""
    want = {(p["record_uid"], p["side"]): (p["element"], int(p["element_rep"])) for p in picked}
    out = []
    for r in records:
        k = (r["record_uid"], r["side"])
        if k in want:
            element, rep = want[k]
            assert r["cluster"] == element, (k, r["cluster"], element)
            out.append(dict(r, element=element, element_rep=rep))
    assert len(out) == len(want), f"{len(want) - len(out)} record sides are not in records.tsv"
    return out


def representatives(ev, n):
    """The events with n_genes_in >= n of the kept elements (element_rep is the input's: 1 = the representative)."""
    if n <= 0:
        return ev.copy()
    keys = _kept_keys(ev, n)
    of_kept = np.array([k in keys for k in zip(ev["set"], ev.element)], dtype=bool)
    out = ev[(ev.n_genes_in >= n).to_numpy() & of_kept].copy()
    assert out.element_rep.sum() == len(keys) == len(out.drop_duplicates(["set", "element"])), \
        "a kept element without its representative"
    return out
