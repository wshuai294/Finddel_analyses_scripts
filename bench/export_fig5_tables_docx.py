#!/usr/bin/env python
"""The table of the CPR / predicted host pairs and its supplementary table as ONE Word file, to paste into a Google Doc
(shuai 2026-12-10: "把正文表和附表导出成 word，方便我粘贴到 google doc").

Reads the two markdown tables and the two legends that bench/plot_fig5_lsr_host.py --no-table and the figure folder hold
(Table_cpr_host_pairs.md, Table_supp_cpr_host_pair_sequences.md, CAPTION_table.md, CAPTION_table_supp.md) and writes
Tables_cpr_host_pairs.docx beside them: legend and table of the text on a PORTRAIT page (the page of the manuscript: the table
must fit 6.5 inches when it is pasted), then legend and supplementary table on a landscape page. Arial; italics (*name*) and the
superscript mark (<sup>&ast;</sup>) of the markdown are kept as Word formatting. Every paragraph carries its own alignment (left,
numbers right) and single line spacing, so that the pasted table does not take the justified, widely spaced text of the
manuscript (shuai's first paste, 2026-12-10: words broken inside the cells). Column widths are measured: a column is at least as
wide as its longest word (Arial metrics of matplotlib), the rest of the page goes to the columns with the longest texts. The
Word copy of the supplementary table has twelve of its fourteen columns (no "sample", no "GTDB taxonomy": see DROP below).
The .docx is written as its XML parts (no Word library is installed on the cluster); needs matplotlib with Arial (env sv_bench).
usage: python bench/export_fig5_tables_docx.py [--dir bench/figures/paper_final_v2/fig5_lsr_host] [--out FILE.docx]
"""
import argparse
import functools
import os
import re
import sys
import zipfile
from xml.sax.saxutils import escape

from matplotlib.font_manager import FontProperties, get_font
from matplotlib.ft2font import LoadFlags

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper_fonts  # noqa: E402

paper_fonts.use_paper_font()                                 # registers Arial; without it matplotlib measures its wider fallback font
from matplotlib.font_manager import findfont  # noqa: E402

assert "arial" in os.path.basename(findfont(FontProperties(family="Arial"), fallback_to_default=False)).lower()

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument("--dir", default=f"{HERE}/figures/paper_final_v2/fig5_lsr_host")
ap.add_argument("--out", default="")
a = ap.parse_args()
OUT = a.out or f"{a.dir}/Tables_cpr_host_pairs.docx"
W_PORTRAIT = 12240 - 2 * 1440                                # US Letter portrait, 1 inch margins: 9,360 DXA (1440 = 1 inch)
W_LANDSCAPE = 15840 - 2 * 1080                               # US Letter landscape, 0.75 inch margins: 13,680
CELL_PAD = 60                                                # left and right cell margin written to the file
PAD_ROOM = 100                                               # room counted per side when a column is sized: Google Docs pads a cell by 0.069 inch (99 DXA)


def runs(text):
    """markdown inline text -> [(text, bold, italic, superscript)]: **bold**, *italic*, <sup>..</sup>, \\* and &ast; = a literal asterisk"""
    out = []
    for tok in re.split(r"(\*\*.+?\*\*|<sup>.*?</sup>|(?<!\\)\*[^*]+?(?<!\\)\*)", text):
        if not tok:
            continue
        b = i = sup = False
        if tok.startswith("**"):
            tok, b = tok[2:-2], True
        elif tok.startswith("<sup>"):
            tok, sup = tok[5:-6], True
        elif tok.startswith("*"):
            tok, i = tok[1:-1], True
        out.append((tok.replace("\\*", "*").replace("&ast;", "*"), b, i, sup))
    return out


def run_xml(text, size, bold=False, italic=False, sup=False):
    rpr = ('<w:rFonts w:ascii="Arial" w:hAnsi="Arial" w:cs="Arial"/>' + ("<w:b/>" if bold else "") + ("<w:i/>" if italic else "")
           + f'<w:sz w:val="{size}"/><w:szCs w:val="{size}"/>' + ('<w:vertAlign w:val="superscript"/>' if sup else ""))
    return f'<w:r><w:rPr>{rpr}</w:rPr><w:t xml:space="preserve">{escape(text)}</w:t></w:r>'


def para(text, size, bold_all=False, after=0, align=""):
    body = "".join(run_xml(t, size, b or bold_all, i, s) for t, b, i, s in runs(text))
    return f'<w:p><w:pPr><w:spacing w:before="0" w:after="{after}" w:line="240" w:lineRule="auto"/><w:jc w:val="{align or "left"}"/></w:pPr>{body}</w:p>'


@functools.lru_cache(maxsize=None)
def text_w(s, size, bold=False):
    """width in DXA of s in Arial at size half-points (FreeType advance widths, unhinted; TextPath was 100 times slower)"""
    if not s.strip():
        return 0
    f = get_font(findfont(FontProperties(family="Arial", weight="bold" if bold else "normal"), fallback_to_default=False))
    f.set_size(size / 2, 72)
    f.set_text(s, 0, flags=LoadFlags.NO_HINTING)
    return f.get_width_height()[0] / 64 * 20


def col_widths(rows, size, total):
    """Each column at least its longest word (+ padding of PAD_ROOM per side, 4 % slack); the rest of `total` goes to the columns in proportion to what their longest
    cell still lacks to stand on one line."""
    plain = lambda c: re.sub(r"<sup>.*?</sup>|\*|\\", "", c).replace("&ast;", "*")    # noqa: E731
    n = len(rows[0])
    need, full = [], []
    for j in range(n):
        need.append(max(max(text_w(w, size, bold=(i == 0)) for w in plain(r[j]).split() or [""]) for i, r in enumerate(rows)) * 1.04 + 2 * PAD_ROOM + 20)
        full.append(max(text_w(plain(r[j]), size, bold=(i == 0)) for i, r in enumerate(rows)) * 1.04 + 2 * PAD_ROOM + 20)
    assert sum(need) <= total, f"the longest words need {sum(need):.0f} DXA of {total} at {size / 2} pt"
    lack = [max(0.0, f - m) for f, m in zip(full, need)]
    spare = total - sum(need)
    w = [m + (spare * k / sum(lack) if sum(lack) else spare / n) for m, k in zip(need, lack)]
    if sum(lack) < spare:                                    # every column fits on one line: no column wider than its text, the table narrower than the page
        w = full
    w = [int(round(x)) for x in w]
    return w


def md_table(path):
    rows, note = [], ""
    for ln in open(path):
        ln = ln.rstrip("\n")
        if ln.startswith("|"):
            if set(ln) <= set("|- "):
                continue
            rows.append([c.strip() for c in ln.strip().strip("|").split("|")])
        elif ln.strip():
            note = ln.strip()
    assert len({len(r) for r in rows}) == 1, path
    return rows, note


def table_xml(rows, widths, size, right=()):
    assert len(widths) == len(rows[0]), (len(widths), len(rows[0]))
    TEXT_W = sum(widths)
    bd = "".join(f'<w:{k} w:val="single" w:sz="4" w:space="0" w:color="808080"/>' for k in ("top", "left", "bottom", "right", "insideH", "insideV"))
    x = (f'<w:tbl><w:tblPr><w:tblW w:w="{TEXT_W}" w:type="dxa"/><w:tblBorders>{bd}</w:tblBorders><w:tblLayout w:type="fixed"/>'
         f'<w:tblCellMar><w:top w:w="30" w:type="dxa"/><w:left w:w="{CELL_PAD}" w:type="dxa"/><w:bottom w:w="30" w:type="dxa"/><w:right w:w="{CELL_PAD}" w:type="dxa"/></w:tblCellMar>'
         '</w:tblPr><w:tblGrid>' + "".join(f'<w:gridCol w:w="{w}"/>' for w in widths) + "</w:tblGrid>")
    for n, r in enumerate(rows):
        x += "<w:tr>" + ('<w:trPr><w:cantSplit/><w:tblHeader/></w:trPr>' if n == 0 else '<w:trPr><w:cantSplit/></w:trPr>')
        for j, (c, w) in enumerate(zip(r, widths)):
            shade = '<w:shd w:val="clear" w:color="auto" w:fill="EDEDED"/>' if n == 0 else ""
            x += (f'<w:tc><w:tcPr><w:tcW w:w="{w}" w:type="dxa"/>{shade}</w:tcPr>'
                  + para(c, size, bold_all=(n == 0), align="right" if (j in right and n > 0) else "") + "</w:tc>")
        x += "</w:tr>"
    return x + "</w:tbl>"


main_rows, _ = md_table(f"{a.dir}/Table_cpr_host_pairs.md")
supp_rows, _ = md_table(f"{a.dir}/Table_supp_cpr_host_pair_sequences.md")
cap_main = open(f"{a.dir}/CAPTION_table.md").read().strip()
cap_supp = open(f"{a.dir}/CAPTION_table_supp.md").read().strip()
assert main_rows[0] == ["pair", "CPR contig", "CPR", "predicted host taxon", "identity (%)", "shared block (kb)", "Indel evidence"], main_rows[0]
assert len(supp_rows[0]) == 14, supp_rows[0]
# the 14 columns of the supplementary table need 16,558 DXA for their longest words at 6.5 pt, a landscape page has 13,680: the Word copy leaves out the two
# columns that the others imply (the sample is the first part of the sequence name; the GTDB lineage is long). The .tsv keeps all fourteen.
DROP = ("sample", "GTDB taxonomy")
kept = [j for j, h in enumerate(supp_rows[0]) if h not in DROP]
assert len(kept) == len(supp_rows[0]) - len(DROP)
supp_rows = [[r[j] for j in kept] for r in supp_rows]
S_MAIN, S_SUPP = 16, 12                                      # half-points: 8 pt and 6 pt, the largest sizes at which no word of a cell is broken
W_MAIN = col_widths(main_rows, S_MAIN, W_PORTRAIT)
W_SUPP = col_widths(supp_rows, S_SUPP, W_LANDSCAPE)
SECT_P = ('<w:sectPr><w:pgSz w:w="12240" w:h="15840"/><w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440" w:header="720" w:footer="720" w:gutter="0"/></w:sectPr>')
SECT_L = ('<w:sectPr><w:pgSz w:w="15840" w:h="12240" w:orient="landscape"/>'
          '<w:pgMar w:top="1080" w:right="1080" w:bottom="1080" w:left="1080" w:header="720" w:footer="720" w:gutter="0"/></w:sectPr>')
body = (para(cap_main, 20, after=120) + table_xml(main_rows, W_MAIN, S_MAIN, right=(4, 5))
        + f'<w:p><w:pPr>{SECT_P}</w:pPr></w:p>'              # end of the portrait section
        + para(cap_supp, 20, after=120) + table_xml(supp_rows, W_SUPP, S_SUPP, right=tuple(supp_rows[0].index(h) for h in ("length (bp)", "shared block start", "shared block end")))
        + '<w:p><w:pPr><w:spacing w:before="0" w:after="0"/></w:pPr></w:p>' + SECT_L)
NS = 'xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"'
PARTS = {
    "[Content_Types].xml": ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
                            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                            '<Default Extension="xml" ContentType="application/xml"/>'
                            '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>'
                            '<Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/></Types>'),
    "_rels/.rels": ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                    '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/></Relationships>'),
    "word/_rels/document.xml.rels": ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                                     '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/></Relationships>'),
    "word/styles.xml": (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:styles {NS}><w:docDefaults><w:rPrDefault><w:rPr>'
                        '<w:rFonts w:ascii="Arial" w:hAnsi="Arial" w:cs="Arial"/><w:sz w:val="20"/><w:szCs w:val="20"/><w:lang w:val="en-US"/></w:rPr></w:rPrDefault>'
                        '<w:pPrDefault><w:pPr><w:spacing w:after="0" w:line="240" w:lineRule="auto"/></w:pPr></w:pPrDefault></w:docDefaults>'
                        '<w:style w:type="paragraph" w:default="1" w:styleId="Normal"><w:name w:val="Normal"/><w:qFormat/></w:style></w:styles>'),
    "word/document.xml": f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:document {NS}><w:body>{body}</w:body></w:document>',
}
with zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED) as z:
    for name, xml in PARTS.items():
        z.writestr(name, xml)
print(f"{OUT}: table {len(main_rows) - 1} rows x {len(main_rows[0])} columns; supplementary table {len(supp_rows) - 1} rows x {len(supp_rows[0])} columns")
print(f"table of the text, {S_MAIN / 2} pt: {sum(W_MAIN)} of {W_PORTRAIT} DXA,", " ".join(f"{h} {w}" for h, w in zip(main_rows[0], W_MAIN)))
print(f"supplementary table, {S_SUPP / 2} pt: {sum(W_SUPP)} of {W_LANDSCAPE} DXA,", " ".join(f"{h.split()[0]} {w}" for h, w in zip(supp_rows[0], W_SUPP)))
