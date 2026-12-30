"""The text style of the paper figures (shuai 2026-12-09): ONE text size and ONE font family in every figure.

Every text is TEXT_PT (7 pt); the panel letters are LETTER_PT (9 pt, bold), the only exception. The family is Arial (Figure 2 was the
first figure in this style). matplotlib does not always index the system's Arial, so its files are added by hand; without them
use_paper_font() stops, it never falls back to another family.

usage in a plotting script (before any text is drawn):
    import paper_fonts as PF
    PF.use_paper_font()                      # Arial, font.size 7, TrueType fonts in PDF / PS
    ... ax.text(..., fontsize=PF.TEXT_PT) ... panel letters: fontsize=PF.LETTER_PT, fontweight="bold"
    PF.assert_text_sizes(fig)                # before savefig: every visible, non-empty text is 7 pt or 9 pt, and Arial
"""
import glob

import matplotlib
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import matplotlib.text

TEXT_PT = 7.0
LETTER_PT = 9.0
FAMILY = "Arial"
ARIAL_GLOB = "/usr/share/fonts/truetype/msttcorefonts/Arial*.ttf"


def use_paper_font():
    files = sorted(glob.glob(ARIAL_GLOB))
    assert files, f"Arial not found ({ARIAL_GLOB})"
    for f in files:
        fm.fontManager.addfont(f)
    plt.rcParams.update({"font.family": FAMILY, "font.size": TEXT_PT, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "axes.labelsize": TEXT_PT, "axes.titlesize": TEXT_PT, "xtick.labelsize": TEXT_PT, "ytick.labelsize": TEXT_PT,
                         "legend.fontsize": TEXT_PT, "legend.title_fontsize": TEXT_PT, "figure.titlesize": TEXT_PT,
                         "mathtext.fontset": "custom", "mathtext.rm": FAMILY, "mathtext.it": f"{FAMILY}:italic", "mathtext.bf": f"{FAMILY}:bold"})


def text_sizes(fig):
    """{size: number of texts} over every visible, non-empty Text of the figure (drawn first: tick labels exist only after a draw)"""
    fig.canvas.draw()
    out = {}
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_visible() and t.get_text().strip():
            out[round(float(t.get_fontsize()), 2)] = out.get(round(float(t.get_fontsize()), 2), 0) + 1
    return out


def assert_text_sizes(fig, allowed=(TEXT_PT, LETTER_PT)):
    sizes = text_sizes(fig)
    bad = {s: n for s, n in sizes.items() if s not in allowed}
    if bad:
        ex = [(t.get_text()[:30], t.get_fontsize()) for t in fig.findobj(matplotlib.text.Text)
              if t.get_visible() and t.get_text().strip() and round(float(t.get_fontsize()), 2) in bad][:8]
        raise AssertionError(f"text sizes other than {allowed}: {bad}; examples {ex}")
    fams = {t.get_fontfamily()[0] for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text().strip()}
    assert fams <= {FAMILY}, f"font families other than {FAMILY}: {fams}"
    return sizes
