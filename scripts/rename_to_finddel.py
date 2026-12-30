#!/usr/bin/env python
"""Mechanical rename Findel -> Finddel (two d's), deterministic and idempotent.

Usage:  python scripts/rename_to_finddel.py --apply | --check
  --apply  git mv the package and three scripts, then rewrite tracked files (masking protected spans).
  --check  change nothing; count every remaining old-name occurrence per class, exit 1 on UNCLASSIFIED.
Depends only on file contents and `git ls-files`. Protected spans keep the OLD name on purpose (existing
the data root, data files, record ids); see RULES. The new name never matches the old-name regexes.
"""
import os
import re
import subprocess
import sys
from collections import Counter

SELF = "scripts/rename_to_finddel.py"
MOVES = [("findel", "finddel"),
         ("scripts/public_findel_chain.sh", "scripts/public_finddel_chain.sh"),
         ("scripts/run_batch_findel_slurm.sh", "scripts/run_batch_finddel_slurm.sh"),
         ("scripts/run_curated_findel_slurm.sh", "scripts/run_curated_finddel_slurm.sh")]
LITERALS = [(a.rsplit("/", 1)[-1][:-3], b.rsplit("/", 1)[-1][:-3]) for a, b in MOVES[1:]]
LITERALS.append(("Finddle", "Finddel"))  # the label some paper-figure captions used before the name was settled
CONTENT_EXT = {".py", ".sh", ".R", ".md", ".toml"}
EXCLUDED_FILES = {".gitignore", "docs/PROGRESS.md", "docs/PROGRESS_ARCHIVE.md", "docs/BENCH.md",
                  "docs/FP_CATALOG.md", "docs/geneious_example_report.md", "docs/rhz_manual_truth.md",
                  # the one module that knows the old name (readers of data written before the rename) and its test
                  "finddel/naming.py", "tests/test_naming.py"}
EXCLUDED_PREFIX = ("ladder/",)
OLD = re.compile(r"findel", re.I)

# (class, regex): protected spans valid in every scope (order = priority at equal start; leftmost start wins).
ALL_RULES = [
    # the data root keeps its name for good (shuai 2026-12-04; its parent directory is not shuai's to write)
    ("1 kept path (data root)", r"/groups/banfield/projects/multienv/findel"),
    # 2026-12-04 (later the same day): the repo directory, the conda env, ~/.config and the GitHub repo took the new
    # name (rules 2, 4 and 5 are gone: those paths are renamed like any other text). The folders the Claude harness
    # keys by the old working directory exist under the old name.
    ("2 kept path (harness session folders)", r"-home-shuaiw-Findel"),
    ("3 kept path (other home dirs, data root by relative path)", r"/home/shuaiw/methylation/findel|\$HOME/findel|/\.\./findel/"),
    ("6 kept path (findel_data)", r"findel_data/"),
    ("7 kept path (.claude/plans file)", r"\.claude/plans/[^\s)\]'\"`]*findel[^\s)\]'\"`]*"),
    ("8 existing id (FINDEL_<digit>)", r"FINDEL_(?=\d)"),
    ("15 retired BAM header key", r"findel_map_contigs"),  # the --map-contigs mode is gone; old BAMs carry the key
    ("19 the old name stated as such (docs)", r"old name Findel\b"),
    ("16 package name of a pre-rename snapshot (harness)", r"PKG=findel\b"),
    # only the fallback read (nested default, emptiness test) and its note; a plain use of the variable is renamed
    ("17 old env var name (harness fallback)", r"\$\{FINDEL_(?:REPO|ROOT):-\}|(?<=:-)\$\{FINDEL_(?:REPO|ROOT):-|FINDEL_(?:REPO|ROOT) \(the old name"),
]
ID_RULE = ("9 existing record id", r"findel_[A-Z]{2,5}_\d+")  # not under tests/
# only under bench/, scripts/, .claude/: scripts reading existing data
DATA_RULES = [
    ("10 data file name", r"\.findel\.|(?<![\w])findel\.vcf(?![\w])"),
    ("11 data identifier (bench/scripts)", r"findel_(?=\w)|(?<=\w)_findel"),
    ("12 tool key literal", r"'findel_'|\"findel_\"|'findel'|\"findel\"|'Findel'|\"Findel\"|(?<![\w])findel="
        r"|\bfindel(?= findel_strict)"),  # the caller directories of the existing HG002 truvari runs
    ("13 id parser fragment", r"findel_\[|findel_\(|\^findel|\(findel_\.|\|findel_"),
    # the harness (bench/run_ladder.sh, quick_check.sh, ladder_snapshot.sh) still honours the old variables of a caller window
    # (`${FINDDEL_REPO:-${FINDEL_REPO:-...}}` + one note line on stderr): ignoring them would silently test the wrong code
]
# only in bench/*hg002* files: the truvari folders of the HG002 runs are keyed by caller (<truvari>/findel/,
# vcf/findel.strict.vcf): data keys of existing folders
HG002_RULE = ("18 caller key of the HG002 truvari folders", r"\bfindel(?=\))|/findel\.(?=strict|relabel)")
# living docs: reference to an existing data file (a path with / and .findel.)
DOC_RULE = ("14 existing data file path (docs)", r"[^\s'\"`()<>]*/[^\s'\"`()<>]*\.findel\.[^\s'\"`()<>]*")


def git_files():
    out = subprocess.run(["git", "ls-files", "-z"], check=True, capture_output=True).stdout
    return [p for p in out.decode().split("\0") if p]


def excluded(path):
    return path in EXCLUDED_FILES or path.startswith(EXCLUDED_PREFIX) or os.path.splitext(path)[1] not in CONTENT_EXT


def rules_for(path):
    rules = []
    if path.startswith("docs/") or path in ("README.md", "CLAUDE.md") or (path.startswith(".claude/") and path.endswith(".md")):
        rules.append(DOC_RULE)  # before the others: the whole token starts earlier than any inner span
    rules += ALL_RULES
    if not path.startswith("tests/"):
        rules.append(ID_RULE)
    if path.startswith(("bench/", "scripts/", ".claude/")):
        rules += DATA_RULES
    if path.startswith("bench/") and "hg002" in path:
        rules.append(HG002_RULE)
    return rules


def compile_rules(rules):
    parts = [f"(?P<r{i}>{rx})" for i, (_, rx) in enumerate(rules)]
    return re.compile("|".join(parts + ["(?P<gen>(?i:findel))"])), [c for c, _ in rules]


def transform(path, text):
    """Return (new_text, Counter of protected classes, list of (line, snippet) unclassified)."""
    for a, b in LITERALS:
        text = text.replace(a, b)
    rx, names = compile_rules(rules_for(path))
    counts, bad = Counter(), []

    def sub(m):
        if m.lastgroup == "gen":
            s = m.group(0)
            new = {"findel": "finddel", "Findel": "Finddel", "FINDEL": "FINDDEL"}.get(s)
            if new is None:
                bad.append((text.count("\n", 0, m.start()) + 1, "mixed case " + s))
                return s
            counts["UNCLASSIFIED (would be renamed)"] += 1
            return new
        for i, c in enumerate(names):
            if m.group(f"r{i}") is not None:
                if OLD.search(m.group(0)):
                    counts[c] += 1
                return m.group(0)
        return m.group(0)

    return rx.sub(sub, text), counts, bad


def read(path):
    with open(path, encoding="utf-8", newline="") as f:
        return f.read()


def do_moves():
    """git mv every tracked file of each source (a leftover untracked target dir, e.g. __pycache__, is tolerated)."""
    for src, dst in MOVES:
        tracked = subprocess.run(["git", "ls-files", "-z", "--", src], check=True, capture_output=True).stdout.decode().split("\0")
        for f in (t for t in tracked if t):
            new = dst + f[len(src):]
            os.makedirs(os.path.dirname(new) or ".", exist_ok=True)
            subprocess.run(["git", "mv", f, new], check=True)
        if tracked != [""]:
            print("git mv", src, dst)
        if os.path.isdir(src):  # only untracked build leftovers remain: drop them so `import findel` cannot half-work
            for root, dirs, files in os.walk(src, topdown=False):
                if all(f.endswith(".pyc") for f in files) and os.path.basename(root) == "__pycache__":
                    for f in files:
                        os.remove(os.path.join(root, f))
                if not os.listdir(root):
                    os.rmdir(root)


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in ("--apply", "--check"):
        print(__doc__)
        return 0
    apply = sys.argv[1] == "--apply"
    if apply:
        do_moves()
    total, changed, fail = Counter(), 0, []
    for path in git_files():
        if path == SELF or not os.path.isfile(path):
            continue
        try:
            text = read(path)
        except (UnicodeDecodeError, OSError):
            continue
        if excluded(path):
            n = len(OLD.findall(text))
            if n:
                total["excluded file"] += n
            continue
        if not OLD.search(text) and not any(a in text for a, _ in LITERALS):
            continue
        new, counts, bad = transform(path, text)
        total.update({k: v for k, v in counts.items() if not k.startswith("UNCLASSIFIED")})
        if apply:
            if new != text:
                with open(path, "w", encoding="utf-8", newline="") as f:
                    f.write(new)
                changed += 1
        else:
            for ln, snip in bad:
                fail.append(f"{path}:{ln}: {snip}")
            if counts.get("UNCLASSIFIED (would be renamed)"):
                for ln, line in enumerate(text.split("\n"), 1):
                    # report lines where the generic rule would fire (not yet applied)
                    if transform(path, line)[1].get("UNCLASSIFIED (would be renamed)"):
                        fail.append(f"{path}:{ln}: {line.strip()[:120]}")
    if apply:
        print(f"files rewritten: {changed}")
        return 0
    print("remaining old-name occurrences by class:")
    for k in sorted(total):
        print(f"  {total[k]:7d}  {k}")
    print(f"  {len(fail):7d}  UNCLASSIFIED")
    for f in fail:
        print("   ", f)
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
