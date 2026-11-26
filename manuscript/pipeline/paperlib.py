#!/usr/bin/env python3
"""paperlib.py -- the study design shared by the summary, figure and table scripts (standard library only).

Loaded by file path (the scripts run with python3 -I, which does not put this directory on sys.path):

    spec = importlib.util.spec_from_file_location("paperlib", os.path.join(HERE, "paperlib.py"))

Genomes: the list GENOMES of config.sh (the single list; giant sequoia was dropped on 2026-11-14 pending
the author's decision: adding it back to that line is enough). hg38 (GRCh38) is the genome of the main
text; the others go to the Supplement.
Methods: MAIN_METHODS in the main text, SUPP_METHODS in the Supplement; IGNORED_METHODS are old run
directories (brewery_auto: the same command as brewery since 8fee691; brewery_fast and brewery_floor002:
old settings) that every script skips.
Provenance: a BreWeRY run names its binary in cmd.log: build-paper/brewery is the paper's binary
(8fee691, damage model estimated from the reads by default), build/brewery the old one (609d0c4, fixed
model by default). Runs made with the old binary are listed by warn_old_binary().
"""
import os
import re
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = "/home/gabriel/projects/BreWeRY/data/paper"
CONFIG = os.path.join(HERE, "config.sh")

MAIN_GENOME = "hg38"
GENOME_LABEL = {
    "hg38": "Human GRCh38 (3.1 Gb)",
    "human": "Human T2T-CHM13 (3.1 Gb)",
    "yeast": "Yeast (12 Mb)",
    "sequoia": "Giant sequoia (8.1 Gb)",
}
# short names for file names and running text
GENOME_SHORT = {"hg38": "GRCh38", "human": "T2T-CHM13", "yeast": "yeast", "sequoia": "giant sequoia"}
GENOME_FILE = {"hg38": "hg38", "human": "chm13", "yeast": "yeast", "sequoia": "sequoia"}

MAIN_METHODS = ["brewery", "bwa_adna", "bwa_default", "bowtie2", "strobealign_hry_as60"]
SUPP_METHODS = ["brewery_fixed", "brewery_adna", "brewery_sensitive", "brewery_const", "brewery_autoconst",
                "bowtie2_local", "bowtie2_vsl", "strobealign_hry"]
METHODS = MAIN_METHODS + SUPP_METHODS
IGNORED_METHODS = {"brewery_auto", "brewery_fast", "brewery_floor002"}

# The paper binary: build-paper/brewery = packed-sa 08a1e0b since 2026-11-16 (8fee691 before; build-paper/README.txt).
# 25_tenM.sh writes the first 16 hex digits of the binary's sha256 to binary.sha in every BreWeRY run; a run
# whose binary.sha differs from PAPER_BINARY_SHA was made with an older build-paper binary.
PAPER_BINARY = "16a9bed"
PAPER_BINARY_SHA = "7e25f6b6401de67a"
BINARIES = (("build-paper/brewery", PAPER_BINARY), ("build/brewery", "609d0c4"))


def genomes(config=CONFIG):
    """GENOMES of config.sh, in its order (hg38 first)."""
    with open(config) as fh:
        for line in fh:
            m = re.match(r'\s*GENOMES="([^"]*)"', line)
            if m:
                return m.group(1).split()
    raise SystemExit("paperlib: no GENOMES line in %s" % config)


GENOMES = genomes()
SUPP_GENOMES = [g for g in GENOMES if g != MAIN_GENOME]


def keep(genome, method=None):
    """Whether a run belongs to the study: a genome of GENOMES and a method that is not ignored."""
    return genome in GENOMES and (method is None or method not in IGNORED_METHODS)


def is_brewery(method):
    return method.startswith("brewery")


def brewery_binary(run_dir):
    """The BreWeRY binary of a run: from binary.sha when present (PAPER_BINARY or 'old build-paper'), else from
    its cmd.log ('08a1e0b' for build-paper, '609d0c4', another path), or '' (not BreWeRY)."""
    p = os.path.join(run_dir, "cmd.log")
    if not os.path.exists(p):
        return ""
    sha = os.path.join(run_dir, "binary.sha")
    if os.path.exists(sha):
        return PAPER_BINARY if open(sha).read().strip() == PAPER_BINARY_SHA else "old build-paper"
    for line in open(p):
        for tok in line.split():
            if tok.endswith("/brewery"):
                for suffix, commit in BINARIES:
                    if tok.endswith("/" + suffix):
                        return commit
                return tok
    return ""


# The estimate BreWeRY writes to its log (src/align/damage_auto.cpp, DamageEstimate::summary):
#   --damage auto: --damage E --damage-decay D --damage-floor F (converged after ...)[; estimated by default (...)]
#   --damage auto: fallback model --damage E [--damage-decay D --damage-floor F] (too few informative reads ...)
#   --damage auto-const: rate R (converged after ...)          --damage auto-const: fallback rate R (...)
# The start line ("--damage auto: positional damage model ...") and the iteration lines do not match.
EST_RE = re.compile(r"--damage (auto|auto-const): (fallback (?:model|rate) )?(?:rate |--damage )([0-9.]+)"
                    r"(?: --damage-decay ([0-9.]+) --damage-floor ([0-9.]+))? \(([a-z ]+)")
DEFAULT_NOTE = "estimated by default"


def parse_estimate(map_log):
    """The damage model estimated in a BreWeRY log, or None. Returns a dict with model ('positional' or
    'constant'), damage (rate at the molecule end; the rate itself for a constant model), decay, floor
    (for a constant model: decay 0 and floor = the rate, i.e. the same rate at every position), status
    ('converged', 'not converged' or 'fallback') and by_default (the estimate of a run without --damage)."""
    if not os.path.exists(map_log):
        return None
    est = None
    for line in open(map_log, errors="replace"):
        m = EST_RE.search(line)
        if not m:
            continue
        kind, fb, e, d, f, st = m.groups()
        e = float(e)
        if d is None:  # constant model (auto-const, or a positional estimate with decay 0)
            d, f, model = 0.0, e, "constant"
        else:
            d, f, model = float(d), float(f), "positional"
        status = "fallback" if fb else ("not converged" if st.startswith("not converged") else "converged")
        est = {"model": model, "damage": e, "decay": d, "floor": f, "status": status,
               "by_default": DEFAULT_NOTE in line, "option": "--damage " + kind}
    return est


def model_rate(damage, decay, floor, dist):
    """The positional rate at distance dist from the end (DamageParams::rate)."""
    if decay <= 0:
        return damage
    return floor + (damage - floor) * (1.0 - decay) ** dist


def old_binary_runs(rows):
    """Rows (dicts with genome, dataset, method, brewery_binary) of BreWeRY runs not made with the paper's binary."""
    return [r for r in rows if is_brewery(r["method"]) and r.get("brewery_binary", "") != PAPER_BINARY]


def warn_old_binary(rows, script):
    """Prints to stderr a WARNING listing the BreWeRY runs made with another binary than the paper's."""
    old = old_binary_runs(rows)
    if not old:
        return
    by = defaultdict(list)
    for r in old:
        by[(r["genome"], r["method"], r.get("brewery_binary", "") or "unknown")].append(r["dataset"])
    w = sys.stderr.write
    w("WARNING (%s): %d BreWeRY run(s) were made with an older binary than the paper's (build-paper/brewery, %s);\n"
      "  they are replaced by round 3 (24_round3.sh): rerun 06_summarize.py and this script afterwards.\n"
      % (script, len(old), PAPER_BINARY))
    for (g, m, b), dss in sorted(by.items(), key=lambda kv: (GENOMES.index(kv[0][0]) if kv[0][0] in GENOMES else 99,
                                                            kv[0][1])):
        short = [d[len(g) + 1:] if d.startswith(g + "_") else d for d in sorted(dss)]
        w("  %-7s %-18s binary %-8s %d run(s): %s\n" % (g, m, b, len(dss), " ".join(short)))
