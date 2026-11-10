#!/usr/bin/env python3
# ======================================================================================================
# primer3_pair_check.py
#
# Written for the aPCR suite, Laboratory of Nanobiology, IISc Bangalore, INDIA
# Created 26-10-2026 07:09 UTC
# Last updated 26-10-2026 07:09 UTC
# ======================================================================================================
#
# WHAT THIS SCRIPT DOES
#
# It takes a primer PAIR you already have and asks Primer3 whether that pair would have survived
# Primer3's own acceptance framework. It does not design primers. Primer3 exposes this through
# PRIMER_TASK = check_primers, which runs every per-oligo and per-pair filter against supplied
# sequences instead of searching a template for new ones, and reports which filters they failed.
#
# Three layers of output, in increasing detail:
#
#   1. VERDICT. Primer3's own answer, parsed out of PRIMER_LEFT_EXPLAIN, PRIMER_RIGHT_EXPLAIN and
#      PRIMER_PAIR_EXPLAIN. Those strings carry a count per rejection reason and an "ok N" tally, and
#      they are the authoritative pass or fail. The per-oligo PROBLEMS field is printed when present
#      but is NOT relied on, because Primer3 leaves it empty for several rejection classes (a primer
#      below PRIMER_MIN_SIZE, for instance, fails with no PROBLEMS string at all).
#
#   2. CRITERION TABLE. Every quantity Primer3 reports for the pair, set beside the threshold that
#      was in force, with an arrow marking the ones that crossed it. This is the part the explain
#      strings do not give you: they name the reason, not the number.
#
#   3. REFERENCE-STATE BLOCK, optional, with --reference-state. The same thermodynamic quantities
#      recomputed at 37 C in 1 M Na+ with no divalent cation and no dNTP, which is the reference
#      state the published figures are quoted at and the one LocalPrimerSearchEngine.m uses for its
#      stage 6 window. Values are printed in BOTH sign conventions so they can be read straight
#      against the MATLAB logs. See the note on sign and scale below.
#
# SIGN AND SCALE, WHICH IS WHERE THE TWO FRAMEWORKS DISAGREE ON PAPER AND AGREE IN FACT
#
# Primer3 reports 3'-end stability as a POSITIVE magnitude of duplex DISRUPTION over the last five
# 3' bases, and it INCLUDES the helix initiation terms. LocalPrimerSearchEngine.m reports a
# formation free energy, so its sign is negative, and before revision G9 it suppressed initiation.
# The two therefore differed by about 1.94 kcal/mol on a GC-terminated pentamer and 2.06 on an AT
# one, which is the whole of the discrepancy. With initiation restored the agreement is exact to
# within rounding: measured on this project's own primers at 1 M Na+,
#
#       last 5      engine dG3end      Primer3 end stability
#       GTAAA           -2.079                  2.048
#       GTTGC           -4.222                  4.191
#       TTGCG           -4.874                  4.843
#       CGCTC           -5.061                  5.030
#
# a constant 0.031 kcal/mol apart. Use --reference-state to reproduce that comparison for any
# primer. If a future run disagrees by about 2 kcal/mol instead, the initiation convention has
# drifted again on one side or the other.
#
# WHAT PRIMER3 CANNOT CHECK HERE
#
#   - Without --template there is no position, no product size and no template mispriming screen.
#     Primer3 invents a 200 nt placeholder product in that case and PRODUCT_SIZE is meaningless;
#     the script suppresses it rather than printing a number that means nothing.
#   - Primer3's hairpin and dimer limits are TEMPERATURES (PRIMER_MAX_HAIRPIN_TH and the _TH family,
#     in degrees C), not free energies. They are not the same currency as the engine's dGhpmin and
#     dGEndMin, and a value that passes one can fail the other. The reference-state block prints the
#     free energies alongside so the two can at least be compared deliberately.
#   - Primer3 has no LATE-PCR concept. The limiting-to-excess melting temperature offset is checked
#     separately at the end and is clearly labelled as NOT a Primer3 criterion. The criterion used
#     is TmL - TmX >= 5 C, from Pierce et al. 2005 PNAS 102:8609.
#   - Mispriming against a whole plasmid is out of scope. Primer3's own route for that is a mispriming
#     library, which is a different and much weaker instrument than a full register scan.
#
# DEPENDENCIES
#
#   pip install primer3-py biopython
#
# primer3-py bundles libprimer3 and compiles it at install time, so a separate Primer3 installation
# is NOT required and the primer3_core binary is never invoked. Tested against primer3-py 2.4.0 and
# biopython 1.88 on Python 3.11. Biopython is used only for FASTA reading and reverse complements;
# every thermodynamic number comes from Primer3.
#
# USAGE
#
#   python3 primer3_pair_check.py -f GACGCTTACTGGAACGGTAAA -r GTGAGCTAACTCACATTAATTGCGTTGC
#   python3 primer3_pair_check.py -f FWD -r REV --profile late-pcr --reference-state
#   python3 primer3_pair_check.py -f FWD -r REV --excess-conc 150 --limiting-conc 5
#   python3 primer3_pair_check.py -f FWD -r REV --template m13mp18.fasta --circular
#   python3 primer3_pair_check.py -f FWD -r REV --set PRIMER_MAX_TM=68 --set PRIMER_GC_CLAMP=1
#   python3 primer3_pair_check.py --batch pairs.csv --json out.json
#
# The batch file is CSV with a header and at least the columns forward,reverse; an optional name
# column is used as the label.
#
# EXIT STATUS
#
#   0  the pair passed every criterion in force
#   1  the pair failed at least one
#   2  the script could not run (bad input, missing dependency, unreadable file)
#
# PROFILES
#
# Every parameter is set EXPLICITLY in each profile rather than left to a library default, because
# Primer3's defaults have moved between versions. PRIMER_MAX_END_STABILITY in particular was 9.0 in
# older releases and is effectively off at 100.0 in newer ones, and a script that does not pin it
# will silently change behaviour on upgrade.
#
#   primer3-default   Primer3's own published recommendations, salt at 50 mM monovalent.
#   late-pcr          this project's reaction: 40 mM Na+, 2.5 mM Mg2+, 1.2 mM dNTP, excess primer at
#                     150 nM, melting window [57, 66] C, sizes 18 to 30 nt.
#   strict            late-pcr with the structural limits tightened and a GC clamp demanded.
#
# REFERENCES
#
#   Untergasser A et al. Primer3 - new capabilities and interfaces. Nucleic Acids Res 2012;40:e115.
#       doi:10.1093/nar/gks596
#   Koressaar T, Remm M. Enhancements and modifications of primer design program Primer3.
#       Bioinformatics 2007;23:1289-91.  doi:10.1093/bioinformatics/btm091
#   SantaLucia J Jr. A unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor
#       thermodynamics. Proc Natl Acad Sci USA 1998;95:1460-5.  doi:10.1073/pnas.95.4.1460
#   Pierce KE, Sanchez JA, Rice JE, Wangh LJ. Linear-After-The-Exponential (LATE)-PCR: primer design
#       criteria. Proc Natl Acad Sci USA 2005;102:8609-14.  doi:10.1073/pnas.0501946102
#   Primer3 parameter reference: https://primer3.org/manual.html
#
# ======================================================================================================

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from dataclasses import dataclass, field
from typing import Any

try:
    import primer3
except ImportError:
    sys.exit("primer3-py is not installed.  pip install primer3-py")

try:
    from Bio import SeqIO
    from Bio.Seq import Seq
    HAVE_BIO = True
except ImportError:
    HAVE_BIO = False


# ------------------------------------------------------------------------------------------------
# Profiles.  Nothing is left to a library default; see the note in the header.
# ------------------------------------------------------------------------------------------------

_COMMON = {
    "PRIMER_TASK": "check_primers",
    "PRIMER_EXPLAIN_FLAG": 1,
    "PRIMER_PICK_LEFT_PRIMER": 1,
    "PRIMER_PICK_RIGHT_PRIMER": 1,
    "PRIMER_PICK_INTERNAL_OLIGO": 0,
    # Thermodynamic alignment, SantaLucia 1998 tables, is the modern route and the one whose
    # numbers are comparable with the MATLAB suite.  The legacy route scores an integer
    # complementarity instead and its limits mean something different.
    "PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT": 1,
    "PRIMER_THERMODYNAMIC_TEMPLATE_ALIGNMENT": 0,
    "PRIMER_TM_FORMULA": 1,            # SantaLucia 1998
    "PRIMER_SALT_CORRECTIONS": 1,      # SantaLucia 1998
}

PROFILES: dict[str, dict[str, Any]] = {
    "primer3-default": {
        **_COMMON,
        "PRIMER_MIN_SIZE": 18, "PRIMER_OPT_SIZE": 20, "PRIMER_MAX_SIZE": 27,
        "PRIMER_MIN_TM": 57.0, "PRIMER_OPT_TM": 60.0, "PRIMER_MAX_TM": 63.0,
        "PRIMER_PAIR_MAX_DIFF_TM": 100.0,
        "PRIMER_MIN_GC": 20.0, "PRIMER_OPT_GC_PERCENT": 50.0, "PRIMER_MAX_GC": 80.0,
        "PRIMER_SALT_MONOVALENT": 50.0, "PRIMER_SALT_DIVALENT": 1.5,
        "PRIMER_DNTP_CONC": 0.6, "PRIMER_DNA_CONC": 50.0,
        "PRIMER_MAX_POLY_X": 5,
        "PRIMER_GC_CLAMP": 0,
        "PRIMER_MAX_END_GC": 5,
        "PRIMER_MAX_NS_ACCEPTED": 0,
        "PRIMER_MAX_SELF_ANY_TH": 45.0, "PRIMER_MAX_SELF_END_TH": 35.0,
        "PRIMER_MAX_HAIRPIN_TH": 47.0,
        "PRIMER_PAIR_MAX_COMPL_ANY_TH": 45.0, "PRIMER_PAIR_MAX_COMPL_END_TH": 35.0,
        "PRIMER_MAX_END_STABILITY": 9.0,
    },
    "late-pcr": {
        **_COMMON,
        "PRIMER_MIN_SIZE": 18, "PRIMER_OPT_SIZE": 21, "PRIMER_MAX_SIZE": 30,
        "PRIMER_MIN_TM": 57.0, "PRIMER_OPT_TM": 61.5, "PRIMER_MAX_TM": 66.0,
        "PRIMER_PAIR_MAX_DIFF_TM": 100.0,   # the LATE-PCR offset WANTS a difference; see below
        "PRIMER_MIN_GC": 30.0, "PRIMER_OPT_GC_PERCENT": 45.0, "PRIMER_MAX_GC": 70.0,
        "PRIMER_SALT_MONOVALENT": 40.0, "PRIMER_SALT_DIVALENT": 2.5,
        "PRIMER_DNTP_CONC": 1.2, "PRIMER_DNA_CONC": 150.0,
        "PRIMER_MAX_POLY_X": 4,
        "PRIMER_GC_CLAMP": 0,
        "PRIMER_MAX_END_GC": 3,
        "PRIMER_MAX_NS_ACCEPTED": 0,
        "PRIMER_MAX_SELF_ANY_TH": 45.0, "PRIMER_MAX_SELF_END_TH": 35.0,
        "PRIMER_MAX_HAIRPIN_TH": 47.0,
        "PRIMER_PAIR_MAX_COMPL_ANY_TH": 45.0, "PRIMER_PAIR_MAX_COMPL_END_TH": 35.0,
        "PRIMER_MAX_END_STABILITY": 9.0,
    },
}
PROFILES["strict"] = {
    **PROFILES["late-pcr"],
    "PRIMER_MAX_POLY_X": 3,
    "PRIMER_GC_CLAMP": 1,
    "PRIMER_MAX_END_GC": 2,
    "PRIMER_MAX_SELF_ANY_TH": 35.0, "PRIMER_MAX_SELF_END_TH": 25.0,
    "PRIMER_MAX_HAIRPIN_TH": 40.0,
    "PRIMER_PAIR_MAX_COMPL_ANY_TH": 35.0, "PRIMER_PAIR_MAX_COMPL_END_TH": 25.0,
    "PRIMER_MAX_END_STABILITY": 7.0,
}

# Reference state for the cross-check block.  1 M Na+ drives the salt corrections to zero, which is
# where the published nearest-neighbour figures live.
REF_MV, REF_DV, REF_DNTP, REF_DNA, REF_T = 1000.0, 0.0, 0.0, 50.0, 37.0

# LATE-PCR offset, Pierce et al. 2005.  NOT a Primer3 criterion.
#
# Primer3 has no concept of unequal primer concentrations: PRIMER_DNA_CONC is one number applied to
# both oligos, so the Tm it reports for the limiting primer is its Tm at the EXCESS concentration
# and the offset implied by the criterion table is not the LATE-PCR offset. The offset below is
# therefore recomputed with each primer at its own starting concentration, which is what the rule is
# defined on. On this project's rank-1 pair the two readings are +5.01 C and +1.59 C, so the
# distinction is not academic.
LATE_OFFSET_MIN = 5.0
DEFAULT_EXCESS_NM = 150.0
DEFAULT_LIMITING_NM = 5.0


# ------------------------------------------------------------------------------------------------
# Small helpers
# ------------------------------------------------------------------------------------------------

def revcomp(seq: str) -> str:
    if HAVE_BIO:
        return str(Seq(seq).reverse_complement())
    return seq.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]


def gc_percent(seq: str) -> float:
    s = seq.upper()
    return 100.0 * sum(c in "GC" for c in s) / len(s) if s else float("nan")


def parse_explain(text: str | None) -> tuple[int, list[str]]:
    """Primer3 explain strings read 'considered 1, high hairpin stability 1, ok 0'.

    Returns (ok_count, [reasons with a non-zero count]).  This is the authoritative verdict; the
    per-oligo PROBLEMS field is absent for several rejection classes and must not be used alone.
    """
    if not text:
        return (0, ["no explain string returned"])
    ok, reasons = 0, []
    for field_ in (f.strip() for f in text.split(",")):
        m = re.match(r"^(.*?)\s+(\d+)$", field_)
        if not m:
            continue
        label, count = m.group(1).strip(), int(m.group(2))
        if label == "ok":
            ok = count
        elif label == "considered":
            continue
        elif count > 0:
            reasons.append(f"{label} ({count})")
    return (ok, reasons)


def as_text(value: Any) -> str:
    return value.decode(errors="replace").strip() if isinstance(value, bytes) else str(value)


@dataclass
class Criterion:
    name: str
    value: float | int | None
    lo: float | None = None
    hi: float | None = None
    note: str = ""

    @property
    def ok(self) -> bool | None:
        if self.value is None:
            return None
        if self.lo is not None and self.value < self.lo:
            return False
        if self.hi is not None and self.value > self.hi:
            return False
        return True

    def limit_text(self) -> str:
        if self.lo is not None and self.hi is not None:
            return f"[{self.lo:g}, {self.hi:g}]"
        if self.hi is not None:
            return f"<= {self.hi:g}"
        if self.lo is not None:
            return f">= {self.lo:g}"
        return "-"


@dataclass
class PairResult:
    name: str
    forward: str
    reverse: str
    profile: str
    passed: bool = False
    left_reasons: list[str] = field(default_factory=list)
    right_reasons: list[str] = field(default_factory=list)
    pair_reasons: list[str] = field(default_factory=list)
    criteria: list[Criterion] = field(default_factory=list)
    reference: dict[str, Any] = field(default_factory=dict)
    amplicon: dict[str, Any] = field(default_factory=dict)
    late: dict[str, Any] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    raw: dict[str, Any] = field(default_factory=dict)


# ------------------------------------------------------------------------------------------------
# The check itself
# ------------------------------------------------------------------------------------------------

def check_pair(forward: str, reverse: str, global_args: dict[str, Any],
               name: str = "pair", template: str | None = None,
               circular: bool = False, want_reference: bool = False,
               keep_raw: bool = False,
               excess_nm: float = DEFAULT_EXCESS_NM,
               limiting_nm: float = DEFAULT_LIMITING_NM) -> PairResult:
    """Run Primer3's check_primers task on one pair and assemble a verdict."""
    fwd, rev = forward.strip().upper(), reverse.strip().upper()
    res = PairResult(name=name, forward=fwd, reverse=rev,
                     profile=str(global_args.get("_PROFILE_NAME", "custom")))

    seq_args: dict[str, Any] = {
        "SEQUENCE_ID": name,
        "SEQUENCE_PRIMER": fwd,
        "SEQUENCE_PRIMER_REVCOMP": rev,
    }
    rotation = 0
    if template:
        tmpl = template.strip().upper()
        if circular:
            # Primer3 has no circular template and refuses outright when a supplied primer
            # straddles the origin ("Specified left primer not in sequence"). Rotating the sequence
            # so the forward site starts at position 1 makes every site contiguous without changing
            # the molecule; the rotation offset is reported so coordinates can be folded back.
            idx = (tmpl + tmpl).find(fwd)
            if 0 <= idx < len(tmpl):
                rotation = idx
                tmpl = tmpl[idx:] + tmpl[:idx]
        seq_args["SEQUENCE_TEMPLATE"] = tmpl

    p3args = {k: v for k, v in global_args.items() if not k.startswith("_")}
    try:
        out = primer3.design_primers(seq_args, p3args)
    except OSError as exc:
        # Primer3 raises OSError for input it will not accept at all, which is a different class of
        # failure from a primer that was considered and rejected.
        res.warnings.append(f"Primer3 refused the input: {exc}")
        res.pair_reasons = [f"Primer3 refused the input: {exc}"]
        res.passed = False
        return res
    if keep_raw:
        res.raw = {k: as_text(v) if isinstance(v, bytes) else v for k, v in out.items()}

    for key in ("PRIMER_ERROR", "PRIMER_WARNING", "SEQUENCE_PRIMER_PROBLEM"):
        if out.get(key):
            res.warnings.append(f"{key}: {as_text(out[key])}")

    left_ok, res.left_reasons = parse_explain(out.get("PRIMER_LEFT_EXPLAIN"))
    right_ok, res.right_reasons = parse_explain(out.get("PRIMER_RIGHT_EXPLAIN"))
    pair_ok, res.pair_reasons = parse_explain(out.get("PRIMER_PAIR_EXPLAIN"))
    res.passed = bool(left_ok and right_ok and pair_ok)

    for side, tag in (("LEFT", "forward"), ("RIGHT", "reverse")):
        seq = fwd if side == "LEFT" else rev
        g = lambda suffix: out.get(f"PRIMER_{side}_0_{suffix}")  # noqa: E731
        tm = g("TM")
        if tm is None:
            tm = primer3.calc_tm(
                seq,
                mv_conc=p3args["PRIMER_SALT_MONOVALENT"], dv_conc=p3args["PRIMER_SALT_DIVALENT"],
                dntp_conc=p3args["PRIMER_DNTP_CONC"], dna_conc=p3args["PRIMER_DNA_CONC"])
            res.warnings.append(f"{tag}: Primer3 returned no Tm, recomputed with calc_tm")
        gc = g("GC_PERCENT")
        gc = gc_percent(seq) if gc is None else gc
        prob = as_text(g("PROBLEMS") or "")
        if prob:
            res.warnings.append(f"{tag} PROBLEMS: {prob}")

        res.criteria += [
            Criterion(f"{tag}  length, nt", len(seq),
                      p3args["PRIMER_MIN_SIZE"], p3args["PRIMER_MAX_SIZE"]),
            Criterion(f"{tag}  Tm, C", tm, p3args["PRIMER_MIN_TM"], p3args["PRIMER_MAX_TM"]),
            Criterion(f"{tag}  GC, %", gc, p3args["PRIMER_MIN_GC"], p3args["PRIMER_MAX_GC"]),
            Criterion(f"{tag}  hairpin Tm, C", g("HAIRPIN_TH"),
                      None, p3args["PRIMER_MAX_HAIRPIN_TH"]),
            Criterion(f"{tag}  self-dimer Tm, C", g("SELF_ANY_TH"),
                      None, p3args["PRIMER_MAX_SELF_ANY_TH"]),
            Criterion(f"{tag}  3' self-dimer Tm, C", g("SELF_END_TH"),
                      None, p3args["PRIMER_MAX_SELF_END_TH"]),
            Criterion(f"{tag}  3'-end stability", g("END_STABILITY"),
                      None, p3args["PRIMER_MAX_END_STABILITY"],
                      note="last 5 bases, disruption dG, initiation included"),
        ]

    res.criteria += [
        Criterion("pair     cross-dimer Tm, C", out.get("PRIMER_PAIR_0_COMPL_ANY_TH"),
                  None, p3args["PRIMER_PAIR_MAX_COMPL_ANY_TH"]),
        Criterion("pair     3' cross-dimer Tm, C", out.get("PRIMER_PAIR_0_COMPL_END_TH"),
                  None, p3args["PRIMER_PAIR_MAX_COMPL_END_TH"]),
    ]

    # Product geometry only means something when a template was supplied.  Without one Primer3
    # fabricates a 200 nt placeholder, which is worse than printing nothing.
    if template:
        res.amplicon = {
            "product_size": out.get("PRIMER_PAIR_0_PRODUCT_SIZE"),
            "product_tm": out.get("PRIMER_PAIR_0_PRODUCT_TM"),
            "left_coords": out.get("PRIMER_LEFT_0"),
            "right_coords": out.get("PRIMER_RIGHT_0"),
        }
        res.amplicon.update(locate_sites(template, fwd, rev, circular))
        if rotation:
            res.amplicon["rotation_applied_nt"] = rotation
            res.amplicon["note_rotation"] = ("Primer3 saw the template rotated by this many bases "
                                             "so the forward site would not cross the origin; the "
                                             "site coordinates above are on the ORIGINAL sequence")

    # LATE-PCR offset.  Explicitly NOT a Primer3 criterion; reported, and it does not set
    # res.passed.  Each primer is melted at its OWN starting concentration, which is what the rule
    # is defined on and what Primer3's single PRIMER_DNA_CONC cannot express.
    tm_excess = primer3.calc_tm(fwd, mv_conc=p3args["PRIMER_SALT_MONOVALENT"],
                                dv_conc=p3args["PRIMER_SALT_DIVALENT"],
                                dntp_conc=p3args["PRIMER_DNTP_CONC"], dna_conc=excess_nm)
    tm_limiting = primer3.calc_tm(rev, mv_conc=p3args["PRIMER_SALT_MONOVALENT"],
                                  dv_conc=p3args["PRIMER_SALT_DIVALENT"],
                                  dntp_conc=p3args["PRIMER_DNTP_CONC"], dna_conc=limiting_nm)
    offset = tm_limiting - tm_excess
    res.late = {
        "excess_primer": "forward", "excess_nM": excess_nm, "Tm_excess": tm_excess,
        "limiting_primer": "reverse", "limiting_nM": limiting_nm, "Tm_limiting": tm_limiting,
        "offset_TmL_minus_TmX": offset,
        "criterion": f">= {LATE_OFFSET_MIN:g} C",
        "meets": offset >= LATE_OFFSET_MIN,
    }

    # A dG gate evaluated AT the annealing temperature is structurally blind to a hairpin whose own
    # melting temperature sits near it: dG goes to zero at Tm by definition, so the hairpin reads as
    # harmless exactly when half of it is folded.  Primer3 gates on hairpin Tm instead and does not
    # have this hole.  Flagged here because the MATLAB suite's stage 11 gates on dG at Tm - dTsub.
    for side, tag in (("LEFT", "forward"), ("RIGHT", "reverse")):
        hp_tm = out.get(f"PRIMER_{side}_0_HAIRPIN_TH")
        tm = next((c.value for c in res.criteria if c.name.startswith(f"{tag}  Tm")), None)
        if hp_tm is not None and tm is not None and hp_tm > tm - 10.0:
            res.warnings.append(
                f"{tag}: hairpin Tm {hp_tm:.1f} C is within 10 C of the primer Tm {tm:.1f} C, so a "
                f"free-energy gate evaluated near the annealing temperature will read it as benign")

    if want_reference:
        res.reference = reference_state(fwd, rev)

    return res


def reference_state(fwd: str, rev: str) -> dict[str, Any]:
    """Thermodynamics at 37 C in 1 M Na+, for reading against LocalPrimerSearchEngine.m.

    Both sign conventions are printed.  Primer3 quotes a positive disruption free energy; the MATLAB
    suite quotes a negative formation free energy.  They are the same number with opposite signs
    PROVIDED both include the helix initiation rows, which is the point of revision G9.
    """
    def end_stability(seq: str) -> float:
        win = seq[-5:]
        r = primer3.calc_end_stability(win, revcomp(win), mv_conc=REF_MV, dv_conc=REF_DV,
                                       dntp_conc=REF_DNTP, dna_conc=REF_DNA, temp_c=REF_T)
        return -r.dg / 1000.0

    def dg_kcal(r) -> float:
        return r.dg / 1000.0

    block: dict[str, Any] = {
        "state": f"{REF_T:g} C, {REF_MV:g} mM monovalent, no divalent, no dNTP",
    }
    for seq, tag in ((fwd, "forward"), (rev, "reverse")):
        hp = primer3.calc_hairpin(seq, mv_conc=REF_MV, dv_conc=REF_DV, dntp_conc=REF_DNTP,
                                  dna_conc=REF_DNA, temp_c=REF_T)
        hd = primer3.calc_homodimer(seq, mv_conc=REF_MV, dv_conc=REF_DV, dntp_conc=REF_DNTP,
                                    dna_conc=REF_DNA, temp_c=REF_T)
        es = end_stability(seq)
        block[tag] = {
            "last5": seq[-5:],
            "end_stability_primer3_sign": es,
            "dG3end_engine_sign": -es,
            "hairpin_dG": dg_kcal(hp), "hairpin_Tm": hp.tm,
            "homodimer_dG": dg_kcal(hd), "homodimer_Tm": hd.tm,
        }
    het = primer3.calc_heterodimer(fwd, rev, mv_conc=REF_MV, dv_conc=REF_DV, dntp_conc=REF_DNTP,
                                   dna_conc=REF_DNA, temp_c=REF_T)
    block["heterodimer_dG"] = dg_kcal(het)
    block["heterodimer_Tm"] = het.tm
    return block


def locate_sites(template: str, fwd: str, rev: str, circular: bool) -> dict[str, Any]:
    """Find the two priming sites on the plus strand and report the amplicon.

    On a circular template the search runs over a doubled copy so a site crossing the origin is
    found, and the reported coordinate is folded back into [1, L].
    """
    t = template.upper()
    L = len(t)
    hay = t + t if circular else t
    rev_site = revcomp(rev)          # the reverse primer binds the plus strand as its complement

    def hits(pattern: str) -> list[int]:
        found, start = [], 0
        while True:
            i = hay.find(pattern, start)
            if i < 0 or (circular and i >= L):
                break
            found.append(i % L + 1)   # 1-based
            start = i + 1
        return found

    f_hits, r_hits = hits(fwd), hits(rev_site)
    out: dict[str, Any] = {
        "template_length": L,
        "circular": circular,
        "forward_sites": f_hits,
        "reverse_sites": r_hits,
    }
    if len(f_hits) == 1 and len(r_hits) == 1:
        f0, r_end = f_hits[0], r_hits[0] + len(rev_site) - 1
        span = (r_end - f0) % L + 1 if circular else r_end - f0 + 1
        out["amplicon_length"] = span if span > 0 else None
    if len(f_hits) != 1 or len(r_hits) != 1:
        out["note"] = ("each primer should occur exactly once; "
                       f"forward found {len(f_hits)}, reverse found {len(r_hits)}")
    return out


# ------------------------------------------------------------------------------------------------
# Reporting
# ------------------------------------------------------------------------------------------------

def report(res: PairResult, show_reference: bool) -> None:
    bar = "=" * 92
    print(bar)
    print(f"{res.name}   profile: {res.profile}")
    print(bar)
    print(f"  forward  5'-{res.forward}-3'   ({len(res.forward)} nt)")
    print(f"  reverse  5'-{res.reverse}-3'   ({len(res.reverse)} nt)")
    print()
    print(f"  PRIMER3 VERDICT: {'PASS' if res.passed else 'FAIL'}")
    for label, reasons in (("forward", res.left_reasons), ("reverse", res.right_reasons),
                           ("pair", res.pair_reasons)):
        if reasons:
            print(f"    {label:<8} rejected for: {'; '.join(reasons)}")
    print()

    print(f"  {'criterion':<34} {'value':>10}  {'limit':>14}")
    print(f"  {'-' * 34} {'-' * 10}  {'-' * 14}")
    for c in res.criteria:
        if c.value is None:
            print(f"  {c.name:<34} {'n/a':>10}  {c.limit_text():>14}")
            continue
        mark = "" if c.ok else "   <-- outside"
        print(f"  {c.name:<34} {c.value:>10.2f}  {c.limit_text():>14}{mark}")
    notes = {c.note for c in res.criteria if c.note}
    for n in sorted(notes):
        print(f"    note: {n}")
    print()

    if res.late:
        L = res.late
        verdict = "meets it" if L["meets"] else "DOES NOT meet it"
        print("  LATE-PCR offset, not a Primer3 criterion, each primer at its OWN concentration")
        print(f"    excess   {L['excess_primer']:<8} at {L['excess_nM']:g} nM   TmX = {L['Tm_excess']:.2f} C")
        print(f"    limiting {L['limiting_primer']:<8} at {L['limiting_nM']:g} nM   TmL = {L['Tm_limiting']:.2f} C")
        print(f"    TmL - TmX = {L['offset_TmL_minus_TmX']:+.2f} C, criterion {L['criterion']}, {verdict}")
        print("    the Tm column above is Primer3's, with both primers at one concentration, so it")
        print("    implies a different offset; this line is the one the LATE-PCR rule is defined on")
        print()

    if res.amplicon:
        print("  Template")
        for k, v in res.amplicon.items():
            if v is not None:
                print(f"    {k}: {v}")
        print()

    if show_reference and res.reference:
        r = res.reference
        print(f"  Reference state, {r['state']}, for reading against the MATLAB logs")
        print(f"    {'quantity':<30} {'Primer3 sign':>13} {'engine sign':>13}")
        for tag in ("forward", "reverse"):
            b = r[tag]
            print(f"    {tag + '  3-end stability (' + b['last5'] + ')':<30} "
                  f"{b['end_stability_primer3_sign']:>13.3f} {b['dG3end_engine_sign']:>13.3f}")
            print(f"    {tag + '  hairpin dG':<30} {'':>13} {b['hairpin_dG']:>13.3f}"
                  f"    (Tm {b['hairpin_Tm']:.1f} C)")
            print(f"    {tag + '  homodimer dG':<30} {'':>13} {b['homodimer_dG']:>13.3f}"
                  f"    (Tm {b['homodimer_Tm']:.1f} C)")
        print(f"    {'pair     heterodimer dG':<30} {'':>13} {r['heterodimer_dG']:>13.3f}"
              f"    (Tm {r['heterodimer_Tm']:.1f} C)")
        print()

    for w in res.warnings:
        print(f"  warning: {w}")
    if res.warnings:
        print()


# ------------------------------------------------------------------------------------------------
# CLI
# ------------------------------------------------------------------------------------------------

def coerce(text: str) -> Any:
    for cast in (int, float):
        try:
            return cast(text)
        except ValueError:
            pass
    return text


def load_template(path: str) -> str:
    if not HAVE_BIO:
        sys.exit("--template needs Biopython.  pip install biopython")
    recs = list(SeqIO.parse(path, "fasta"))
    if not recs:
        sys.exit(f"no FASTA record in {path}")
    if len(recs) > 1:
        print(f"note: {path} holds {len(recs)} records; using the first, {recs[0].id}",
              file=sys.stderr)
    return str(recs[0].seq)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Check an existing primer pair against Primer3's acceptance framework.",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-f", "--forward", help="forward (excess) primer, 5'->3'")
    ap.add_argument("-r", "--reverse", help="reverse (limiting) primer, 5'->3'")
    ap.add_argument("-n", "--name", default="pair", help="label for the report")
    ap.add_argument("--batch", help="CSV with columns forward,reverse and an optional name")
    ap.add_argument("--profile", default="late-pcr", choices=sorted(PROFILES),
                    help="named parameter set (default: late-pcr)")
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE",
                    help="override one Primer3 parameter; repeatable")
    ap.add_argument("--template", help="FASTA template, enables product geometry")
    ap.add_argument("--circular", action="store_true", help="treat the template as a circle")
    ap.add_argument("--excess-conc", type=float, default=DEFAULT_EXCESS_NM, metavar="nM",
                    help=f"excess (forward) primer concentration for the LATE-PCR offset "
                         f"(default {DEFAULT_EXCESS_NM:g})")
    ap.add_argument("--limiting-conc", type=float, default=DEFAULT_LIMITING_NM, metavar="nM",
                    help=f"limiting (reverse) primer concentration for the LATE-PCR offset "
                         f"(default {DEFAULT_LIMITING_NM:g})")
    ap.add_argument("--reference-state", action="store_true",
                    help="also report thermodynamics at 37 C / 1 M Na+ for MATLAB cross-check")
    ap.add_argument("--json", metavar="PATH", help="write the full result to JSON")
    ap.add_argument("--raw", action="store_true", help="include Primer3's raw output in the JSON")
    ap.add_argument("--list-params", action="store_true",
                    help="print the resolved parameter set and exit")
    args = ap.parse_args(argv)

    params = dict(PROFILES[args.profile])
    params["_PROFILE_NAME"] = args.profile
    for item in args.set:
        if "=" not in item:
            sys.exit(f"--set expects KEY=VALUE, got {item!r}")
        key, value = item.split("=", 1)
        params[key.strip()] = coerce(value.strip())
        params["_PROFILE_NAME"] = f"{args.profile}+overrides"

    if args.list_params:
        for k in sorted(params):
            if not k.startswith("_"):
                print(f"{k:<44} {params[k]}")
        return 0

    pairs: list[tuple[str, str, str]] = []
    if args.batch:
        with open(args.batch, newline="") as fh:
            for i, row in enumerate(csv.DictReader(fh), start=1):
                cols = {k.strip().lower(): (v or "").strip() for k, v in row.items() if k}
                if not cols.get("forward") or not cols.get("reverse"):
                    sys.exit(f"{args.batch} row {i}: needs non-empty forward and reverse columns")
                pairs.append((cols.get("name") or f"row{i}", cols["forward"], cols["reverse"]))
    elif args.forward and args.reverse:
        pairs.append((args.name, args.forward, args.reverse))
    else:
        ap.error("give -f and -r, or --batch")

    template = load_template(args.template) if args.template else None

    results, all_pass = [], True
    for name, fwd, rev in pairs:
        if not re.fullmatch(r"[ACGTNacgtn]+", fwd) or not re.fullmatch(r"[ACGTNacgtn]+", rev):
            sys.exit(f"{name}: primers must be plain DNA; got {fwd!r} / {rev!r}")
        res = check_pair(fwd, rev, params, name=name, template=template,
                         circular=args.circular, want_reference=args.reference_state,
                         keep_raw=args.raw, excess_nm=args.excess_conc,
                         limiting_nm=args.limiting_conc)
        report(res, args.reference_state)
        results.append(res)
        all_pass = all_pass and res.passed

    if args.json:
        payload = []
        for res in results:
            d = {k: v for k, v in res.__dict__.items() if k != "criteria"}
            d["criteria"] = [{"name": c.name, "value": c.value, "lo": c.lo, "hi": c.hi,
                              "ok": c.ok, "note": c.note} for c in res.criteria]
            payload.append(d)
        with open(args.json, "w") as fh:
            json.dump(payload, fh, indent=2, default=str)
        print(f"written: {args.json}")

    return 0 if all_pass else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except SystemExit:
        raise
    except Exception as exc:                      # noqa: BLE001
        print(f"error: {type(exc).__name__}: {exc}", file=sys.stderr)
        sys.exit(2)
