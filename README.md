# Primer3PairCheck
 WHAT THIS SCRIPT DOES

 It takes a primer PAIR you already have and asks Primer3 whether that pair would have survived
 Primer3's own acceptance framework. It does not design primers. Primer3 exposes this through
 PRIMER_TASK = check_primers, which runs every per-oligo and per-pair filter against supplied
 sequences instead of searching a template for new ones, and reports which filters they failed.

 Three layers of output, in increasing detail:

   1. VERDICT. Primer3's own answer, parsed out of PRIMER_LEFT_EXPLAIN, PRIMER_RIGHT_EXPLAIN and
      PRIMER_PAIR_EXPLAIN. Those strings carry a count per rejection reason and an "ok N" tally, and
      they are the authoritative pass or fail. The per-oligo PROBLEMS field is printed when present
      but is NOT relied on, because Primer3 leaves it empty for several rejection classes (a primer
      below PRIMER_MIN_SIZE, for instance, fails with no PROBLEMS string at all).

   2. CRITERION TABLE. Every quantity Primer3 reports for the pair, set beside the threshold that
      was in force, with an arrow marking the ones that crossed it. This is the part the explain
      strings do not give you: they name the reason, not the number.

   3. REFERENCE-STATE BLOCK, optional, with --reference-state. The same thermodynamic quantities
      recomputed at 37 C in 1 M Na+ with no divalent cation and no dNTP, which is the reference
      state the published figures are quoted at and the one LocalPrimerSearchEngine.m uses for its
      stage 6 window. Values are printed in BOTH sign conventions so they can be read straight
      against the MATLAB logs. See the note on sign and scale below.

 SIGN AND SCALE, WHICH IS WHERE THE TWO FRAMEWORKS DISAGREE ON PAPER AND AGREE IN FACT

 Primer3 reports 3'-end stability as a POSITIVE magnitude of duplex DISRUPTION over the last five
 3' bases, and it INCLUDES the helix initiation terms. LocalPrimerSearchEngine.m reports a
 formation free energy, so its sign is negative, and before revision G9 it suppressed initiation.
 The two therefore differed by about 1.94 kcal/mol on a GC-terminated pentamer and 2.06 on an AT
 one, which is the whole of the discrepancy. With initiation restored the agreement is exact to
 within rounding: measured on this project's own primers at 1 M Na+,

       last 5      engine dG3end      Primer3 end stability
       GTAAA           -2.079                  2.048
       GTTGC           -4.222                  4.191
       TTGCG           -4.874                  4.843
       CGCTC           -5.061                  5.030

 a constant 0.031 kcal/mol apart. Use --reference-state to reproduce that comparison for any
 primer. If a future run disagrees by about 2 kcal/mol instead, the initiation convention has
 drifted again on one side or the other.

 WHAT PRIMER3 CANNOT CHECK HERE

   - Without --template there is no position, no product size and no template mispriming screen.
     Primer3 invents a 200 nt placeholder product in that case and PRODUCT_SIZE is meaningless;
     the script suppresses it rather than printing a number that means nothing.
   - Primer3's hairpin and dimer limits are TEMPERATURES (PRIMER_MAX_HAIRPIN_TH and the _TH family,
     in degrees C), not free energies. They are not the same currency as the engine's dGhpmin and
     dGEndMin, and a value that passes one can fail the other. The reference-state block prints the
     free energies alongside so the two can at least be compared deliberately.
   - Primer3 has no LATE-PCR concept. The limiting-to-excess melting temperature offset is checked
     separately at the end and is clearly labelled as NOT a Primer3 criterion. The criterion used
     is TmL - TmX >= 5 C, from Pierce et al. 2005 PNAS 102:8609.
   - Mispriming against a whole plasmid is out of scope. Primer3's own route for that is a mispriming
     library, which is a different and much weaker instrument than a full register scan.

 DEPENDENCIES

   pip install primer3-py biopython

 primer3-py bundles libprimer3 and compiles it at install time, so a separate Primer3 installation
 is NOT required and the primer3_core binary is never invoked. Tested against primer3-py 2.4.0 and
 biopython 1.88 on Python 3.11. Biopython is used only for FASTA reading and reverse complements;
 every thermodynamic number comes from Primer3.

 USAGE

   python3 primer3_pair_check.py -f GACGCTTACTGGAACGGTAAA -r GTGAGCTAACTCACATTAATTGCGTTGC
   python3 primer3_pair_check.py -f FWD -r REV --profile late-pcr --reference-state
   python3 primer3_pair_check.py -f FWD -r REV --excess-conc 150 --limiting-conc 5
   python3 primer3_pair_check.py -f FWD -r REV --template m13mp18.fasta --circular
   python3 primer3_pair_check.py -f FWD -r REV --set PRIMER_MAX_TM=68 --set PRIMER_GC_CLAMP=1
   python3 primer3_pair_check.py --batch pairs.csv --json out.json

 The batch file is CSV with a header and at least the columns forward,reverse; an optional name
 column is used as the label.

 EXIT STATUS

   0  the pair passed every criterion in force
   1  the pair failed at least one
   2  the script could not run (bad input, missing dependency, unreadable file)

 PROFILES

 Every parameter is set EXPLICITLY in each profile rather than left to a library default, because
 Primer3's defaults have moved between versions. PRIMER_MAX_END_STABILITY in particular was 9.0 in
 older releases and is effectively off at 100.0 in newer ones, and a script that does not pin it
 will silently change behaviour on upgrade.

   primer3-default   Primer3's own published recommendations, salt at 50 mM monovalent.
   late-pcr          this project's reaction: 40 mM Na+, 2.5 mM Mg2+, 1.2 mM dNTP, excess primer at
                     150 nM, melting window [57, 66] C, sizes 18 to 30 nt.
   strict            late-pcr with the structural limits tightened and a GC clamp demanded.

 REFERENCES

   Untergasser A et al. Primer3 - new capabilities and interfaces. Nucleic Acids Res 2012;40:e115.
       doi:10.1093/nar/gks596
   Koressaar T, Remm M. Enhancements and modifications of primer design program Primer3.
       Bioinformatics 2007;23:1289-91.  doi:10.1093/bioinformatics/btm091
   SantaLucia J Jr. A unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor
       thermodynamics. Proc Natl Acad Sci USA 1998;95:1460-5.  doi:10.1073/pnas.95.4.1460
   Pierce KE, Sanchez JA, Rice JE, Wangh LJ. Linear-After-The-Exponential (LATE)-PCR: primer design
       criteria. Proc Natl Acad Sci USA 2005;102:8609-14.  doi:10.1073/pnas.0501946102
   Primer3 parameter reference: https://primer3.org/manual.html

 ======================================================================================================
