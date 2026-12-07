"""Regression tests for the enCAGE descriptor pipeline.

Run them with no extra dependencies:

    python3 -m unittest discover -s tests -v
    python3 tests/test_regression.py          # same thing

What these guard
----------------
1. The published descriptors. The .pdb files in the repo root are the cargos of
   the manuscript, so the geometry computed from them must still match Table 1
   and Table 4, and the decision scheme must still return the published regimes.

2. Chain selection. A PDB entry often holds several copies of one molecule, and
   descriptors over all of them describe the crystal packing rather than the
   cargo. Both the geometry AND the net charge must honour the selection - a
   regression where only the geometry did would silently report a charge several
   times too large. The repo's own files are already trimmed to one functional
   protein, so this builds a two-copy structure at test time to exercise it.

3. The residue policy. Waters, ions and bound ligands are excluded; HETATM
   records that are covalently part of the chain (selenomethionine, GFP-type
   chromophores) are kept.

4. Lockstep. ferritin_regime_predictor.py and webapp/encage_core.py are
   documented as agreeing branch for branch. These assert that they really do,
   on every structure in the repo, rather than trusting the comment.

No network access and no ChimeraX are needed: everything runs off the checked-in
structures with the grid volume estimate.
"""

import os
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

# encage_core.py at the repository root is the canonical module -- the one the
# README tells people to drop into their project, and the one Zenodo archives.
# webapp/ keeps a byte-identical vendored copy because it deploys standalone,
# with app.py importing encage_core from alongside itself; TestVendoredCopies
# below is what stops the two from drifting.
import ferritin_regime_predictor as cli      # noqa: E402
import encage_core as core                   # noqa: E402


def pdb(name):
    return os.path.join(ROOT, name)


# Maximum dimension, in nm, as published. Table 1 for the in-house cargos,
# Table 4 for the literature ones. Tolerance covers the paper's 1-dp rounding.
PUBLISHED_DMAX_NM = {
    "7LYZ.pdb": 4.6,        # lysozyme            (Table 1; paper used 1LYZ)
    "4CHA.pdb": 5.3,        # alpha-chymotrypsin  (Table 1)
    "1AO6.pdb": 9.3,        # human serum albumin (Table 1)
    "1HRC.pdb": 4.2,        # cytochrome c        (Table 4)
    "1EMA.pdb": 5.3,        # GFP                 (Table 4)
    "B2HPM9.pdb": 3.6,      # [3Fe-4S] ferredoxin (Table 4)
}
DMAX_TOL_NM = 0.05

# Published net charge (Prot pi) and volume ratio (ChimeraX SES / 268 nm^3),
# with the regime the framework assigns to them. The built-in Henderson-
# Hasselbalch estimate and grid volume are deliberately NOT used here: this
# asserts the decision scheme, not the estimators.
PUBLISHED_CALLS = [
    # file,          net charge, vol ratio, multidomain, expected regime prefix
    ("7LYZ.pdb",           6.2,      0.06,        None,  "III"),
    ("4CHA.pdb",           0.8,      0.10,        None,  "I"),
    ("1AO6.pdb",         -18.9,      0.28,        True,  "II"),
    ("1HRC.pdb",           8.4,      0.05,        None,  "III"),
    ("1EMA.pdb",          -7.6,      0.11,        None,  "I"),
    ("B2HPM9.pdb",        -8.1,      0.03,        None,  "I"),
]


def repo_structures():
    return sorted(f for f in os.listdir(ROOT) if f.endswith(".pdb"))


def duplicate_chain(src, dst, offset=60.0):
    """Write `src` with a second, translated copy of its atoms as chain B.

    Stands in for a crystallographic multimer. The repo's structures are all
    trimmed to a single functional protein, so without this there is nothing to
    test chain selection against. Column positions follow the PDB format: chain
    ID at column 22, x at columns 31-38.
    """
    with open(src) as fh:
        atoms = [ln for ln in fh if ln.startswith(("ATOM", "HETATM"))]
    out = [ln[:21] + "A" + ln[22:] for ln in atoms]
    for ln in atoms:
        x = float(ln[30:38]) + offset
        out.append(ln[:21] + "B" + ln[22:30] + ("%8.3f" % x) + ln[38:])
    out.append("END\n")
    with open(dst, "w") as fh:
        fh.writelines(out)


class TestPublishedDescriptors(unittest.TestCase):
    """The repo's structures must still reproduce the paper."""

    def test_dmax_matches_published_values(self):
        for name, expected in PUBLISHED_DMAX_NM.items():
            with self.subTest(structure=name):
                _, coords, _ = cli.load_structure(pdb(name))
                dmax_nm = cli.maximum_dimension(coords) / 10.0
                self.assertAlmostEqual(
                    dmax_nm, expected, delta=DMAX_TOL_NM,
                    msg=f"{name}: Dmax {dmax_nm:.2f} nm, published {expected} nm",
                )

    def test_published_descriptors_give_published_regimes(self):
        cfg = dict(cli.DEFAULTS)
        for name, q, ratio, md, expected in PUBLISHED_CALLS:
            with self.subTest(structure=name):
                _, coords, _ = cli.load_structure(pdb(name))
                dmax_nm = cli.maximum_dimension(coords) / 10.0
                regime, _ = cli.classify_regime(q, dmax_nm, ratio, cfg, multidomain=md)
                self.assertTrue(
                    regime.startswith(expected),
                    msg=f"{name}: got {regime!r}, expected Regime {expected}",
                )

    def test_oversized_cargo_resolves_on_structural_organisation(self):
        """HSA is oversized, so the third descriptor decides - and an
        unspecified architecture must stay unresolved, never default to II."""
        cfg = dict(cli.DEFAULTS)
        _, coords, _ = cli.load_structure(pdb("1AO6.pdb"))
        dmax_nm = cli.maximum_dimension(coords) / 10.0
        self.assertGreater(dmax_nm, cli.CAVITY_DMAX_NM)

        self.assertTrue(cli.classify_regime(-18.9, dmax_nm, 0.28, cfg, multidomain=True)[0]
                        .startswith("II"))
        self.assertTrue(cli.classify_regime(-18.9, dmax_nm, 0.28, cfg, multidomain=False)[0]
                        .startswith("NE"))
        self.assertIn("unresolved",
                      cli.classify_regime(-18.9, dmax_nm, 0.28, cfg, multidomain=None)[0])


class TestChainSelection(unittest.TestCase):
    """Both geometry and charge must honour a chain selection."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.dimer = os.path.join(cls.tmp.name, "dimer.pdb")
        duplicate_chain(pdb("7LYZ.pdb"), cls.dimer)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def single_chain_reference(self):
        structure, coords, _ = cli.load_structure(pdb("7LYZ.pdb"))
        seq, _ = cli.sequence_from_structure(structure)
        return len(coords), cli.maximum_dimension(coords) / 10.0, cli.net_charge(seq, 7.4)

    def test_unrestricted_run_sees_both_copies(self):
        n_atoms, dmax, q = self.single_chain_reference()
        structure, coords, _ = cli.load_structure(self.dimer)
        seq, _ = cli.sequence_from_structure(structure)
        self.assertEqual(len(coords), 2 * n_atoms)
        self.assertGreater(cli.maximum_dimension(coords) / 10.0, dmax)

        # Close to double, but not exactly: net_charge() adds a single pair of
        # termini (n_termini=1) however many chains the sequence spans, so a
        # two-copy structure is short one N-/C-terminus pair. At pH 7.4 that
        # pair is worth about -0.06, hence the tolerance rather than places=4.
        # See test_termini_are_counted_once_per_call.
        self.assertAlmostEqual(cli.net_charge(seq, 7.4), 2 * q, delta=0.1)

    def test_termini_are_counted_once_per_call(self):
        """Documents a known limitation rather than asserting it is right.

        net_charge() models one N- and one C-terminus per call, so a protein
        made of several chains - alpha-chymotrypsin is three - is missing the
        extra terminus pairs. The effect is about -0.06 charge units per extra
        chain at pH 7.4, far below the ~1-1.5 unit gap between this estimate and
        the Prot pi values used in the paper, which is why it is tolerated.
        Supply a Prot pi value as an override for the definitive charge. If this
        is ever fixed, this test should be updated, not deleted.
        """
        seq = "AK"
        one = cli.net_charge(seq, 7.4, n_termini=1)
        two = cli.net_charge(seq, 7.4, n_termini=2)
        self.assertAlmostEqual(two - one, one - cli.net_charge(seq, 7.4, n_termini=0),
                               places=6)
        self.assertLess(abs(two - one), 0.1,
                        msg="a terminus pair should be a small correction at pH 7.4")
        self.assertAlmostEqual(cli.net_charge(seq, 7.4), one, places=9,
                               msg="default must still be a single terminus pair")

    def test_restricted_run_reproduces_the_single_chain(self):
        """The regression: geometry AND charge must come from chain A alone.

        Before the fix, sequence_from_structure ignored `chains`, so the charge
        here came out at twice the single-chain value while the geometry was
        correct - a mismatch no single assertion on Dmax would have caught.
        """
        n_atoms, dmax, q = self.single_chain_reference()
        structure, coords, _ = cli.load_structure(self.dimer, chains=["A"])
        seq, _ = cli.sequence_from_structure(structure, chains=["A"])
        self.assertEqual(len(coords), n_atoms)
        self.assertAlmostEqual(cli.maximum_dimension(coords) / 10.0, dmax, places=6)
        self.assertAlmostEqual(cli.net_charge(seq, 7.4), q, places=6)

    def test_core_matches_cli_on_a_chain_selection(self):
        result = core.analyze_pdb(self.dimer, "dimer", chains=["A"])
        structure, coords, _ = cli.load_structure(self.dimer, chains=["A"])
        seq, _ = cli.sequence_from_structure(structure, chains=["A"])
        self.assertEqual(result["chains"], ["A"])
        self.assertAlmostEqual(result["dmax_nm"],
                               round(cli.maximum_dimension(coords) / 10.0, 2), places=2)
        self.assertAlmostEqual(result["net_charge"],
                               round(cli.net_charge(seq, 7.4), 2), places=2)

    def test_unknown_chain_is_rejected(self):
        with self.assertRaises(SystemExit):
            cli.load_structure(self.dimer, chains=["Z"])
        with self.assertRaises(core.AnalysisError):
            core.load_structure_from_path(self.dimer, chains=["Z"])


class TestResiduePolicy(unittest.TestCase):
    """Waters, ions and ligands out; covalently bound HETATM residues in."""

    def test_ions_and_waters_are_excluded(self):
        """2FHA carries two Ca ions and 59 waters. Including the ions stretched
        its Dmax from 6.54 nm to 6.77 nm."""
        from Bio.PDB import PDBParser
        structure = PDBParser(QUIET=True).get_structure("x", pdb("2FHA.pdb"))
        hetero = {r.resname.strip() for r in structure.get_residues() if r.id[0] != " "}
        self.assertIn("HOH", hetero, "fixture no longer contains waters")
        self.assertIn("CA", hetero, "fixture no longer contains calcium ions")

        _, coords, _ = cli.load_structure(pdb("2FHA.pdb"))
        kept = {a.get_parent().resname.strip()
                for a in structure.get_atoms()
                if a.element != "H" and cli.is_protein_residue(a.get_parent())}
        self.assertNotIn("HOH", kept)
        self.assertNotIn("CA", kept)
        self.assertAlmostEqual(cli.maximum_dimension(coords) / 10.0, 6.54, delta=0.01)

    def test_waters_are_not_reported_as_unknown_residues(self):
        for name in repo_structures():
            with self.subTest(structure=name):
                from Bio.PDB import PDBParser
                structure = PDBParser(QUIET=True).get_structure("x", pdb(name))
                _, unknown = cli.sequence_from_structure(structure)
                self.assertNotIn("HOH", unknown)
                self.assertNotIn("CA", unknown)

    def test_chromophore_counts_as_protein(self):
        """The GFP chromophore is formed from the protein's own residues, so it
        belongs to the geometry - but contributes no standard ionisable group."""
        from Bio.PDB import PDBParser
        structure = PDBParser(QUIET=True).get_structure("x", pdb("1EMA.pdb"))
        chromophore = [r for r in structure.get_residues() if r.resname.strip() == "CRO"]
        self.assertEqual(len(chromophore), 1, "fixture no longer contains a CRO chromophore")
        self.assertTrue(cli.is_protein_residue(chromophore[0]))
        self.assertTrue(core.is_protein_residue(chromophore[0]))

        _, coords, _ = cli.load_structure(pdb("1EMA.pdb"))
        n_chromophore = len([a for a in chromophore[0] if a.element != "H"])
        n_standard = len([a for a in structure.get_atoms()
                          if a.element != "H" and a.get_parent().id[0] == " "])
        self.assertEqual(len(coords), n_standard + n_chromophore)


class TestLockstep(unittest.TestCase):
    """The CLI and the web app's core must agree, structure by structure."""

    def test_descriptors_agree(self):
        for name in repo_structures():
            with self.subTest(structure=name):
                structure, coords, _ = cli.load_structure(pdb(name))
                seq, _ = cli.sequence_from_structure(structure)
                result = core.analyze_pdb(pdb(name), name[:-4])

                self.assertAlmostEqual(result["dmax_nm"],
                                       round(cli.maximum_dimension(coords) / 10.0, 2),
                                       places=2)
                self.assertAlmostEqual(result["net_charge"],
                                       round(cli.net_charge(seq, 7.4), 2), places=2)
                self.assertAlmostEqual(result["kappa2"],
                                       round(cli.relative_shape_anisotropy(
                                           cli.principal_dimensions(coords)[2]), 3),
                                       places=3)

    def test_regime_decisions_agree(self):
        """Same inputs, same branch - including the thresholds themselves."""
        self.assertEqual(cli.CAVITY_DMAX_NM, core.CAVITY_DMAX_NM)
        self.assertEqual(cli.CAVITY_VOLUME_NM3, core.CAVITY_VOLUME_NM3)
        for key in ("cationic_threshold", "cationic_warn_low", "high_occupancy", "pH"):
            self.assertEqual(cli.DEFAULTS[key], core.DEFAULTS[key], msg=key)

        cfg = dict(cli.DEFAULTS)
        cases = [
            (0.8, 5.3, 0.10, None),      # Regime I
            (-18.9, 9.3, 0.28, True),    # Regime II
            (-18.9, 9.3, 0.28, False),   # NE
            (-18.9, 9.3, 0.28, None),    # unresolved
            (6.2, 4.6, 0.06, None),      # Regime III
            (4.0, 5.0, 0.10, None),      # cautionary cationic band
        ]
        for q, dmax, ratio, md in cases:
            with self.subTest(q=q, dmax=dmax, multidomain=md):
                cli_regime, _ = cli.classify_regime(q, dmax, ratio, cfg, multidomain=md)
                core_num, _, _ = core.classify_regime(q, dmax, ratio, cfg, multidomain=md)
                self.assertTrue(
                    cli_regime.startswith(core_num.split(" ")[0]),
                    msg=f"CLI said {cli_regime!r}, core said {core_num!r}",
                )


class TestUnselectedChainWarning(unittest.TestCase):
    """A whole-file run on a multi-copy structure must say so.

    This is the failure mode that is dangerous precisely because it looks fine:
    deposited 1AO6 comes out at 11.8 nm against the published 9.3 nm, lands in
    "oversized" territory, and reads as a perfectly coherent result. Silence is
    what makes it harmful, so the warning is tested like any other output.
    """

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.dimer = os.path.join(cls.tmp.name, "dimer.pdb")
        duplicate_chain(pdb("7LYZ.pdb"), cls.dimer)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_identical_copies_are_called_out(self):
        note = core.unselected_chain_note(
            core.load_structure_from_path(self.dimer)[0], None
        )
        self.assertIsNotNone(note, "a two-copy file produced no warning")
        self.assertIn("identical sequences", note)
        self.assertIn("A/B", note)

    def test_warning_reaches_the_result_notes_first(self):
        r = core.analyze_pdb(self.dimer, stem="dimer")
        self.assertTrue(r["notes"], "no notes at all")
        self.assertIn("no chains were specified", r["notes"][0].lower())

    def test_silent_when_chains_are_given(self):
        r = core.analyze_pdb(self.dimer, stem="dimer", chains=["A"])
        joined = " ".join(r["notes"]).lower()
        self.assertNotIn("no chains were specified", joined)

    def test_silent_on_a_single_chain_file(self):
        for name in ("7LYZ.pdb", "1AO6.pdb"):
            with self.subTest(name=name):
                r = core.analyze_pdb(pdb(name), stem=name[:4])
                joined = " ".join(r["notes"]).lower()
                self.assertNotIn("no chains were specified", joined)

    def test_one_protein_split_across_chains_is_not_called_a_copy(self):
        """4CHA is three different chains of one protein, not three copies."""
        note = core.unselected_chain_note(
            core.load_structure_from_path(pdb("4CHA.pdb"))[0], None
        )
        self.assertIsNotNone(note)
        self.assertIn("A, B, C", note)
        self.assertNotIn("identical sequences", note)

    def test_ions_and_waters_do_not_count_as_chains(self):
        """2FHA carries ions; they must not be mistaken for a second copy."""
        structure = core.load_structure_from_path(pdb("2FHA.pdb"))[0]
        seqs = core.chain_sequences(structure)
        self.assertTrue(all(s for s in seqs.values()), "an empty chain sequence slipped through")
        for bad in ("HOH", "CA"):
            self.assertNotIn(bad, seqs)

    def test_cli_and_core_agree_on_the_warning(self):
        for path, expect in ((self.dimer, True), (pdb("7LYZ.pdb"), False)):
            with self.subTest(path=os.path.basename(path)):
                c = core.unselected_chain_note(core.load_structure_from_path(path)[0], None)
                k = cli.unselected_chain_note(cli.load_structure(path)[0], None)
                self.assertEqual(c is None, k is None)
                self.assertEqual(bool(c), expect)


class TestVendoredCopies(unittest.TestCase):
    """webapp/ must not drift from the canonical modules at the root.

    The web app deploys standalone from webapp/ (its Procfile and render.yaml
    expect app.py and encage_core.py side by side at the deployment root), so
    the duplication is deliberate. What is not acceptable is the two copies
    disagreeing: that is how the live site ends up serving a different
    prediction from the published library, which is exactly what happened
    before 0.2.0.
    """

    VENDORED = ["encage_core.py", "reproduce_tables.py"]

    def test_vendored_copies_are_byte_identical(self):
        for name in self.VENDORED:
            with self.subTest(name=name):
                root = os.path.join(ROOT, name)
                copy = os.path.join(ROOT, "webapp", name)
                self.assertTrue(os.path.exists(copy), f"webapp/{name} is missing")
                with open(root, "rb") as a, open(copy, "rb") as b:
                    self.assertEqual(
                        a.read(),
                        b.read(),
                        msg=(
                            f"{name} and webapp/{name} differ. The root copy is "
                            f"canonical: run `cp {name} webapp/{name}`."
                        ),
                    )

    def test_reported_version_matches_both_copies(self):
        """A version bump in one copy but not the other is the drift we hit."""
        import re

        pat = re.compile(r'^__version__\s*=\s*["\'](.+?)["\']', re.M)
        seen = {}
        for name in ("encage_core.py", os.path.join("webapp", "encage_core.py")):
            with open(os.path.join(ROOT, name)) as fh:
                m = pat.search(fh.read())
            self.assertIsNotNone(m, f"no __version__ in {name}")
            seen[name] = m.group(1)
        self.assertEqual(len(set(seen.values())), 1, msg=f"version mismatch: {seen}")
        self.assertEqual(core.__version__, list(seen.values())[0])


if __name__ == "__main__":
    unittest.main(verbosity=2)
