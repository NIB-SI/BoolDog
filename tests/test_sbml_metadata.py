"""
Test the metadata of SBML-qual models, and marking rules that were changed.
"""
import tempfile
import unittest
from pathlib import Path

import libsbml

from booldog import BoolDogModel
from booldog.classes import RuleInfo
from booldog.io.sbml import BoolDogSBMLException

DOI = "https://identifiers.org/doi:10.1000/x"
PMID = "https://identifiers.org/pubmed:1"


class MetadataTestCase(unittest.TestCase):

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.file = str(Path(folder.name) / "model.xml")

    def round_trip(self, model):
        """Write, check that the SBML is valid, and read."""
        model.to_sbmlqual(self.file)
        document = libsbml.readSBML(self.file)
        document.setConsistencyChecks(
            libsbml.LIBSBML_CAT_UNITS_CONSISTENCY, False)
        document.checkConsistency()
        self.assertEqual([document.getError(i).getMessage()
                          for i in range(document.getNumErrors())], [])
        return BoolDogModel.from_sbmlqual(self.file)

    def text(self):
        return Path(self.file).read_text()


class TestRoundTrip(MetadataTestCase):

    def test_metadata(self):
        model = BoolDogModel.from_bnet("A, B\nB, !A")
        node = model.nodes["A"]
        node.name = "Gene A"
        node.annotations = {"is": ["https://identifiers.org/uniprot:P1"],
                            "bqmodel:isDescribedBy": [DOI]}
        node.notes = "a < b & c"
        node.compartment = "nucleus"
        node.initial_level, node.max_level = 0, 1
        node.rule_info = RuleInfo(annotations={"isDescribedBy": [PMID, DOI]},
                                  notes="from a paper", transition_id="t7",
                                  name="activation")
        model.modelinfo.identifier = "my_model"
        model.modelinfo.name = "My model"
        model.modelinfo.annotations = {"bqmodel:is": [DOI]}
        first = self.round_trip(model)

        read = first.nodes["A"]
        self.assertEqual(read.name, "Gene A")
        self.assertEqual(read.annotations, node.annotations)
        self.assertIn("a &lt; b &amp; c", read.notes)
        self.assertEqual((read.compartment, read.initial_level, read.max_level),
                         ("nucleus", 0, 1))
        self.assertEqual(read.rule_info.annotations,
                         node.rule_info.annotations)
        self.assertEqual((read.rule_info.transition_id, read.rule_info.name),
                         ("t7", "activation"))
        self.assertFalse(read.rule_info.modified)
        self.assertIsNone(first.nodes["B"].initial_level)
        self.assertEqual((first.modelinfo.identifier, first.modelinfo.name),
                         ("my_model", "My model"))
        self.assertEqual(first.modelinfo.annotations, {"bqmodel:is": [DOI]})

        # nothing changes the second time
        second = self.round_trip(first)
        self.assertEqual(second.nodes, first.nodes)
        self.assertEqual(second.modelinfo.compartments,
                         first.modelinfo.compartments)

    def test_other_annotations_are_kept(self):
        """E.g. the layout of another tool."""
        model = self.round_trip(BoolDogModel.from_bnet("A, B\nB, A"))
        model.nodes["A"].sbml["annotation"] = (
            '<annotation><x:pos xmlns:x="http://x.org" x="3"/></annotation>')
        model.nodes["A"].annotations = {"is": [DOI]}
        read = self.round_trip(self.round_trip(model)).nodes["A"]
        self.assertIn('x="3"', read.sbml["annotation"])
        self.assertEqual(read.annotations, {"is": [DOI]})

    def test_identifiers(self):
        """Identifiers used to be in lower case and without underscores, so
        that A_B and AB were the same."""
        model = BoolDogModel.from_bnet(
            "A_B, AB\nAB, !A_B\nA_C, PI & time\n"
            "PI, PI\ntime, time")
        model.add_node("A.C", "PI")
        read = self.round_trip(model)
        self.assertEqual(set(read.nodes),
                         {"A_B", "AB", "A_C_2", "A_C", "PI", "time"})
        self.assertEqual(read.nodes["A_C_2"].name, "A.C")
        self.assertEqual(read.primes["A_C"], model.primes["A_C"])
        self.assertEqual(read.primes["A_B"], model.primes["A_B"])

    def test_constants_and_inputs(self):
        """A model with a constant rule could be written, but not read."""
        model = BoolDogModel.from_bnet(
            "ON, 1\nOFF, 0\nX, ON & !OFF\nT, X | !X\nI, I")
        read = self.round_trip(model)
        self.assertEqual(read.primes, model.primes)
        self.assertEqual(self.text().count("<qual:transition "), 4)

    def test_unknown_qualifier(self):
        model = BoolDogModel.from_bnet("A, A")
        model.nodes["A"].annotations = {"describedBy": [DOI]}
        with self.assertRaisesRegex(BoolDogSBMLException, "describedBy"):
            model.to_sbmlqual(self.file)

    def test_find_by_annotation(self):
        model = BoolDogModel.from_bnet("A, B\nB, A")
        model.nodes["A"].annotations = {"is": [PMID]}
        model.nodes["B"].rule_info = RuleInfo(annotations={"is": [PMID, DOI]})
        for identifier in (PMID, "pubmed:1", "1"):
            self.assertEqual(model.find_by_annotation(identifier),
                             {"A": ["node"], "B": ["rule"]})
        self.assertEqual(model.find_by_annotation("med:1"), {})
        model.update_node("B", "!A")
        self.assertEqual(model.find_by_annotation("doi:10.1000/x"),
                         {"B": ["original rule"]})


class TestChangedRules(MetadataTestCase):

    def setUp(self):
        super().setUp()
        self.model = BoolDogModel.from_bnet("A, B & C\nB, B\nC, C")
        self.model.nodes["A"].annotations = {"is": [DOI]}
        self.model.nodes["A"].rule_info = RuleInfo(
            annotations={"isDescribedBy": [PMID]},
            notes='<p xmlns="http://www.w3.org/1999/xhtml">Level 1: B</p>')
        self.info = self.model.nodes["A"].rule_info

    def test_changed(self):
        self.model.update_node("A", "B | C",
                               annotations={"isDescribedBy": "pubmed:2"})
        self.assertEqual(self.info.original_rule, "B & C")
        self.assertEqual(self.info.original_annotations,
                         {"isDescribedBy": [PMID]})
        self.assertEqual(self.info.annotations,
                         {"isDescribedBy": ["pubmed:2"]})
        self.assertEqual(self.model.nodes["A"].annotations, {"is": [DOI]})

        for model in (self.model, self.round_trip(self.model)):
            info = self.round_trip(model).nodes["A"].rule_info
            self.assertEqual(info.original_rule, "B & C")
            self.assertEqual(info.original_annotations,
                             {"isDescribedBy": [PMID]})
            self.assertEqual(info.annotations, {
                "isDescribedBy": ["https://identifiers.org/pubmed:2"]})
            self.assertIsNone(info.notes)
        text = self.text()
        self.assertEqual(text.count("Rule changed with BoolDog"), 1)
        self.assertIn("Original rule: B &amp; C. References of the original "
                      f"rule: isDescribedBy {PMID}", text)
        self.assertNotIn("Level 1", text)
        # not as a normal reference
        self.assertNotIn(f'rdf:resource="{PMID}"', text)

    def test_same_logic_is_not_a_change(self):
        for rule in ("C & B", "!(!B | !C)", "(B & C) | (C & B & !C)"):
            self.model.update_node("A", rule)
            self.assertFalse(self.info.modified)
            self.assertEqual(self.info.annotations, {"isDescribedBy": [PMID]})

    def test_changed_twice_and_back(self):
        self.model.update_node("A", "B", annotations={"is": "pubmed:2"})
        with self.assertLogs("booldog", "WARNING"):
            self.model.update_node("A", "C")
        self.assertEqual(self.info.original_rule, "B & C")
        self.assertEqual(self.info.annotations, {})
        self.model.update_node("A", "C & B")
        self.assertFalse(self.info.modified)
        self.assertEqual(self.info.annotations, {"isDescribedBy": [PMID]})
        self.round_trip(self.model)
        self.assertNotIn("Rule changed", self.text())

    def test_invalid_rule_changes_nothing(self):
        with self.assertRaises(Exception):
            self.model.update_node("A", "B & (")
        self.assertFalse(self.info.modified)

    def test_fix_nodes(self):
        fixed = self.model.fix_nodes({"C": 1})
        self.assertFalse(self.info.modified)
        info = self.round_trip(fixed).nodes["A"].rule_info
        self.assertEqual(info.original_rule, "B & C")
        self.assertEqual(info.change, "fixed nodes: C=1")
        self.assertIn("(fixed nodes: C=1)", self.text())


if __name__ == "__main__":
    unittest.main()
