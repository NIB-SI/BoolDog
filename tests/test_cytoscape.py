import unittest
from unittest.mock import patch

from booldog import BoolDogModel

try:
    import py4cytoscape
except ImportError:
    py4cytoscape = None


@unittest.skipIf(py4cytoscape is None, "py4cytoscape is not installed")
class TestToCytoscape(unittest.TestCase):
    """to_cytoscape, with the calls to Cytoscape replaced by mocks."""

    def setUp(self):
        self.model = BoolDogModel.from_bnet("A, A\nB, A & !C\nC, B")
        patcher = patch("booldog.io.cytoscape.p4c")
        self.p4c = patcher.start()
        self.addCleanup(patcher.stop)
        self.p4c.networks.create_network_from_networkx.return_value = 1
        self.p4c.styles.get_visual_style_names.return_value = ["default"]

    def test_given_style_is_applied(self):
        self.model.to_cytoscape(style="my style")
        self.p4c.styles.set_visual_style.assert_called_once_with(
            "my style", network=1)
        self.p4c.import_visual_styles.assert_not_called()

    def test_default_style_is_imported_and_applied(self):
        self.model.to_cytoscape()
        self.p4c.import_visual_styles.assert_called_once()
        self.p4c.styles.set_visual_style.assert_called_once()


@unittest.skipIf(py4cytoscape is None, "py4cytoscape is not installed")
class TestMakeAnimation(unittest.TestCase):

    def test_network_is_made_current_before_copying(self):
        result = BoolDogModel.from_bnet("A, B\nB, A").boolean_simulation("10")
        with patch("booldog.simulation_result.boolean_result.p4c") as p4c:
            # stop at the copy, the rest needs Cytoscape
            p4c.networks.create_subnetwork.side_effect = InterruptedError
            with self.assertRaises(InterruptedError):
                result.make_animation(5, gif="unused.gif")
        names = [call[0] for call in p4c.mock_calls]
        p4c.set_current_network.assert_called_once_with(5)
        self.assertLess(names.index("set_current_network"),
                        names.index("select_all_nodes"))


if __name__ == "__main__":
    unittest.main()
