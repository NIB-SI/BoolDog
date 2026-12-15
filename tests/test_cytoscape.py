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


if __name__ == "__main__":
    unittest.main()
