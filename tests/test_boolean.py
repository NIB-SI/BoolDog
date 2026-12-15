import unittest

import matplotlib
matplotlib.use("agg")

from booldog import BoolDogModel


class TestUpdateSchemes(unittest.TestCase):
    """Update schemes of boolean_simulation, on a network of two nodes that
    activate each other."""

    def setUp(self):
        self.model = BoolDogModel.from_bnet("A, B\nB, A")

    def edges(self, **kwargs):
        return set(self.model.boolean_simulation(**kwargs).stg.edges())

    def test_synchronous_is_default(self):
        expected = {("10", "01"), ("01", "10")}
        self.assertEqual(self.edges(initial_states="10"), expected)
        self.assertEqual(
            self.edges(initial_states="10", update="synchronous"), expected)

    def test_asynchronous(self):
        self.assertEqual(
            self.edges(initial_states="10", update="asynchronous"),
            {("10", "00"), ("10", "11"), ("00", "00"), ("11", "11")})

    def test_mixed(self):
        edges = self.edges(initial_states="10", update="mixed")
        self.assertEqual({t for s, t in edges if s == "10"},
                         {"00", "11", "01"})

    def test_asynchronous_full_state_space(self):
        result = self.model.boolean_simulation(update="asynchronous")
        self.assertEqual(set(result.stg.nodes()), {"00", "01", "10", "11"})
        self.assertIsNone(result.initial_states)
        self.assertEqual(result.update, "asynchronous")

    def test_unknown_scheme_raises(self):
        with self.assertRaises(ValueError):
            self.model.boolean_simulation("10", update="random")

    def test_animation_needs_synchronous(self):
        result = self.model.boolean_simulation("10", update="asynchronous")
        with self.assertRaises(NotImplementedError):
            result.make_animation(1, gif="unused.gif")

    def test_asynchronous_plots(self):
        result = self.model.boolean_simulation("10", update="asynchronous")
        result.plot_stg()
        result.plot_state_space()


if __name__ == "__main__":
    unittest.main()
