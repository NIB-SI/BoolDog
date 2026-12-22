import unittest

import matplotlib
matplotlib.use("agg")

from booldog import BoolDogModel
from booldog.simulation_result.boolean_result import BooleanStateSpace
from examples import BooleanNetworkExamples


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


class TestSteadyStates(unittest.TestCase):
    """steady_states, for models with and without steady states."""

    def check_empty(self, model):
        with self.assertLogs("booldog.boolean.boolean", "WARNING"):
            steady_states = model.steady_states()
        self.assertIsInstance(steady_states, BooleanStateSpace)
        self.assertEqual(len(steady_states), 0)
        self.assertEqual(steady_states.state_space, [])
        return steady_states

    def test_none(self):
        """No steady states is a valid result, not an error (#46)."""
        self.check_empty(BoolDogModel.from_bnet("A, B\nB, !A"))

    def test_none_real_model(self):
        """The ABA model only has cyclic attractors when ABA is on."""
        model = BoolDogModel.from_bnet(
            BooleanNetworkExamples.ABA_FEEDBACK_ESCAPE_FILE)
        model.update_node("ABA", "1")
        self.check_empty(model)

    def test_some(self):
        model = BoolDogModel.from_bnet("A, B\nB, A")
        with self.assertNoLogs("booldog.boolean.boolean", "WARNING"):
            steady_states = model.steady_states()
        self.assertEqual(len(steady_states), 2)
        self.assertCountEqual(steady_states.state_space,
                              [{"A": 0, "B": 0}, {"A": 1, "B": 1}])

    def test_empty_plot(self):
        empty = self.check_empty(BoolDogModel.from_bnet("A, B\nB, !A"))
        with self.assertLogs("booldog.simulation_result", "WARNING"):
            empty.plot_state_space()

    def test_empty_as_initial_states_raises(self):
        model = BoolDogModel.from_bnet("A, B\nB, !A")
        with self.assertRaisesRegex(ValueError, "no states"):
            model.boolean_simulation(BooleanStateSpace(model, []))


if __name__ == "__main__":
    unittest.main()
