import itertools
import unittest
from unittest import mock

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

    def test_max_output(self):
        '''A warning is logged if there are more steady states than
        max_output (#54).'''
        model = BoolDogModel.from_bnet("A, A\nB, B\nC, C")
        with self.assertLogs("booldog", "WARNING") as logs:
            self.assertEqual(len(model.steady_states(max_output=7)), 7)
        self.assertIn("more than 7 steady states", logs.output[0])
        for max_output in (8, 9):
            with self.assertNoLogs("booldog", "WARNING"):
                self.assertEqual(len(model.steady_states(max_output)), 8)
        for max_output in (0, -1):
            with self.assertRaisesRegex(ValueError, "max_output"):
                model.steady_states(max_output)

    def test_default_max_output(self):
        '''The default is 1000, more are returned if asked for.'''
        model = BoolDogModel.from_bnet(
            "\n".join(f"N{i}, N{i}" for i in range(11)))
        with self.assertLogs("booldog", "WARNING"):
            self.assertEqual(len(model.steady_states()), 1000)
        with self.assertNoLogs("booldog", "WARNING"):
            states = model.steady_states(max_output=5000).state_space
        self.assertEqual(len({tuple(s.values()) for s in states}), 2048)

    def test_solver_failure_raises(self):
        '''A solver that fails silently is not reported as no steady
        states.'''
        with mock.patch("booldog.boolean.boolean.compute_steady_states",
                        return_value=[]), \
             mock.patch("booldog.boolean.boolean.compute_trap_spaces",
                        return_value=[]):
            with self.assertRaisesRegex(RuntimeError, "solver"):
                BoolDogModel.from_bnet("A, A").steady_states()

    def test_empty_plot(self):
        empty = self.check_empty(BoolDogModel.from_bnet("A, B\nB, !A"))
        with self.assertLogs("booldog.simulation_result", "WARNING"):
            empty.plot_state_space()

    def test_empty_as_initial_states_raises(self):
        model = BoolDogModel.from_bnet("A, B\nB, !A")
        with self.assertRaisesRegex(ValueError, "no states"):
            model.boolean_simulation(BooleanStateSpace(model, []))


class TestAttractors(unittest.TestCase):
    """Attractors per input combination, including cycles (#43)."""

    def setUp(self):
        self.model = BoolDogModel.from_bnet(
            BooleanNetworkExamples.ABA_FEEDBACK_ESCAPE_FILE)

    @staticmethod
    def rules(state):
        """The rules of the ABA model, written out independently."""
        s = state
        return {"ABA": s["ABA"], "PYL": s["ABA"],
                "PP2C_p": int(s["PP2C_basal"] or s["ABF_nuc"]),
                "PP2C": int(s["PP2C_p"] and (not s["PYL"] or s["ABF_nuc"])),
                "SnRK2": int(not s["PP2C"]), "ABF": s["SnRK2"],
                "ABF_nuc": s["ABF"], "RD29": s["ABF_nuc"],
                "PP2C_basal": s["PP2C_basal"]}

    def test_synchronous_matches_brute_force(self):
        nodes = self.model.node_ids
        expected = set()
        for values in itertools.product([0, 1], repeat=len(nodes)):
            seen = []
            while values not in seen:
                seen.append(values)
                new = self.rules(dict(zip(nodes, values)))
                values = tuple(new[node] for node in nodes)
            expected.add(frozenset(seen[seen.index(values):]))

        attractors = self.model.attractors()
        found = [frozenset(tuple(state[node] for node in nodes)
                           for state in attractor.states.state_space)
                 for attractor in attractors]
        self.assertEqual(len(found), len(expected))
        self.assertEqual(set(found), expected)

        lengths = [a.n_states for a in attractors if a.inputs["ABA"] == 1]
        self.assertEqual(lengths, [3, 9, 8, 8])

    def test_cycle_order(self):
        """States follow each other, and the last leads to the first."""
        for attractor in self.model.attractors(fixed={"ABA": 1}):
            states = attractor.states.state_space
            for state, following in zip(states, states[1:] + states[:1]):
                self.assertEqual(self.rules(state), following)

    def test_asynchronous(self):
        attractors = self.model.attractors(update="asynchronous")
        self.assertEqual([a.n_states for a in attractors], [20, 1, 26, 16])
        for attractor in attractors:
            states = attractor.states.state_space
            for state in states:
                target = self.rules(state)
                for node in state:
                    self.assertIn({**state, node: target[node]}, states)

    def test_steady_states_agree(self):
        steady = [a.states.state_space[0] for a in self.model.attractors()
                  if a.is_steady]
        self.assertCountEqual(steady, self.model.steady_states().state_space)

    def test_fixed(self):
        attractors = self.model.attractors(fixed={"ABA": 1, "PP2C_basal": 0})
        self.assertEqual([a.n_states for a in attractors], [3, 9])
        self.assertEqual(attractors[0].inputs, {"ABA": 1, "PP2C_basal": 0})

        # knocking out ABF_nuc removes the feedback
        attractors = self.model.attractors(fixed={"ABA": 1, "ABF_nuc": 0})
        self.assertEqual([a.is_steady for a in attractors], [True, True])
        self.assertEqual(self.model.get_rule("ABF_nuc"), "ABF")

    def test_no_inputs(self):
        attractors = BoolDogModel.from_bnet("A, B\nB, !A").attractors()
        self.assertEqual([(a.inputs, a.n_states) for a in attractors],
                         [({}, 4)])

    def test_all_constant(self):
        attractors = BoolDogModel.from_bnet("A, 1\nB, !A").attractors()
        self.assertEqual([a.states.state_space for a in attractors],
                         [[{"A": 1, "B": 0}]])

    def test_too_large(self):
        """Too many states, or too many input combinations, raise."""
        with self.assertRaisesRegex(ValueError, "max_states=100.*ABA"):
            self.model.attractors(max_states=100)
        inputs = BoolDogModel.from_bnet(
            "\n".join(f"n{i}, n{i}" for i in range(40)))
        with self.assertRaisesRegex(ValueError, "max_states"):
            inputs.attractors()

    def test_mixed(self):
        '''Mixed updates have many transitions, which are limited too.'''
        def model(n):
            return BoolDogModel.from_bnet(
                "\n".join(f"N{i}, !N{i}" for i in range(n)))
        attractors = model(3).attractors(update="mixed", max_states=27)
        self.assertEqual([a.n_states for a in attractors], [8])
        with self.assertRaisesRegex(ValueError, "27 transitions"):
            model(3).attractors(update="mixed", max_states=26)
        with self.assertRaisesRegex(ValueError, "transitions"):
            model(11).attractors(update="mixed")

    def test_constants_and_unsorted_names(self):
        '''States have the right node names, with constant rules and rules
        that are not in alphabetical order.'''
        model = BoolDogModel.from_bnet("Z, I\nON, 1\nB, Z & ON\nI, I\nA, !B")
        self.assertEqual(
            [a.states.state_space[0] for a in model.attractors()],
            [{"A": 1, "B": 0, "I": 0, "ON": 1, "Z": 0},
             {"A": 0, "B": 1, "I": 1, "ON": 1, "Z": 1}])

    def test_invalid_arguments(self):
        for kwargs in ({"update": "random"}, {"fixed": {"X": 1}},
                       {"fixed": {"ABA": 0.5}}):
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                self.model.attractors(**kwargs)


if __name__ == "__main__":
    unittest.main()
