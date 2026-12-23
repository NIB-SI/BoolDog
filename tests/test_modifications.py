"""
Test changing a model (booldog.boolean.modifications).
"""
import itertools
import random
import unittest

from booldog import BoolDogModel


def _evaluate(model, state):
    """Next state, for synchronous updates, from the text of the rules."""
    values = {node: bool(value) for node, value in state.items()}
    return {
        node_id: int(eval(node.rule.replace("!", " not ").replace("&", " and ")
                          .replace("|", " or "), {}, values))
        for node_id, node in model.nodes.items()}


def _cycles(model, fixed=None):
    """Synchronous attractors by brute force, as sets of states."""
    fixed = fixed or {}
    attractors = set()
    for values in itertools.product([0, 1], repeat=len(model)):
        state = {**dict(zip(model.node_ids, values)), **fixed}
        for _ in range(2**len(model)):
            state = {**_evaluate(model, state), **fixed}
        cycle, start = [], state
        while not cycle or state != start:
            cycle.append(tuple(state[node] for node in model.node_ids))
            state = {**_evaluate(model, state), **fixed}
        attractors.add(frozenset(cycle))
    return attractors


class TestFixNodes(unittest.TestCase):

    BNET = "A, A\nB, A & C\nC, C\nD, B | !A\nE, !D\nF, E | F & C"

    def setUp(self):
        self.model = BoolDogModel.from_bnet(self.BNET)

    def rules(self, model):
        return {node_id: node.rule for node_id, node in model.nodes.items()}

    def test_simplify(self):
        """Constants are passed on, other rules are not rewritten."""
        fixed = self.model.fix_nodes({"A": 1})
        self.assertEqual(self.rules(fixed), {
            "A": "1", "B": "C", "C": "C", "D": "B", "E": "!D",
            "F": "E | F & C"})

    def test_several_steps(self):
        """A off -> B off and D on -> E off -> F only depends on itself."""
        fixed = self.model.fix_nodes({"A": 0})
        self.assertEqual({k: self.rules(fixed)[k] for k in "ABDE"},
                         {"A": "0", "B": "0", "D": "1", "E": "0"})
        self.assertEqual(self.model.fix_nodes({"A": 0, "C": 0}).get_rule("F"),
                         "0")

    def test_original_is_unchanged(self):
        before = self.rules(self.model)
        primes = str(self.model.primes)
        fixed = self.model.fix_nodes({"A": 0}, remove=True)
        self.assertEqual(self.rules(self.model), before)
        self.assertEqual(str(self.model.primes), primes)
        self.assertEqual(self.model.modifications, [])
        self.assertEqual(self.model.node_ids, tuple("ABCDEF"))
        self.assertEqual(fixed.node_ids, ("C", "F"))
        self.assertEqual(fixed.index, {"C": 0, "F": 1})

    def test_without_simplify(self):
        fixed = self.model.fix_nodes({"D": 1}, simplify=False)
        self.assertEqual(self.rules(fixed),
                         {**self.rules(self.model), "D": "1"})

    def test_existing_constants(self):
        """Constants that are already in the model are used too."""
        model = BoolDogModel.from_bnet("ON, 1\nA, A\nB, A & ON\nC, ON | A")
        self.assertEqual(self.rules(model.fix_nodes({})),
                         {"ON": "1", "A": "A", "B": "A", "C": "1"})
        self.assertEqual(self.rules(model.fix_nodes({}, remove=True)),
                         {"A": "A", "B": "A"})

    def test_constant_without_effect(self):
        """A constant that is in a rule, but has no effect on it."""
        model = BoolDogModel.from_bnet("A, A | A & B\nB, B")
        fixed = model.fix_nodes({"B": 0}, remove=True)
        self.assertEqual(self.rules(fixed), {"A": "A"})

    def test_modifications(self):
        fixed = self.model.fix_nodes({"A": 1}, remove=True)
        self.assertEqual(
            [(m.type.value, m.node_id, m.rule) for m in fixed.modifications],
            [("update", "A", "1"), ("update", "B", "C"), ("update", "D", "B"),
             ("remove_node", ["A"], None)])

    def test_invalid(self):
        for values, kwargs, message in (
                ({"X": 1}, {}, "Not found: X"),
                ({"A": 2}, {}, "Invalid value 2 for A"),
                ({"A": 1}, {"simplify": False, "remove": True}, "simplify"),
                ({"A": 1, "C": 1}, {"remove": True}, "All nodes")):
            with self.subTest(values=values):
                with self.assertRaisesRegex(ValueError, message):
                    BoolDogModel.from_bnet("A, A\nC, C\nD, A").fix_nodes(
                        values, **kwargs)
        self.assertEqual(self.model.fix_nodes({"A": True}).get_rule("A"), "1")

    def test_same_attractors_as_brute_force(self):
        """On random models, the simplified model has the same attractors as
        the original with the nodes held, with and without removing nodes."""
        rng = random.Random(39)
        for _ in range(40):
            n = rng.randint(2, 5)
            names = [f"N{i}" for i in range(n)]
            lines = []
            for name in names:
                terms = [" & ".join(rng.choice(["", "!"]) + x
                                    for x in rng.sample(names, rng.randint(1, min(3, n))))
                         for _ in range(rng.randint(1, 3))]
                lines.append(f"{name}, " + " | ".join(f"({t})" for t in terms))
            model = BoolDogModel.from_bnet("\n".join(lines))
            fixed = {name: rng.randint(0, 1)
                     for name in rng.sample(names, rng.randint(1, n - 1))}
            with self.subTest(rules=lines, fixed=fixed):
                expected = _cycles(model, fixed)
                self.assertEqual(_cycles(model.fix_nodes(fixed)), expected)
                try:
                    small = model.fix_nodes(fixed, remove=True)
                except ValueError:
                    self.assertEqual(len(expected), 1)
                    continue
                keep = [model.index[node] for node in small.node_ids]
                self.assertEqual(
                    _cycles(small),
                    {frozenset(tuple(state[i] for i in keep) for state in cycle)
                     for cycle in expected})


if __name__ == "__main__":
    unittest.main()
