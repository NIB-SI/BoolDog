'''Module containing functions to manipulate and simulate
Boolean networks. It is not intended to be used directly, but rather as a mixin
for other classes.
'''

from collections import defaultdict
from itertools import product
import re
import os
import logging
import networkx as nx
import numpy as np

from pyboolnet.interaction_graphs import primes2igraph
from pyboolnet.prime_implicants import is_constant, find_successors, find_predecessors
from pyboolnet.state_space import list_states_in_subspace
from pyboolnet.state_space import state2str
from pyboolnet.state_transition_graphs import primes2stg
from pyboolnet.trap_spaces import compute_steady_states, compute_trap_spaces
from pyboolnet.prime_implicants import find_constants, find_inputs
from pyboolnet.prime_implicants import percolate
from pyboolnet.external.bnet2primes import bnet_text2primes

from booldog.simulation_result import (BooleanAttractor,
                                       BooleanSimulationResult,
                                       BooleanStateSpace)
from booldog.classes import BoolDogNode
from booldog.utils import ensure_ndarray
from booldog.utils.decorators import validate_node_argument

logger = logging.getLogger(__name__)

UPDATE_SCHEMES = ("synchronous", "asynchronous", "mixed")
'''tuple of str : Update schemes accepted by
:py:meth:`BooleanNetworkMixin.boolean_simulation`.'''

class BooleanNetworkMixin():
    '''Class for Boolean network functions.

    This class is not intended to be used directly, but rather as a mixin.
    '''

    def get_primes(self):
        '''Compute the prime implicants of the network from its current node rules.

        Converts the network to bnet format (via :meth:`to_bnet`) and calls
        ``pyboolnet.external.bnet2primes.bnet_text2primes`` on the result.

        Returns
        -------
        primes : dict
            Prime implicants of the Boolean network.

        Raises
        ------
        ValueError
            If the underlying call to bnet2primes fails (returns ``None``),
            e.g. because the bnet text could not be parsed.
        '''

        bnet = self.to_bnet()

        primes = bnet_text2primes(bnet)

        if primes is None:
            raise ValueError("Could not convert bnet to primes.")

        return primes

    @validate_node_argument
    def get_rule(self, node_id):
        '''Get the rule for a given node.

        Parameters
        ----------
        node_id : str or BoolDogNode
            Node identifier or `BoolDogNode` object. Validated and normalised
            to its identifier by the `validate_node_argument` decorator.

        Returns
        -------
        str
            The rule for the given node.

        '''
        if node_id not in self.node_ids:
            raise ValueError(f"{node_id} is not a node in the network.")
        return self.nodes[node_id].rule

    def primes_to_matrices(self) -> tuple[np.ndarray, np.ndarray]:
        '''Represent the Boolean network as an "activation" and an
        "inhibition" matrix, derived from the sign of each edge of the
        network's interaction graph (`pyboolnet.interaction_graphs.
        primes2igraph`).

        Returns
        ----------
        act : np.array
            n * n matrix with entry m_{i, j} = 1 iff node_j activates node_i

        inh : np.array
            n * n matrix with entry m_{i, j} = 1 iff node_j inhibits node_i

        Notes
        ----------
        This only makes sense for networks whose regulatory logic can be
        interpreted as a combination of independent activators/inhibitors
        (i.e. threshold/SQUAD-style networks); it is used by
        `booldog.continuous.ode_factory.SquadODE` to build its ODE system.
        The sign of each edge is taken from the interaction graph built by
        `pyboolnet.interaction_graphs.primes2igraph`; if an edge's sign set
        contains neither 1 nor -1 a warning is logged and the edge is
        otherwise ignored.

        TODO
        ----
        these can be made sparse matrices without much effort
        see https://docs.scipy.org/doc/scipy/reference/sparse.html to
        use e.g. dok_matrix
        '''
        act_matrix = np.zeros((self.n, self.n))  # activators
        inh_matrix = np.zeros((self.n, self.n))  # inhibitors

        intgraph = primes2igraph(self.primes)
        for source, d in intgraph.adjacency():  #nx 2.x
            for target, sub_d in d.items():
                sign = next(iter(sub_d["sign"]))
                if sign == 1:
                    act_matrix[self.index[target], self.index[source]] = 1
                elif sign == -1:
                    inh_matrix[self.index[target], self.index[source]] = 1
                else:
                    logger.warning("Warning: Issue with edge: %s %s", target,
                                   source)

        return ensure_ndarray(act_matrix), ensure_ndarray(inh_matrix)

    def generate_states(self, fixed=None):
        '''Generate all possible states of the graph.

        Parameters
        ----------
        fixed : dict, optional
            A dictionary of {node: state} for nodes to be kept fixed, with
            node in `self.nodes` and state in {0, 1}. All other nodes are
            free and every combination of their values is generated. If not
            given, every node is free (i.e. all 2**n states are generated).

        Returns
        -------
        iterator
            If `fixed` is None, the cartesian product
            `itertools.product([0, 1], repeat=self.n)` of length-n 0/1
            tuples (all 2**n states, unmapped to node identifiers).
            If `fixed` is given, a generator is returned instead (see
            Yields).

        Yields
        ----------
        state : np.array
            length n array with a state of the graph, indexed by
            `self.index`; only produced when `fixed` is given.

        '''
        if fixed is None:
            # all states = cartesion product
            return product([0, 1], repeat=self.n)

        state_array = np.zeros(self.n)
        # these are the fixed points
        for node, state in fixed.items():
            state_array[self.index[node]] = state

        # generate the free points
        free_variables = list(set(self.nodes) - set(fixed.keys()))
        num_free_variables = len(free_variables)
        logger.debug("Free variables: %i", num_free_variables)
        for free_variable_state in product([0, 1], repeat=num_free_variables):

            this_state_array = state_array.copy()
            for node, state in zip(free_variables, free_variable_state):
                this_state_array[self.index[node]] = state
            yield this_state_array

    def inactivate_state(self):
        '''Build a single-state `BooleanStateSpace` with all nodes inactive
        (i.e. the all-0 state).

        Returns
        -------
        BooleanStateSpace
        '''
        return BooleanStateSpace(self, ["0" * self.n])

    def activate_state(self):
        '''Build a single-state `BooleanStateSpace` with all nodes active
        (i.e. the all-1 state).

        Returns
        -------
        BooleanStateSpace
        '''
        return BooleanStateSpace(self, ["1" * self.n])

    def boolean_simulation(self, initial_states=None, update="synchronous"):
        '''Compute a Boolean simulation (or state transition)
        from optional initial values.

        Parameters
        ----------
        initial_states : str, list, dict, callable, or BooleanStateSpace, optional
            Initial states, see Notes for format. If not given, every state
            is treated as initial (the full state transition graph is
            built).
        update : str, optional
            The update scheme: ``"synchronous"`` (default, all nodes are
            updated at the same time), ``"asynchronous"`` (one node is
            updated at a time) or ``"mixed"`` (any number of nodes are
            updated at a time).

        Returns
        -------
        BooleanSimulationResult
            The state transition graph, together with the standardised
            initial states.

        Raises
        ------
        ValueError
            If `update` is not one of the schemes above, or if
            `initial_states` is an empty `BooleanStateSpace`.

        Notes
        ----------
        This is a wrapper for pyboolnet.state_transition_graphs.primes2stg,
        and therefore takes the same argument format for initial states.

        With asynchronous and mixed updates, a state can have several
        successors, so the state transition graph can be much larger. Giving
        `initial_states` is recommended for all but small networks.

        **From pyboolnet documentation:**

        .. code-block:: text

            Either a list of states in dict or str format::

                init = ["000", "111"]
                init = ["000", {"v1":1,"v2":1,"v3":1}]

            or as a function that is called on every state and must return
            either True or False to indicate whether the state ought to be initial::

                init = lambda x: x["v1"]>=x["v2"]

            or by a subspace in which case all the states contained in it are
            initial::

                init = "--1"
                init = {"v3":1}
        '''
        if update not in UPDATE_SCHEMES:
            raise ValueError(
                f"Unknown update scheme {update!r}, "
                f"choose one of {', '.join(UPDATE_SCHEMES)}.")

        if initial_states is None:
            stg = primes2stg(self.primes, update)
        else:

            if isinstance(initial_states, BooleanStateSpace):
                if len(initial_states) == 0:
                    raise ValueError("initial_states contains no states.")
                initial_states = initial_states.state_space

            stg = primes2stg(self.primes, update, initial_states)

        return BooleanSimulationResult(
            self, stg, self.standard_states_format(initial_states),
            update=update)

    def standard_states_format(self, states):
        '''Convert a set of states, given in any of the formats accepted by
        `boolean_simulation`/`pyboolnet.state_transition_graphs.primes2stg`,
        to a plain list of state strings.

        Parameters
        ----------
        states : None, str, dict, list, or callable
            - None: returns None (no standardisation is performed).
            - a callable taking a state in dict format (`{node_id: 0/1}`)
              and returning a bool: every state of the full state space for
              which it returns True is included.
            - a str or dict subspace (e.g. ``"--1"`` or ``{"v3": 1}``): all
              states contained in that subspace are included (via
              `pyboolnet.state_space.list_states_in_subspace`).
            - otherwise (e.g. a list of str/dict states): each element is
              converted to its string representation.

        Returns
        -------
        list of str, or None
            The states in string representation, or None if `states` is
            None.

        Notes
        -----
        Mirrors the state-format handling of pyboolnet's ``primes2stg``, see
        https://github.com/hklarner/pyboolnet/blob/529860bc1185277fb2b5e0f3b36c9ba6c7b9fe2f/pyboolnet/state_transition_graphs.py#L124-L135
        '''

        if states is None:
            return None

        space = len(self.nodes) * [[0, 1]]

        # standardise the initial states
        if hasattr(states, "__call__"):
            fringe = [
                dict(zip(self.nodes, values)) for values in product(*space)
            ]
            fringe = [state2str(x) for x in fringe if states(x)]

        elif type(states) in [str, dict]:
            fringe = list_states_in_subspace(primes=self.primes,
                                             subspace=states)

        else:
            fringe = [state2str(x) for x in states]

        return fringe

    def steady_states(self, max_output=1000):
        '''Compute the steady states (fixed points) of the Boolean network.

        Parameters
        ----------
        max_output : int, optional
            Largest number of steady states to return. If there are more, a
            warning is logged. Default 1000.

        Returns
        -------
        BooleanStateSpace
            The steady states of the network. If there are none (e.g. the
            network only has cyclic attractors), the state space is empty
            (``len(...) == 0``) and a warning is logged.

        Notes
        -----
        This is a wrapper for `pyboolnet.trap_spaces.compute_steady_states`,
        which uses the Potassco ASP solver to compute steady states as a
        special case of trap spaces.

        Raises
        ------
        ValueError
            If `max_output` is less than 1.
        RuntimeError
            If the solver fails.
        '''

        if max_output < 1:
            raise ValueError("max_output should be at least 1.")

        # one more, to know whether there are more than max_output
        all_steady_states = compute_steady_states(self.primes,
                                                  max_output=max_output + 1)
        if len(all_steady_states) > max_output:
            all_steady_states = all_steady_states[:max_output]
            logger.warning(
                "The network has more than %i steady states, only %i are "
                "returned. Increase max_output to get more.",
                max_output, max_output)
        if not all_steady_states:
            # pyboolnet does not notice if the solver stops without a message.
            # Every network has a minimal trap space, so that shows whether
            # the solver works.
            if not compute_trap_spaces(self.primes, "min", max_output=1):
                raise RuntimeError(
                    "The solver of pyboolnet (clasp) failed, so the steady "
                    "states are unknown.")
            logger.warning("The network has no steady states.")
        return BooleanStateSpace(self, all_steady_states)

    def attractors(self, update="synchronous", fixed=None, max_states=2**16):
        '''Compute all attractors, steady states and cycles, for each
        combination of the network inputs.

        Parameters
        ----------
        update : str, optional
            The update scheme, see :py:meth:`boolean_simulation`. Steady
            states are the same for all schemes, cycles are not. Default
            ``"synchronous"``.
        fixed : dict, optional
            Nodes to keep fixed, as {node: 0 or 1}, e.g. to only use some of
            the input combinations. Nodes that are not inputs can also be
            fixed, e.g. for a knockout. All combinations of the other inputs
            are used.
        max_states : int, optional
            Largest number of states to explore, over all input combinations.
            Default 65536 (16 free nodes, including inputs). For ``"mixed"``
            updates, transitions are counted instead: there are up to 3**n for
            n free nodes, so the default is 10 free nodes.

        Returns
        -------
        list of BooleanAttractor
            Ordered by input combination, then by number of states. With
            pandas, ``pandas.DataFrame([vars(a) for a in model.attractors()])``
            gives a table with one row per attractor.

        Raises
        ------
        ValueError
            If `update` or `fixed` is not valid, or if more than `max_states`
            states have to be explored.

        Notes
        -----
        For each input combination, nodes that become constant are removed, and
        the full state transition graph of the others is searched for terminal
        strongly connected components. All attractors are found, but the number
        of states doubles with each node that is not constant.

        `pyboolnet.attractors.compute_attractors` can handle larger networks,
        but finds a single state of one attractor per minimal trap space, so it
        can miss attractors.
        '''
        if update not in UPDATE_SCHEMES:
            raise ValueError(
                f"Unknown update scheme {update!r}, "
                f"choose one of {', '.join(UPDATE_SCHEMES)}.")

        fixed = dict(fixed or {})
        for node, state in fixed.items():
            if node not in self.nodes:
                raise ValueError(f"{node} is not a node in the network.")
            if state not in (0, 1):
                raise ValueError(
                    f"Invalid state {state!r} for {node}, should be 0 or 1.")

        inputs = self.list_network_inputs()
        free_inputs = [node for node in inputs if node not in fixed]

        # With mixed updates, each node of a state can change or not, so the
        # number of transitions is much larger than the number of states.
        per_node, counted = (3, "transitions") if update == "mixed" else (
            2, "states")

        def check_size(n_states):
            if n_states > max_states:
                raise ValueError(
                    f"At least {n_states} {counted} have to be explored, more "
                    f"than max_states={max_states}. Fix some of the nodes "
                    f"with `fixed` (free inputs: "
                    f"{', '.join(free_inputs) or 'none'}), or increase "
                    f"`max_states`.")

        # Check the size before starting on the slow part.
        check_size(2**len(free_inputs))
        n_states = 0
        reduced = []
        for values in product([0, 1], repeat=len(free_inputs)):
            constants = {**fixed, **dict(zip(free_inputs, values))}
            primes = percolate(self.primes, add_constants=constants, copy=True)
            constants = find_constants(primes)
            free = {node: p for node, p in primes.items()
                    if node not in constants}
            n_states += per_node**len(free)
            check_size(n_states)
            reduced.append((constants, free))

        attractors = []
        for constants, free in reduced:
            # an empty network has a single, empty state
            components = [[""]]
            if free:
                stg = primes2stg(free, update)
                components = [
                    self._order_attractor(stg, component, update)
                    for component in nx.attracting_components(stg)]
                components.sort(key=lambda states: (len(states), states))

            names = sorted(free)
            for component in components:
                states = [{**constants, **dict(zip(names, map(int, state)))}
                          for state in component]
                states = [{node: state[node] for node in self.node_ids}
                          for state in states]
                attractors.append(BooleanAttractor(
                    inputs={node: constants[node] for node in inputs},
                    is_steady=len(states) == 1,
                    n_states=len(states),
                    states=BooleanStateSpace(self, states)))
        return attractors

    @staticmethod
    def _order_attractor(stg, component, update):
        '''List the states of an attractor, starting from the first in
        sorted order: along the cycle for synchronous updates, else sorted.'''
        if update != "synchronous":
            return sorted(component)
        states = [min(component)]
        while len(states) < len(component):
            states.append(next(iter(stg.successors(states[-1]))))
        return states

    @validate_node_argument
    def get_parents(self, node_id):
        '''Fetch regulators/inputs to a node.

        Parameters
        ----------
        node_id : str or BoolDogNode
            Node identifier or `BoolDogNode` object. Validated and
            normalised to its identifier by the `validate_node_argument`
            decorator.

        Returns
        ----------
        parents : list
            Sorted list of identifiers of the nodes that regulate `node_id`
            (i.e. appear in its update rule).

        Notes
        -----
        This is a wrapper for `pyboolnet.prime_implicants.find_predecessors`.
        '''
        return find_predecessors(self.primes, [node_id])

        # set([key for d in self.primes[node][0] for key in d.keys()] +\
                   # [key for d in self.primes[node][1] for key in d.keys()])

    def get_interactions(self, direction='out'):
        '''Build a nested dict of pairwise regulatory signs from the
        network's interaction graph.

        Parameters
        ----------
        direction : {'out', 'in'}, optional
            direction out: interactions[a][b] describes the edge a --> b
            (`a` regulates `b`).
            direction in: interactions[a][b] describes the edge a <-- b
            (`b` regulates `a`).
            Any other value logs a warning and returns an empty dict.

        Returns
        -------
        interactions : collections.defaultdict of dict
            interactions[a][b] = sign, where sign is 1 (activation) or -1
            (inhibition) — one of the signs from the interaction-graph edge
            (see `pyboolnet.interaction_graphs.primes2igraph`); an edge with
            both signs recorded (dual interaction) is not distinguished
            from a single-signed edge.

        Notes
        -----
        Wraps `pyboolnet.interaction_graphs.primes2igraph`. See also
        `primes_to_matrices`, which builds a similar (but dense-matrix,
        binary) representation.
        '''
        interactions = defaultdict(dict)
        intgraph = primes2igraph(self.primes)

        if direction == 'out':
            for node, d in intgraph.adjacency():  #nx 2.x
                for other_node, sub_d in d.items():
                    sign = next(iter(sub_d["sign"]))
                    interactions[node][other_node] = sign
        elif direction == 'in':
            for node, d in intgraph.adjacency():  #nx 2.x
                for other_node, sub_d in d.items():
                    sign = next(iter(sub_d["sign"]))
                    interactions[other_node][node] = sign
        else:
            logger.warning('"direction" should be "in" or "out", not "%s"',
                           direction)

        return interactions

    @validate_node_argument
    def is_constant(self, node_id):
        '''
        Whether node is a constant (i.e. its rule is a fixed 0 or 1,
        independent of any other node) in the network.

        Parameters
        ----------
        node_id : str or BoolDogNode
            Node identifier or `BoolDogNode` object. Validated and
            normalised to its identifier by the `validate_node_argument`
            decorator.

        Returns
        ----------
        constant : bool
            Whether `node_id` is a constant.

        Notes
        -----
        This is a wrapper for `pyboolnet.prime_implicants.is_constant`.

        '''

        return is_constant(self.primes, node_id)

    def list_network_inputs(self):
        '''
        List all input nodes of the network, i.e. nodes whose own value is
        their only regulator (`node, node` as a bnet rule) so that their
        value never changes under simulation.

        Returns
        ----------
        inputs : list
            Sorted list of input node identifiers.

        Notes
        -----
        This is a wrapper for `pyboolnet.prime_implicants.find_inputs`.

        '''

        inputs = find_inputs(self.primes)
        return inputs
