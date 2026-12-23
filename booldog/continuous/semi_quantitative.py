'''Continuous / semi-quantitative simulation of Boolean networks via ODEs.

Provides :py:class:`ContinuousMixin`, the mixin used by
:py:class:`booldog.BoolDogModel` to convert Boolean rules into an ODE
system (`transform_bool_to_continuous`) and to run time-course
simulations of it, including timed node perturbations
(`continuous_simulation`). The actual ODE construction is delegated to
:py:func:`booldog.continuous.ode_factory.ode_factory`.
'''

import logging

from scipy.integrate import solve_ivp
from collections import defaultdict
import numpy as np

from booldog.simulation_result import ContinuousSimulationResult
from booldog.utils import parameter_to_array
from .ode_factory import ode_factory

logger = logging.getLogger(__name__)


class ContinuousMixin:
    '''Mixin providing continuous/semi-quantitative simulation methods.

    Mixed into :py:class:`booldog.BoolDogModel`; not intended to be
    used directly.
    '''


    def transform_bool_to_continuous(self,
                                     transform="normalisedhillcube",
                                     **kwargs):
        '''Build an ODE system from this Boolean network.

        A thin wrapper around
        :py:func:`booldog.continuous.ode_factory.ode_factory` that
        passes `self` (this `BoolDogModel` instance) through as the
        network to convert. The returned ODE object keeps a reference
        to `self` (as `ODE.boolean_network`) rather than copying it.

        Parameters
        ----------
        transform : str, optional
            One of the accepted transforms (case-insensitive). See
            `booldog.continuous.ode_factory.transforms` for options.
            Defaults to ``'normalisedhillcube'``.

        Other Parameters
        ----------------
        **kwargs
            Additional keyword arguments passed to the selected ODE
            class's constructor; see
            `booldog.continuous.ode_factory.ode_factory` for the
            per-transform options.

        Returns
        -------
        ode_system : booldog.continuous.ode_factory.ODE
            The constructed ODE system - a
            `booldog.continuous.ode_factory.BooleCubeODE` or
            `booldog.continuous.ode_factory.SquadODE` instance,
            depending on `transform`.
        '''
        ode_system = ode_factory(self, transform, **kwargs)
        return ode_system

    def continuous_simulation(self,
                              node_events=None,
                              edge_events=None,
                              t_min=0,
                              t_max=30,
                              initial_state=0,
                              ode_system=None,
                              solver=solve_ivp,
                              max_step=0.01,
                              **kwargs):
        '''Run continuous semi-quantitative simulation.

        Parameters
        ----------
        node_events :  None, dict, or list of dict, optional
            List of node events with a dictionary defining each event.
            A single event may be passed as a bare dict instead of a
            one-element list. See :ref:`Notes <tagnotesne>` for
            description of event definitions.
        edge_events :  None or list of dict, optional
            Disrupt connections. Not implemented yet: a non-empty value
            raises `NotImplementedError`.
        t_min, t_max : float, optional
            Interval of integration, simulation starts with `t=t_min` and
            integrates until it reaches `t=t_max`.
        initial_state : float, int, array, dict, str or BooleanStateSpace, optional
            Initial state of nodes. See :ref:`Notes <tagnotesis>` for
            description of format.
        ode_system : None or booldog.continuous.ode_factory.ODE, optional
            If none, the ODE is created with
            `transform_bool_to_continuous`. An `ode_system` can be reused for
            several simulations: nodes held by `node_events` are released
            when the simulation ends. Nodes held with `ode_system.update`
            stay constant, except when set by an event.
        solver : callable, optional
            ODE solver with a `scipy.integrate.solve_ivp`-compatible
            signature (`fun`, `t_span`, `y0`, `events`, `args`,
            `max_step`, ...), called once per perturbation segment.
            Defaults to `scipy.integrate.solve_ivp` itself.
        max_step : float, optional
            Largest time step the solver may take. Default 0.01, which gives
            smooth curves but many time-points. Larger values are faster for
            long simulations or large networks, but should be at most about
            a tenth of the shortest life-time (`tau`) to be accurate. With no
            limit (`numpy.inf`), use a solver with stricter tolerances, e.g.
            ``functools.partial(solve_ivp, rtol=1e-8, atol=1e-11)``. See
            ``benchmarks/README.md`` for a comparison.

        Other Parameters
        ----------------
        **kwargs
            If ode_system is None, additional keyword arguments are
            passed to `transform_bool_to_continuous` (and from there to
            the selected ODE class's constructor; see
            `booldog.continuous.ode_factory.ode_factory` for the
            per-transform options).

        Returns
        -------
        result : booldog.simulation_result.continuous_result.ContinuousSimulationResult
            Container for the simulation output, with (among others)
            attributes:

            - `t` : ndarray, shape (n_time_points,) - combined
              time-points across all perturbation segments.
            - `y` : ndarray, shape (n_time_points, n_nodes) - state
              values at each time-point in `t`.
            - `ode_system` : the `booldog.continuous.ode_factory.ODE`
              instance used for the simulation.
            - `node_events`, `edge_events` : the events passed in.

            See `ContinuousSimulationResult` for its `plot` and `export`
            methods.

        Notes
        -----

        .. _tagnotesne:

        Format of the `node_events` parameter
            The node events are passed as a list of dictionaries defining each
            event. Dictionary keys are:

            - `time`: time at which the event occurs, not before `t_min`
            - `node`: name of node which is perturbed
            - `value`:  value to which the node is set
            - `duration`: (optional) duration for which the node is fixed \
            if longer than 0, (i.e. not a point perturbation)

            If a node is perturbed with a duration while it is already
            fixed, the most recent perturbation replaces the earlier one,
            and the node is released when the most recent one ends. A point
            perturbation of a fixed node changes its value, but not when it
            is released. If several events perturb the same node at the same
            time, the last one listed is used.

            Example - at timepoint 10, node X is set to 0.25 for 5 time-steps.
            and at timepoint 12, node Y and X are set to 1 for 0
            timesteps::

                node_events = [
                    {'time':10, 'node':'X', 'value':.25, 'duration':5},
                    {'time':12, 'node':'Y', 'value':1},
                    {'time':12, 'node':'X', 'value':1}
                ]

        .. _tagnotesis:

        Format of the `initial_state` parameter
            If the initial state is an int or float, the value is assigned for
            all variables. Otherwise the parameter argument should be a dict
            with keys as node names and values for their initial state. In
            this case, if the initial state is not defined for all nodes, a
            `default` key with the default value should also be present in the
            dict. A single Boolean state can be given as a string (e.g.
            ``"0101"``, in the order of `node_ids`) or as a
            `BooleanStateSpace` containing one state.

        Todo
        ----

        - describe export format.

        '''

        if edge_events:
            raise NotImplementedError("edge_events are not implemented yet.")

        if ode_system is None:
            # fetch the system of eqn
            logger.debug("Status: Generating ODE system ... ")
            ode_system = self.transform_bool_to_continuous(**kwargs)
            logger.debug("Status: ... done.")

        if node_events is None:
            node_events = []
        elif isinstance(node_events, dict):
            node_events=[node_events]

        if edge_events is None:
            edge_events = []

        all_results = []

        initial_state_array = parameter_to_array(initial_state, self.index)

        # Per time-point: the perturbations starting (node -> event number)
        # and the event numbers of the perturbations ending.
        events_d = defaultdict(lambda: {"start": {}, "end": []})

        for i, node_event in enumerate(node_events):
            # the solver would never reach it, nor any later event
            if node_event["time"] < t_min:
                raise ValueError(
                    f"The event for node {node_event['node']} at time "
                    f"{node_event['time']} is before the start of the "
                    f"simulation (t_min={t_min}).")
            events_d[node_event["time"]]["start"][node_event["node"]] = i
            if node_event.get("duration", 0) > 0:
                perturb_end = node_event["time"] + node_event["duration"]
                events_d[perturb_end]["end"].append(i)

        # add a last event to get to end of simulation i.o.t. avoid using `while True`
        # # https://stackoverflow.com/a/50703835/4996681
        events_d[t_max] = {"start": {}, "end": []}

        # nodes currently held constant -> number of the event holding them
        held = {}
        # time of the last event that was applied
        last_event_t = None
        # nodes that were already held constant in the ODE system
        always_held = set(ode_system.off_nodes)
        logger.debug("Status: Start")
        try:
            for event_t in sorted(events_d.keys()):

                # Times that should be equal can differ by a rounding error (e.g.
                # 0.1 + 0.2 and 0.3). The solver would step over such an event, so
                # apply it without integrating.
                if not (all_results and np.isclose(event_t, t_min, rtol=1e-12,
                                                   atol=1e-12)):
                    result = solver(
                        fun=ode_system.dxdt,
                        t_span=(t_min, t_max),
                        y0=initial_state_array,
                        events=ode_system.event_function,
                        args=(event_t, ),
                        max_step=max_step,
                    )

                    all_results.append(result)
                    current_t = result.t[-1]

                    if result.status == 0 or np.isclose(
                            current_t, t_max, rtol=1e-12, atol=1e-12):
                        logger.debug("Status: End")
                        break

                    t_min = current_t
                    initial_state_array = result.y[:, -1].copy()

                s = f"Status: Event at {t_min}:\n"

                previously_held = set(held)

                # End perturbations first, so that a new one can start on the same
                # node. Skip those that were replaced by a more recent one.
                for i in events_d[event_t]["end"]:
                    node = node_events[i]["node"]
                    if held.get(node) == i:
                        del held[node]
                        last_event_t = event_t
                        s += f"        {node} -> released\n"

                for node, i in events_d[event_t]["start"].items():
                    value = node_events[i]["value"]
                    duration = node_events[i].get("duration", 0)
                    initial_state_array[self.index[node]] = value
                    last_event_t = event_t
                    if duration > 0:
                        held[node] = i
                    s += f"{node:>10} -> {value:.2f} (duration {duration:g})\n"

                if set(held) != previously_held:
                    # dx/dt of held nodes is 0
                    ode_system.update(
                        off_nodes=always_held | {self.index[node]
                                                 for node in held})
                logger.debug(s)

            combined_t = np.concatenate([result.t for result in all_results])
            combined_y = np.concatenate([result.y for result in all_results],
                                        axis=1).T

            result = ContinuousSimulationResult(
                self,
                combined_t,
                combined_y,
                ode_system,
                node_events=node_events,
                edge_events=edge_events,
                last_event_t=last_event_t,
            )

        finally:
            # Release nodes that are still held, so that the ODE system can be
            # reused.
            if ode_system.off_nodes != always_held:
                ode_system.update(off_nodes=always_held)

        return result
