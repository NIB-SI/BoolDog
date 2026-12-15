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
            `transform_bool_to_continuous`.
        solver : callable, optional
            ODE solver with a `scipy.integrate.solve_ivp`-compatible
            signature (`fun`, `t_span`, `y0`, `events`, `args`,
            `max_step`, ...), called once per perturbation segment.
            Defaults to `scipy.integrate.solve_ivp` itself.
        max_step : float, optional
            Largest time step the solver may take. Default 0.01, which gives
            smooth curves but many time-points. Larger values (up to
            `numpy.inf`, no limit) are faster for long simulations or large
            networks.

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

            - `time`: time at which the event occurs
            - `node`: name of node which is perturbed
            - `value`:  value to which the node is set
            - `duration`: (optional) duration for which the node is fixed \
            if longer than 0, (i.e. not a point perturbation)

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
            logger.info("Status: Generating ODE system ... ")
            ode_system = self.transform_bool_to_continuous(**kwargs)
            logger.info("Status: ... done.")

        if node_events is None:
            node_events = []
        elif isinstance(node_events, dict):
            node_events=[node_events]

        if edge_events is None:
            edge_events = []

        all_results = []

        initial_state_array = parameter_to_array(initial_state, self.index)

        # 1. copy node_events to new dict
        # 2. set a duration for all node_events
        # 3. add end of each perturbation as an event
        #    (so that dx/dt of the node can be reset)
        events_d = defaultdict(lambda: defaultdict(dict))

        for node_event in node_events:

            this_time_and_node = {
                "reset": False,
                "duration": 0,
                "value": node_event["value"]
            }
            if ("duration" in node_event) and (node_event["duration"] > 0):
                this_time_and_node["duration"] = node_event["duration"]

                perturb_end = node_event['time'] + node_event["duration"]
                events_d[perturb_end][node_event['node']]["reset"] = True

            events_d[node_event['time']][
                node_event['node']] = this_time_and_node

        # add a last event to get to end of simulation i.o.t. avoid using `while True`
        # # https://stackoverflow.com/a/50703835/4996681
        events_d[t_max] = {}
        off_nodes = set()
        logger.info("Status: Start")
        for event_t in sorted(events_d.keys()):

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

            if (result.status == 0) or (current_t == t_max):
                logger.info("Status: End")
                break

            s = f"Status: Event at {current_t}:\n"

            t_min = current_t
            initial_state_array = result.y[:, -1].copy()
            for node, perturb in events_d[event_t].items():
                if perturb["reset"]:
                    # ending a perturbation (put back dx/dt of this node)
                    s += f"        {node} -> released\n"
                    off_nodes.remove(self.index[node])
                    ode_system.update(off_nodes=off_nodes)

                else:
                    # starting a perturbation
                    initial_state_array[self.index[node]] = perturb['value']

                    s += f"{node:>10} -> {perturb['value']:.2f} "\
                         f"(duration {perturb['duration']:g})\n"

                    if perturb['duration'] > 0:
                        # dt/dt of this node should be 0 for "duration"
                        off_nodes.add(self.index[node])
                        ode_system.update(off_nodes=off_nodes)
            logger.info(s)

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
        )

        return result
