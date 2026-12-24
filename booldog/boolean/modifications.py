'''Module containing functions to manipulate Boolean networks.
It is not intended to be used directly, but rather as a mixin
for other classes.
'''
import copy
import logging
import re

from pyboolnet.boolean_normal_forms import primes2mindnf
from pyboolnet.external.bnet2primes import bnet_text2primes
from pyboolnet.prime_implicants import (create_variables, find_constants,
                                        find_successors, percolate,
                                        remove_variables)

from booldog.utils import ExtendedEnum
from booldog.classes import BoolDogNode, RuleInfo

logger = logging.getLogger(__name__)

def _names_in_rule(rule):
    '''Set of the node names in a rule in bnet form.'''
    return set(re.split(r"[\s!&|()]+", rule)) - {"", "0", "1"}


def _same_logic(rule, other):
    '''Whether two rules in bnet form are logically the same.'''
    if rule == other:
        return True
    names = _names_in_rule(rule) | _names_in_rule(other)
    # names that can't clash with those of the nodes
    new = {name: f"v{i}" for i, name in enumerate(sorted(names))}
    lines = [f"{name}, {name}" for name in new.values()]
    for target, text in (("rule", rule), ("other", other)):
        text = re.sub(r"[^\s!&|()]+", lambda m: new.get(m[0], m[0]), text)
        lines.append(f"{target}, {text}")
    primes = bnet_text2primes("\n".join(lines))
    return primes["rule"] == primes["other"]


def _add_annotations(info, annotations):
    '''Add references to a `BoolDogNode` or `RuleInfo`.'''
    for qualifier, ids in annotations.items():
        present = info.annotations.setdefault(qualifier, [])
        for i in [ids] if isinstance(ids, str) else ids:
            if i not in present:
                present.append(i)


def _annotate(info, annotations, notes, replace):
    '''See `annotate_rule`.'''
    if replace:
        if annotations is None:
            raise ValueError("replace=True needs annotations. Use {} to "
                             "remove all references.")
        info.annotations = {}
    _add_annotations(info, annotations or {})
    if notes is not None:
        info.notes = notes or None


def _has_own_notes(info):
    '''Whether a `RuleInfo` has notes, other than the rule itself, which
    TabularQual writes as "Level 1: ...".'''
    notes = re.sub(r"<p[^>]*>Level \d+:.*?</p>", "", info.notes or "",
                   flags=re.DOTALL)
    return bool(re.sub(r"<[^>]*>", "", notes).strip())


class ModificationTypes(ExtendedEnum):
    '''Types of modifications to the Boolean network.

    :meta private:
    '''
    ADD = "add_node"
    REMOVE = "remove_node"
    UPDATE = "update"


class Modification():
    '''Represents a single modification made (or to be made) to a Boolean
    network. Used both as the audit-trail record appended to
    `BoolDogModel.modifications` by `_track_network_modifications`, and as
    the input format accepted by `modify_network`.
    '''

    def __init__(self, modification_type, node_id, rule=None):
        self.type = modification_type
        '''ModificationTypes : the type of modification (add, remove, or update).'''
        self.node_id = node_id
        '''str or list of str : identifier(s) of the node(s) affected.'''
        self.rule = rule
        '''str or None : the rule (bnet form) associated with the modification, if any.'''

    def __repr__(self):
        return f"Modification(type={self.type}, node_id={self.node_id}, rule={self.rule})"


class BooleanNetworkModificationMixin():
    '''Mixin class to modify a Boolean network.
    This class is not intended to be used directly, but rather as a mixin.
    '''
    def _track_network_modifications(self, modification_type, node_id, rule=None):
        '''
        Append a `Modification` record to `self.modifications`, the model's
        audit trail of changes made via `add_node`/`remove_node(s)`/
        `update_node`.

        Parameters
        ----------
        modification_type : ModificationTypes
            Type of modification performed.
        node_id : str or list of str
            Identifier(s) of the node(s) affected.
        rule : str, optional
            The rule (bnet form) associated with the modification, if any.
        '''
        self.modifications.append(
            Modification(modification_type, node_id, rule=rule))

    # function to update the object attributes
    def _update_model_object(self, uncache_primes=True):
        '''Refresh the model's derived bookkeeping after a node addition,
        removal, or rule update.

        Recomputes `self.node_ids`/`self.index` (via
        `BoolDogModel._set_node_ids_and_index`) and, unless the caller has
        already updated `self.primes` in place (e.g. via
        `pyboolnet.prime_implicants.create_variables`/`remove_variables`),
        invalidates the cached primes so they are recomputed from the
        node rules the next time `primes` is accessed.

        Parameters
        ----------
        uncache_primes : bool, optional
            Whether to invalidate the primes cache (default True). Pass
            False when the primes have already been updated in place by
            the caller.
        '''

        self._set_node_ids_and_index() # Mixin function

        if uncache_primes:
            # next time primes is accessed, it will be recalculated from the rules
            self._primes_cached = False

    def modify_network(self, modifications):
        '''
        Modify the network according to the given modifications.

        Parameters
        ----------
        modifications : list of Modification
            List of `Modification` objects, applied in the order given.

        Returns
        ----------
        None
            The network is modified in place.

        Notes
        -----

        Each `Modification` object has the following attributes:

        - type : ModificationTypes
          Type of modification. One of `ModificationTypes.ADD`
          ("add_node"), `ModificationTypes.REMOVE` ("remove_node"), or
          `ModificationTypes.UPDATE` ("update").
        - node_id : str or list
          Identifier(s) of node(s) to modify.
        - rule : str or None
          Rule to define the update function of `node_id`, in bnet form.
          All nodes in `rule` need to be defined in Network.

        The modifications are applied in the order they are given, by
        dispatching each one to `add_node`, `remove_nodes`, or (for
        "update") the equivalent of `update_node`.
        A node cannot be removed if other nodes depend on it (i.e. it occurs in
        their update logic). To remove such a node, either also remove all of
        its dependants, or first update the logic rule of its dependants to
        remove dependency.

        This is a wrapper for pyboolnet.prime_implicants.create_variables and
        pyboolnet.prime_implicants.remove_variables.
        '''

        if not isinstance(modifications, list):
            raise ValueError(
                "Modifications must be a list of Modification objects.")
        if not all(isinstance(x, Modification) for x in modifications):
            raise ValueError("All modifications must be Modification objects.")

        for modification in modifications:
            match modification.type:
                case ModificationTypes.ADD:
                    self.add_node(modification.node_id, modification.rule)
                case ModificationTypes.REMOVE:
                    self.remove_nodes(modification.node_id)
                case ModificationTypes.UPDATE:
                    self.update_node(modification.node_id, modification.rule)
                case _:
                    raise ValueError(
                        f"Modification type has to be one of {', '.join(ModificationTypes.values())}, not {modification.type}."
                    )

    def remove_node(self, node_id):
        '''
        Removes `node_id` from the network. Convenience wrapper around
        `remove_nodes` for a single node.

        Parameters
        ----------
        node_id : str
            Identifier of the node to remove.

        Returns
        ----------
        None

        Notes
        -----
        A node cannot be removed if other nodes depend on it (i.e. it occurs in
        their update logic). To remove such a node, either also remove all of
        its dependants, or first update the logic rule of its dependants to
        remove dependency.

        This is a wrapper for pyboolnet.prime_implicants.remove_variables.
        '''

        self.remove_nodes(node_id)

    def _test_node_removabilty(self, node_ids):
        '''Check that removing all of `node_ids` from the network at once is
        valid, i.e. that no node outside `node_ids` depends on (is a
        successor of) any node in `node_ids`.

        Parameters
        ----------
        node_ids : list of str
            Identifiers of the nodes to be removed together.

        Returns
        -------
        None

        Raises
        ------
        ValueError
            If any node in `node_ids` has a dependant (successor, via
            `pyboolnet.prime_implicants.find_successors`) that is not
            itself also being removed. The message lists, for each such
            node, which of its dependants block the removal.
        '''

        hit = {
            node_id: [
                x for x in find_successors(primes=self.primes, sources=[node_id])
                if x not in node_ids
            ]
            for node_id in node_ids
        }
        s = ''
        for node_id in hit:
            if hit[node_id]:  # if there are dependants
                s += f'Cannot remove a node that has dependents. To remove '\
                f'"{node_id}", you need to remove its dependants as well, or '\
                f'remove their dependency on "{node_id}" by updating their rules. '\
                f'Dependent(s) for "{node_id}" are: {", ".join(hit[node_id])}.\n'
                # TODO example

        if s:
            raise ValueError(s)

    def remove_nodes(self, node_ids):
        '''
        Removes all nodes in `node_ids` from the network.

        Parameters
        ----------
        node_ids : str or list of str
            Identifier, or list of identifiers, of nodes to remove. A
            single string is treated as one node identifier.

        Returns
        ----------
        None

        Raises
        ------
        ValueError
            If any of `node_ids` is not present in the network, or if
            removing all of `node_ids` together would leave a dependant
            node whose rule still refers to a removed node (see
            `_test_node_removabilty`).

        Notes
        -----
        A node cannot be removed if other nodes depend on it (i.e. it occurs in
        their update logic). To remove such a node, either also remove all of
        its dependants, or first update the logic rule of its dependants to
        remove dependency.

        This is a wrapper for pyboolnet.prime_implicants.remove_variables.
        '''
        if isinstance(node_ids, str):
            node_ids = [node_ids]

        if not all(node_id in self.node_ids for node_id in node_ids):
            raise ValueError(
                f"All nodes to remove must be present in the network. Nodes not found: {', '.join([node_id for node_id in node_ids if node_id not in self.node_ids])}."
            )

        self._test_node_removabilty(node_ids)

        remove_variables(self.primes, node_ids)

        # remove the node from the model
        for node_id in node_ids:
            del self.nodes[node_id]
        self._update_model_object(uncache_primes=False) # remove_variables already updated primes

        self._track_network_modifications(ModificationTypes.REMOVE, node_ids)

    def add_node(self, node_id, rule, name=None):
        '''
        Add a new node to Network.

        Parameters
        ----------
        node_id : str
            Identifier of the new node. Must not already be present in
            the network.
        rule : str
            Rule to define update of `node_id`, in bnet form. All nodes in
            `rule` need to be defined in Network.
        name : str, optional
            Name of the new node. Defaults to `node_id`.

        Returns
        ----------
        None

        Raises
        ------
        ValueError
            If `node_id` is already present in the network.

        Notes
        -----
        This is a wrapper for pyboolnet.prime_implicants.create_variables.
        '''
        if node_id in self.nodes:
            raise ValueError(f"{node_id} is already present in Network.")

        self.nodes[node_id] = BoolDogNode(identifier=node_id, rule=rule,
                                          name=name)

        create_variables(self.primes, {node_id: rule})

        self._update_model_object(uncache_primes=False) # create_variables already updated primes

        self._track_network_modifications(ModificationTypes.ADD, node_id, rule=rule)



    def update_node(self,
                    node_id,
                    rule,
                    modification_type=ModificationTypes.UPDATE,
                    annotations=None):
        '''
        Update (overwrite) the logic rule defining the update of `node_id`.
        `node_id` must already exist in the network; use `add_node` to add
        a new node instead.

        Parameters
        ----------
        node_id : str
            Identifier of the (existing) node whose rule is to be updated.
        rule : str
            New rule to define update of `node_id`, in bnet form. All nodes
            in `rule` need to be defined in Network.
        modification_type : ModificationTypes, optional
            The modification type recorded in the audit trail
            (`self.modifications`) for this change. Defaults to
            `ModificationTypes.UPDATE`.
        annotations : dict, optional
            References for the new rule, as {qualifier: [identifier, ...]},
            e.g. ``{"isDescribedBy": ["pubmed:123"]}``.

        Returns
        ----------
        None

        Raises
        ------
        ValueError
            If `node_id` is not already present in the network.

        Notes
        -----
        If `rule` is identical to the node's current rule, a warning is
        logged and no update (and no audit-trail entry) is made.

        If the old rule has metadata (`BoolDogNode.rule_info`) and the new one
        is logically different, the original rule and its annotations are kept
        there as such, and are written as such by `to_sbmlqual`. Changing the
        rule back to the original one undoes this.

        A warning is logged if there are references or notes to check, unless
        `annotations` are given. Use `annotate_rule` to correct them.

        This is a wrapper for pyboolnet.prime_implicants.create_variables.
        '''
        if self._change_rule(node_id, rule, modification_type, annotations):
            self._warn_rule_metadata([node_id])

    def _change_rule(self, node_id, rule,
                     modification_type=ModificationTypes.UPDATE,
                     annotations=None):
        '''Does the work of `update_node`, without the warning about metadata.

        Returns
        -------
        bool
            Whether the user should check the metadata of the rule.
        '''
        if node_id not in self.nodes:
            raise ValueError(f"{node_id} is not present in Network. To add a new node, use add_node().")

        if self.nodes[node_id].rule == rule:
            if annotations:
                self._update_rule_info(self.nodes[node_id], rule, annotations)
                return False
            logger.warning("Rule for node '%s' is already '%s'. No update performed.", node_id, rule)
            return False

        create_variables(self.primes, {node_id: rule})

        check = self._update_rule_info(self.nodes[node_id], rule, annotations)
        self.nodes[node_id].rule = rule

        self._update_model_object(uncache_primes=False) # create_variables already updated primes

        self._track_network_modifications(modification_type, node_id, rule=rule)

        return check

    def _warn_rule_metadata(self, node_ids=None):
        '''Warn that the metadata of changed rules should be checked.

        Parameters
        ----------
        node_ids : list of str, optional
            The nodes with a changed rule. By default all that still have to
            be checked, if any.
        '''
        if node_ids is None:
            node_ids = [
                node_id for node_id, node in self.nodes.items()
                if node.rule_info and node.rule_info.needs_check
                and not node.rule_info.annotations]
            if not node_ids:
                return
        lines = []
        for node_id in node_ids:
            info = self.nodes[node_id].rule_info
            parts = [f"{qualifier} {', '.join(ids)}"
                     for qualifier, ids in info.original_annotations.items()]
            if _has_own_notes(info):
                parts.append("notes")
            lines.append(f"  {node_id}: {'; '.join(parts)}")
        if len(lines) > 10:
            lines[10:] = [f"  and {len(lines) - 10} more"]
        logger.warning(
            "Check the metadata of changed rules. It was written for the "
            "original rule, and may be wrong for the new one:\n%s\n"
            "The references are now in rule_info.original_annotations. Add "
            "those that are right for the new rule, and correct the notes, "
            "with annotate_rule(node, annotations={...}, notes=...). If there "
            "is nothing to add, use annotate_rule(node).",
            "\n".join(lines))

    @staticmethod
    def _update_rule_info(node, rule, annotations=None):
        '''Update `node.rule_info` for a new rule, before the rule is changed.

        Parameters
        ----------
        node : BoolDogNode
            The node, with its old rule.
        rule : str
            The new rule.
        annotations : dict, optional
            References for the new rule.

        Returns
        -------
        bool
            Whether there is metadata of the original rule to check. Not if
            `annotations` are given.
        '''
        info = node.rule_info
        if info is None:
            if annotations:
                node.rule_info = info = RuleInfo()
                _add_annotations(info, annotations)
            return False

        changed = not _same_logic(node.rule, rule)
        if changed:
            if not info.modified:
                info.original_rule = node.rule
                info.original_annotations = info.annotations
                info.annotations = {}
            elif _same_logic(info.original_rule, rule):
                info.annotations = info.original_annotations
                info.original_annotations = {}
                info.original_rule = None
            elif info.annotations:
                logger.warning(
                    "Removed the annotations that were given for the previous "
                    "rule of %s.", node.identifier)
                info.annotations = {}
            info.change = None

            info.needs_check = info.modified and bool(
                info.original_annotations or _has_own_notes(info))

        if annotations:
            _add_annotations(info, annotations)
            info.needs_check = False

        return changed and info.needs_check

    def annotate_node(self, node_id, annotations=None, notes=None,
                      replace=False):
        '''Add references to a node, or change its notes. These describe the
        node itself, see `annotate_rule` for its rule.

        Parameters
        ----------
        node_id : str
            Identifier of the node.
        annotations : dict, optional
            References to add, as {qualifier: [identifier, ...]}, e.g.
            ``{"is": ["uniprot:P49597"]}``.
        notes : str, optional
            New notes, instead of the present ones. ``""`` removes them.
        replace : bool, optional
            Replace all present references with `annotations`, instead of
            adding to them. Default False.

        Raises
        ------
        ValueError
            If `node_id` is not in the network.
        '''
        if node_id not in self.nodes:
            raise ValueError(f"{node_id} is not present in Network.")
        _annotate(self.nodes[node_id], annotations, notes, replace)

    def annotate_rule(self, node_id, annotations=None, notes=None,
                      replace=False):
        '''Add references to the rule of a node, or change its notes, without
        changing the rule.

        If the rule was changed before, this also marks its metadata as
        checked, so that there is no warning in `to_sbmlqual`. With only
        `node_id`, it does nothing else.

        Parameters
        ----------
        node_id : str
            Identifier of the node.
        annotations : dict, optional
            References to add, as {qualifier: [identifier, ...]}, e.g.
            ``{"isDescribedBy": ["pubmed:123"]}``.
        notes : str, optional
            New notes, instead of the present ones. ``""`` removes them.
        replace : bool, optional
            Replace all present references with `annotations`, instead of
            adding to them. The references of the original rule, if it was
            changed, are kept. Default False.

        Raises
        ------
        ValueError
            If `node_id` is not in the network, or is an input, which has no
            rule.
        '''
        if node_id not in self.nodes:
            raise ValueError(f"{node_id} is not present in Network.")
        node = self.nodes[node_id]
        if node.rule_info is None:
            if node.rule.strip() == node_id:
                raise ValueError(f"{node_id} is an input and has no rule. Use "
                                 "annotate_node for the node itself.")
            node.rule_info = RuleInfo()
        _annotate(node.rule_info, annotations, notes, replace)
        node.rule_info.needs_check = False

    def find_by_annotation(self, identifier):
        '''Find nodes by a reference in the annotations of the node or its
        rule.

        Parameters
        ----------
        identifier : str
            The full identifier, or the last part of it, e.g.
            ``"https://identifiers.org/pubmed:123"``, ``"pubmed:123"`` or
            ``"123"``.

        Returns
        -------
        dict of str to list of str
            For each node with this reference, where it was found:
            ``"node"``, ``"rule"`` and/or ``"original rule"``.
        '''
        def has(annotations):
            return any(
                i == identifier or i.endswith(("/" + identifier, ":" + identifier))
                for ids in annotations.values() for i in ids)

        found = {}
        for node_id, node in self.nodes.items():
            info = node.rule_info or RuleInfo()
            where = [name for name, annotations in (
                ("node", node.annotations), ("rule", info.annotations),
                ("original rule", info.original_annotations))
                     if has(annotations)]
            if where:
                found[node_id] = where
        return found

    def fix_nodes(self, values, simplify=True, remove=False):
        '''
        Fix nodes to constant values, e.g. an input that is always on, or a
        knockout, and simplify the rules that depend on them.

        Parameters
        ----------
        values : dict
            The value of each node to fix, as {node identifier: 0 or 1}.
        simplify : bool, optional
            Put the constants into the rules that use them, simplify those,
            and repeat this for nodes that become constant as a result. This
            includes constants that were already in the model. Default True.
        remove : bool, optional
            Remove all constant nodes after simplifying. Default False.

        Returns
        -------
        BoolDogModel
            A new model, this one is not changed. Each change is recorded in
            its `modifications`.

        Raises
        ------
        ValueError
            If a node is not in the network, a value is not 0 or 1, `remove`
            is used without `simplify`, or no nodes would be left.

        Notes
        -----
        Simplifying does not change the attractors. It does change how they
        are reached: nodes that become constant have their value from the
        start, instead of some time after the fixed nodes. In continuous
        simulations with the ``"hillcube"`` transform, which is not
        normalised, it also changes the values at the end.

        Simplified rules are minimal disjunctive normal forms. Rules that do
        not depend on a constant are kept as they are.
        '''
        unknown = [str(node) for node in values if node not in self.nodes]
        if unknown:
            raise ValueError(
                f"Nodes to fix must be in the network. Not found: "
                f"{', '.join(unknown)}.")
        for node_id, value in values.items():
            if value not in (0, 1):
                raise ValueError(
                    f"Invalid value {value!r} for {node_id}, should be 0 or 1.")
        if remove and not simplify:
            raise ValueError("Constant nodes can only be removed from the "
                             "rules of other nodes with simplify=True.")

        model = copy.deepcopy(self)
        rules = {node_id: str(int(value)) for node_id, value in values.items()}
        if simplify:
            before = self.primes
            after = percolate(before,
                              add_constants={node_id: int(value)
                                             for node_id, value in values.items()},
                              copy=True)
            constants = set(find_constants(after))

            def uses_constant(node_id):
                # Also by name only, e.g. B in "A | A & B".
                return after[node_id] != before[node_id] or constants.intersection(
                    _names_in_rule(self.nodes[node_id].rule))

            rules.update(primes2mindnf(
                {node_id: after[node_id] for node_id in self.nodes
                 if node_id not in values and uses_constant(node_id)}))

        check = []
        for node_id, rule in rules.items():
            if model.nodes[node_id].rule != rule:
                logger.info("Rule of %s: '%s' -> '%s'", node_id,
                            model.nodes[node_id].rule, rule)
                if model._change_rule(node_id, rule):
                    check.append(node_id)
                info = model.nodes[node_id].rule_info
                if info is not None and info.modified:
                    info.change = "fixed nodes: " + ", ".join(
                        f"{node}={int(value)}" for node, value in values.items())

        if remove:
            constants = sorted(find_constants(model.primes))
            if len(constants) == len(model):
                raise ValueError("All nodes are constant, so no nodes would "
                                 "be left.")
            if constants:
                logger.info("Removed constant nodes: %s", ", ".join(constants))
                model.remove_nodes(constants)

        check = [node_id for node_id in check if node_id in model.nodes]
        if check:
            model._warn_rule_metadata(check)

        return model
