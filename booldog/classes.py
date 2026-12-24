'''Plain dataclasses used throughout `booldog`: `BoolDogNode` (a single node's
identifier/name/rule and metadata), `RuleInfo` (metadata of a rule) and
`BoolDogModelInfo` (model metadata). A
`booldog.network.BoolDogModel` network is fundamentally a dict of
`BoolDogNode` objects, keyed by identifier.
'''

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

@dataclass
class RuleInfo():
    '''Where the rule of a node comes from. In SBML-qual, this is the metadata
    of the transition.

    If the rule is changed, `annotations` move to `original_annotations`, since
    they describe the original rule and not the new one.'''

    annotations: Dict[str, List[str]] = field(default_factory=dict)
    '''References that describe the rule, as {qualifier: [identifier, ...]},
    e.g. ``{"isDescribedBy": ["https://identifiers.org/pubmed:123"]}``.
    Qualifiers are from bqbiol, or start with ``"bqmodel:"``.'''
    notes: Optional[str] = None
    '''Notes, as plain text or as in the SBML file (XHTML).'''
    transition_id: Optional[str] = None
    '''The identifier of the SBML-qual transition.'''
    name: Optional[str] = None
    '''The name of the SBML-qual transition.'''
    original_rule: Optional[str] = None
    '''The rule before it was changed. None if it was not changed.'''
    original_annotations: Dict[str, List[str]] = field(default_factory=dict)
    '''The `annotations` of the original rule.'''
    change: Optional[str] = None
    '''How the rule was changed, if known, e.g. ``"fixed nodes: A=1"``.'''
    needs_check: bool = False
    '''Whether the rule was changed, and the user has not yet checked which
    metadata is right for the new rule. See `BoolDogModel.annotate_rule`.'''
    sbml: dict = field(default_factory=dict, repr=False)
    '''Other parts of the SBML element, to write them back unchanged.'''

    @property
    def modified(self):
        '''bool : whether the rule differs from the original one.'''
        return self.original_rule is not None


@dataclass
class BoolDogNode():
    '''A dataclass to represent a node in a Boolean network.'''
    identifier: str
    '''The identifier of the node.'''
    rule: str
    '''The Boolean rule of the node in Bnet format.'''

    # optional attributes
    name: Optional[str] = None
    '''The (optional) name of the node. Defaults to `identifier` if not given.'''
    annotations: Dict[str, List[str]] = field(default_factory=dict)
    '''References that describe the node (not its rule), as
    {qualifier: [identifier, ...]}, see `RuleInfo.annotations`.'''
    notes: Optional[str] = None
    '''Notes on the node, as plain text or as in the SBML file (XHTML).'''
    compartment: Optional[str] = None
    '''The identifier of the compartment.'''
    initial_level: Optional[int] = None
    '''The initial level in the SBML file. Not used in simulations.'''
    max_level: Optional[int] = None
    '''The maximum level in the SBML file.'''
    rule_info: Optional[RuleInfo] = None
    '''Where the rule comes from, or None if that is not known.'''
    sbml: dict = field(default_factory=dict, repr=False)
    '''Other parts of the SBML element, to write them back unchanged.'''

    def __post_init__(self):
        '''Default `name` to `identifier` if `name` was not given (falsy).'''
        if not self.name:
            self.name = self.identifier

    def __repr__(self):
        '''String representation showing the node's name and rule.'''
        return f"BoolDogNode(name='{self.name}', rule='{self.rule}')"


@dataclass
class BoolDogModelInfo():
    '''A dataclass to represent metadata about a Boolean network model.'''

    identifier: Optional[str] = None
    '''The identifier of the model. Defaults to "BoolDogModel" if not given
    (falsy). Set to the model's own id by some readers (e.g. the SBML-qual
    reader sets this to the SBML model id); used e.g. to title Cytoscape
    exports.'''
    source: Optional[str] = None
    '''The source of the model (e.g., file name, database, etc.).'''
    source_format: Optional[str] = None
    '''The exchange format the model was read from (e.g. "bnet", "primes",
    "sbml-qual"), as recorded by the corresponding `booldog.io` reader.'''
    notes: Optional[str] = None
    '''Notes about the model, as plain text or as in the SBML file (XHTML).'''
    name: Optional[str] = None
    '''The name of the model.'''
    annotations: Dict[str, List[str]] = field(default_factory=dict)
    '''References that describe the model, see `RuleInfo.annotations`.'''
    compartments: Dict[str, dict] = field(default_factory=dict)
    '''The compartments in the SBML file, by identifier.'''
    sbml: dict = field(default_factory=dict, repr=False)
    '''Other parts of the SBML element (e.g. the creators), to write them back
    unchanged.'''

    def __post_init__(self):
        '''Default `identifier` to "BoolDogModel" if not given (falsy).'''
        if not self.identifier:
            self.identifier = "BoolDogModel"

    def __repr__(self):
        '''String representation showing the model's identifier and source.'''
        return f"BoolDogModelInfo(identifier='{self.identifier}', source='{self.source}')"
