'''Read-write SBML-qual files

Notes
=====

SBML-qual code is inspired by:

* loadSBML.R of BoolNet (January 2024)
    https://github.com/cran/BoolNet/blob/af3a714c5bfa72ee7507db9c4eaf90ba2cd91809/R/loadSBML.R
* sbmlqual.py of CellNOpt (January 2024)
    https://github.com/cellnopt/cellnopt/blob/319c956e890ed7ae88c8e6e540de7061acfaae00/cno/io/sbmlqual.py
'''

# The function `parse_mathml` (and its dependencies) was initially written by
# ChatGPT, and then fixed by hand.

import re
import logging
from pathlib import Path
from xml.etree import ElementTree
from xml.sax.saxutils import escape, quoteattr

from booldog.utils.boolean_normal_forms import functions2mindnf
from booldog.utils.misc import get_pkg_version
from booldog.classes import BoolDogNode, BoolDogModelInfo, RuleInfo
from booldog.utils.optional import import_optional, require_optional

libsbml = import_optional("libsbml")
if libsbml is not None:
    from libsbml import SBMLReader, SBMLNamespaces, SBMLDocument

logger = logging.getLogger(__name__)

# libsbml sets certain missing values to SBML_MAX_INT, so to determine if they
# are missing, need to check against SBML_MAX_INT. Value from libsbml C code.
# TODO: is there a better option?
SBML_INT_MAX = 2147483647
'''int: Sentinel value libsbml uses for "unset" integer attributes (e.g. a
qualitative species/transition's threshold or output level). Compared
against to determine whether such an attribute was actually set in the
SBML file.'''

# BoolNet rule tokens
TOKEN_REGEX = re.compile(r"[!&|()]|[^\s!&|()]+")
'''re.Pattern: Splits a bnet-format rule string into ``!``, ``&``, ``|``,
``(``, ``)`` and names (or ``0`` and ``1``).'''

BOOLDOG_NS = "https://github.com/NIB-SI/BoolDog/sbml"
'''str: XML namespace of the annotation in which the original rule of a
changed rule is kept.'''

XHTML_NS = "http://www.w3.org/1999/xhtml"

##############################
# Utility classes/functions
##############################


class BoolDogSBMLException(Exception):
    '''Custom Exception for SBML parsing '''


class SBMLMetadata:
    '''Read and write the metadata of SBML elements.'''

    @staticmethod
    def _uri(identifier):
        '''Identifiers such as ``"pubmed:123"`` as an identifiers.org URI.'''
        if re.match(r"(https?://|urn:)", identifier):
            return identifier
        return f"https://identifiers.org/{identifier}"

    @staticmethod
    def read_annotations(element):
        '''Read the references of an element.

        Parameters
        ----------
        element : libsbml.SBase

        Returns
        -------
        dict of str to list of str
            {qualifier: [identifier, ...]}, with ``"bqmodel:"`` before the
            qualifiers that are not from bqbiol.
        '''
        annotations = {}
        for i in range(element.getNumCVTerms()):
            term = element.getCVTerm(i)
            if term.getQualifierType() == libsbml.MODEL_QUALIFIER:
                qualifier = "bqmodel:" + libsbml.ModelQualifierType_toString(
                    term.getModelQualifierType())
            else:
                qualifier = libsbml.BiolQualifierType_toString(
                    term.getBiologicalQualifierType())
            ids = annotations.setdefault(qualifier, [])
            for k in range(term.getNumResources()):
                if term.getResourceURI(k) not in ids:
                    ids.append(term.getResourceURI(k))
        return annotations

    @staticmethod
    def read(element):
        '''Read the metadata of an element.

        Parameters
        ----------
        element : libsbml.SBase

        Returns
        -------
        dict
            With keys ``"annotations"``, ``"notes"`` (or None) and ``"sbml"``
            (the parts that BoolDog does not use).
        '''
        sbml = {}
        if element.isSetMetaId():
            sbml["metaid"] = element.getMetaId()
        if element.isSetAnnotation():
            sbml["annotation"] = element.getAnnotationString()
        if element.isSetSBOTerm():
            sbml["sbo"] = element.getSBOTermID()
        return {
            "annotations": SBMLMetadata.read_annotations(element),
            "notes": element.getNotesString() if element.isSetNotes() else None,
            "sbml": sbml}

    @staticmethod
    def read_rule_info(transition):
        '''Read the metadata of a transition, including the original rule if
        BoolDog changed it.

        Parameters
        ----------
        transition : libsbml.Transition

        Returns
        -------
        RuleInfo
        '''
        info = RuleInfo(transition_id=transition.getId() or None,
                        name=transition.getName() or None,
                        **SBMLMetadata.read(transition))

        annotation = info.sbml.get("annotation", "")
        if BOOLDOG_NS not in annotation:
            return info
        original = ElementTree.fromstring(annotation).find(
            f"{{{BOOLDOG_NS}}}originalRule")
        if original is None:
            return info
        info.original_rule = original.get("rule")
        info.change = original.get("change")
        info.needs_check = original.get("needsCheck") == "true"
        for reference in original:
            info.original_annotations.setdefault(
                reference.get("qualifier"), []).append(reference.get("resource"))

        if info.notes:
            info.notes = re.sub(
                r"<p[^>]*>Rule changed with BoolDog.*?</p>\s*", "", info.notes,
                flags=re.DOTALL)
            if not re.sub(r"<[^>]*>", "", info.notes).strip():
                info.notes = None
        return info

    @staticmethod
    def _check(status, what):
        if status != libsbml.LIBSBML_OPERATION_SUCCESS:
            raise BoolDogSBMLException(
                f"Could not write {what}: "
                f"{libsbml.OperationReturnValue_toString(status)}")

    @staticmethod
    def write_annotations(element, annotations):
        '''Replace the references of an element, see
        :meth:`read_annotations`. Identifiers such as ``"pubmed:123"`` are
        written as ``"https://identifiers.org/pubmed:123"``.'''
        if annotations == SBMLMetadata.read_annotations(element):
            return
        element.unsetCVTerms()
        for qualifier, ids in annotations.items():
            prefix, _, name = qualifier.rpartition(":")
            if prefix == "bqmodel":
                term = libsbml.CVTerm(libsbml.MODEL_QUALIFIER)
                type_ = libsbml.ModelQualifierType_fromString(name)
                known = type_ != libsbml.BQM_UNKNOWN
                term.setModelQualifierType(type_)
            else:
                term = libsbml.CVTerm(libsbml.BIOLOGICAL_QUALIFIER)
                type_ = libsbml.BiolQualifierType_fromString(name)
                known = (type_ != libsbml.BQB_UNKNOWN
                         and prefix in ("", "bqbiol"))
                term.setBiologicalQualifierType(type_)
            if not known:
                raise BoolDogSBMLException(
                    f"Unknown qualifier {qualifier!r} in the annotations of "
                    f"{element.getId()}.")
            for i in [ids] if isinstance(ids, str) else ids:
                term.addResource(SBMLMetadata._uri(i))
            if term.getNumResources():
                SBMLMetadata._check(element.addCVTerm(term, True),
                                    f"the annotations of {element.getId()}")

    @staticmethod
    def write(element, metaid, annotations, notes, sbml):
        '''Write the metadata of an element.

        Parameters
        ----------
        element : libsbml.SBase
        metaid : str
            The metaid of the element. References need one.
        annotations, notes, sbml
            As returned by :meth:`read`.
        '''
        what = element.getId()
        element.setMetaId(metaid)
        if "sbo" in sbml:
            element.setSBOTerm(sbml["sbo"])
        if "annotation" in sbml:
            annotation = sbml["annotation"]
            if "metaid" in sbml:
                annotation = annotation.replace(f'"#{sbml["metaid"]}"',
                                                f'"#{metaid}"')
            SBMLMetadata._check(element.setAnnotation(annotation),
                                f"the annotation of {what}")
        SBMLMetadata.write_annotations(element, annotations)
        if notes:
            if not notes.lstrip().startswith("<"):
                notes = f'<p xmlns="{XHTML_NS}">{escape(notes)}</p>'
            SBMLMetadata._check(element.setNotes(notes), f"the notes of {what}")

    @staticmethod
    def write_rule_info(transition, metaid, info, original_rule=None):
        '''Write the metadata of a transition.

        If the rule was changed, a note with the original rule and its
        references is added, and they are kept in an annotation of BoolDog.
        They are not written as normal references, since those would say that
        they describe the new rule. (Not as bqmodel:isDerivedFrom either:
        TabularQual changes that to bqbiol:is for transitions.)

        Parameters
        ----------
        transition : libsbml.Transition
        metaid : str
            The metaid of the transition.
        info : RuleInfo
        original_rule : str, optional
            `info.original_rule`, with the names used in the SBML file.
        '''
        if info.name:
            transition.setName(info.name)

        notes = info.notes
        if info.modified and notes:
            # TabularQual adds the rule to the notes: not correct anymore
            notes = re.sub(r"<p[^>]*>Level \d+:.*?</p>\s*", "", notes,
                           flags=re.DOTALL)

        SBMLMetadata.write(transition, metaid, info.annotations, notes,
                           info.sbml)
        transition.removeTopLevelAnnotationElement("originalRule", BOOLDOG_NS)
        if not info.modified:
            return

        text = (f"Rule changed with BoolDog {get_pkg_version()}"
                f"{f' ({info.change})' if info.change else ''}. "
                f"Original rule: {original_rule}")
        if info.original_annotations:
            text += ". References of the original rule: " + "; ".join(
                f"{qualifier} {', '.join(ids)}"
                for qualifier, ids in info.original_annotations.items())
        SBMLMetadata._check(
            transition.appendNotes(f'<p xmlns="{XHTML_NS}">{escape(text)}</p>'),
            f"the notes of {transition.getId()}")

        change = f" change={quoteattr(info.change)}" if info.change else ""
        if info.needs_check:
            change += ' needsCheck="true"'
        references = "".join(
            f"<booldog:reference qualifier={quoteattr(qualifier)} "
            f"resource={quoteattr(i)}/>"
            for qualifier, ids in info.original_annotations.items()
            for i in ids)
        SBMLMetadata._check(
            transition.appendAnnotation(
                f'<booldog:originalRule xmlns:booldog="{BOOLDOG_NS}" '
                f'rule={quoteattr(original_rule)}{change}>{references}'
                f'</booldog:originalRule>'),
            f"the original rule of {transition.getId()}")


class SBMLQualReader:
    '''Read an SBML-qual XML file, converting each transition to a
    bnet-format Boolean rule.

    Parameters
    ----------
    file : str or path-like
        Path to SBML-qual file containing a Boolean network.

    Raises
    ------
    ImportError
        If libsbml is not installed.
    BoolDogSBMLException
        If the SBML document fails to parse without errors, has no 'qual'
        plugin, or a transition's function term fails to parse (see
        :meth:`TransitionParser.parse_function`).
    '''

    def __init__(self, file):

        require_optional("libsbml", extra="sbml")
        self.file = file
        '''str or path-like: Path to the SBML-qual file, as given at
        construction.'''
        self.document = SBMLReader().readSBML(file)
        '''libsbml.SBMLDocument: The parsed SBML document.'''

        if self.document.getNumErrors() > 0:
            for i in range(self.document.getNumErrors()):
                logger.error("Error: %s",
                             self.document.getError(i).getMessage())
            raise BoolDogSBMLException("SBML file contains errors.")

        self.model = self.document.getModel()
        '''libsbml.Model: The SBML model contained in :attr:`document`.'''
        self.model_id = self.model.getId()
        '''str: The SBML model's id attribute.'''

        self.plugin = self._get_qual_plugin()
        '''libsbml.QualModelPlugin: The 'qual' package plugin of
        :attr:`model`, providing access to qualitative species and
        transitions.'''

        species = self._get_all_species()
        self.all_species = [s[0] for s in species]
        '''list of str: Ids of all qualitative species defined in the
        model.'''
        self.species_names = {s[0]: s[1] for s in species}
        '''dict: Mapping of qualitative species id to its (possibly empty)
        SBML name attribute.'''

        self.transitions = self._get_all_transitions()
        '''list of libsbml.Transition: All transitions defined in the
        model.'''
        self.rules = self._get_all_rules()
        '''dict: Mapping of output species id to its bnet-format Boolean
        rule string, derived from the model's transitions (see
        :meth:`_get_all_rules`).'''

    def _get_qual_plugin(self):
        '''Find and return the model's 'qual' package plugin.

        Returns
        -------
        libsbml.QualModelPlugin
            The 'qual' plugin attached to :attr:`model`.

        Raises
        ------
        BoolDogSBMLException
            If the model has no plugin with package name 'qual'.
        '''
        for i in range(self.document.getNumPlugins()):
            plugin = self.model.getPlugin(i)
            if plugin.getPackageName() == 'qual':
                return plugin
        raise BoolDogSBMLException("SBML file missing 'qual' plugin.")

    def _get_all_species(self):
        '''List all qualitative species defined via the 'qual' plugin.

        Returns
        -------
        list of tuple
            ``(id, name)`` pairs for every qualitative species in
            :attr:`plugin`, in declaration order.
        '''
        return [(self.plugin.getQualitativeSpecies(i).getId(),
                 self.plugin.getQualitativeSpecies(i).getName())
                for i in range(self.plugin.getNumQualitativeSpecies())]

    def _get_all_transitions(self):
        '''List all transitions defined via the 'qual' plugin.

        Returns
        -------
        list of libsbml.Transition
            Every transition in :attr:`plugin`, in declaration order.
        '''
        return [
            self.plugin.getTransition(i)
            for i in range(self.plugin.getNumTransitions())
        ]

    def _get_all_rules(self):
        '''Derive a bnet-format Boolean rule for each transition's output
        species.

        For each transition, inputs/outputs are extracted with
        :meth:`TransitionParser.parse_io` and its function term is parsed
        with :meth:`TransitionParser.parse_function`; the resulting rule
        string is assigned to every one of that transition's output
        species.

        Returns
        -------
        dict
            Mapping of output species id to its bnet-format rule string.
        '''

        rules = {}
        self.rule_info = {}
        '''dict: Mapping of output species id to the :class:`RuleInfo` of its
        transition.'''
        for transition in self.transitions:
            inputs, outputs = TransitionParser.parse_io(
                transition, self.all_species)
            rule = TransitionParser.parse_function(transition,
                                                   self.all_species, inputs)
            for output in outputs:
                if output['species'] in rules:
                    logger.warning(
                        "Species '%s' has more than one transition, only the "
                        "last one is used.", output['species'])
                rules[output['species']] = rule
                self.rule_info[
                    output['species']] = SBMLMetadata.read_rule_info(transition)

                logger.debug("Final rule: %s : %s", output['species'], rule)

        return rules

    def to_bnet(self):
        '''Converts the SBML-qual file to a bnet format.

        Returns
        -------
        bnet: str
            bnet representation of the Boolean network.
        '''

        bnet = "targets, factors\n"
        for target, rule in self.rules.items():
            bnet += f"{target}, {rule}\n"
        return bnet


class TransitionParser:
    '''Parse SBML transition to bnet format'''

    @staticmethod
    def parse_io(transition, all_species):
        '''Extract transition inputs and outputs.

        Parameters
        ----------
        transition : libsbml::Transition
            Transition specifying the logical rule associated with the
            Transition outputs.
        all_species: list
            List ids of all species present in model

        Returns
        -------
        inputs: dict
            Dictionary mapping each input's id to a dict of its species
            information: ``"id"``, ``"species"`` (qualitative species id),
            ``"sign"``, ``"threshold"`` (int; 1 if unset in the SBML
            file), and ``"transition_effect"``.
        outputs: list
            List of dicts (one per transition output), each with keys
            ``"species"``, ``"transition_effect"`` and ``"output_level"``
            (int, or None if unset).

        Notes
        -----
        Warnings are logged (not raised) for inputs/outputs referencing a
        species not in `all_species`, inputs with a transition effect other
        than "None", or inputs with a threshold that isn't 0 or 1 — these
        are conditions this Boolean-only SBML-qual reader does not support,
        but does not treat as fatal for inputs.

        For outputs, an unrecognised species, an unsupported transition
        effect (i.e. not "assignmentLevel"), or a set output level are all
        logged as warnings and skipped (excluded from the returned
        `outputs` list), without affecting collection of any other
        outputs for this transition.
        '''

        inputs = {}
        for sp in transition.getListOfInputs():
            d = {
                "id":
                sp.getId(),
                "species":
                sp.getQualitativeSpecies(),
                "sign":
                sp.getSign(),
                "threshold":
                # optional in SBML-qual; in a Boolean model it can only mean 1
                1 if sp.getThresholdLevel() == SBML_INT_MAX else
                sp.getThresholdLevel(),
                "transition_effect":
                sp.getTransitionEffect()
            }

            if d["species"] not in all_species:
                logger.warning("Species '%s' not defined in model",
                               d["species"])

            if d["transition_effect"] != libsbml.INPUT_TRANSITION_EFFECT_NONE:
                logger.warning(
                    "Effect '%s' is not 'None' for transition input %s",
                    d["transition_effect"], d["id"])

            if not (d["threshold"] in (0, 1)):
                logger.warning(
                    "Threshold '%s' is not 0 or 1 for transition input %s",
                    d["threshold"], d["id"])

            inputs[d["id"]] = d

        outputs = []
        for sp in transition.getListOfOutputs():
            d = {
                "species":
                sp.getQualitativeSpecies(),
                "transition_effect":
                sp.getTransitionEffect(),
                "output_level":
                None if sp.getOutputLevel() == SBML_INT_MAX else
                sp.getOutputLevel()
            }

            if not (d["species"] in all_species):
                logger.warning("Species '%s' not defined in model",
                               d["species"])
                continue

            if d["transition_effect"] != libsbml.OUTPUT_TRANSITION_EFFECT_ASSIGNMENT_LEVEL:
                logger.warning(
                    "Transition effect '%s' not defined for Boolean model",
                    d["transition_effect"])
                continue

            if d["output_level"] is not None:
                logger.warning(
                    "Output level '%s' not supported for Boolean model",
                    d["output_level"])
                continue
            outputs.append(d)

        return inputs, outputs

    @staticmethod
    def parse_function(transition, all_species, inputs):
        '''Parse transition function to a logical rule.

        Parameters
        ----------
        transition : libsbml::Transition
            Transition specifying the logical rule associated with the
            Transition outputs.
        all_species: list
            List ids of all species present in model
        inputs: dict
            Dictionary of id: species information for this transition's inputs

        Returns
        -------
        logic_rule: str
            Logic rule of this transition (in bnet format)

        Raises
        ------
        BoolDogSBMLException
            If :meth:`MathMLParser.parse` fails to parse a function term's
            MathML.

        Notes
        -----
        Function terms named "defaultTerm" are skipped (the actual default
        result is read separately from ``transition.getDefaultTerm()``).
        Every other function term is parsed to a bnet-format expression via
        :meth:`MathMLParser.parse`, and sorted by its ``ResultLevel`` into
        an ``activation`` list (level 1) or ``inhibition`` list (level 0 or
        anything else).

        The final rule is built as:

        * ``"( a1 | a2 | ... ) & !( i1 | i2 | ... )"`` if there is at least
          one activation and one inhibition term;
        * ``"( a1 | a2 | ... )"`` if there are only activation terms;
        * ``"!( i1 | i2 | ... )"`` if there are only inhibition terms;
        * ``str(default_term)`` (i.e. ``"0"`` or ``"1"``) if there are no
          non-default function terms at all.
        '''

        function_terms = transition.getListOfFunctionTerms()
        activation, inhibition = [], []

        for term in function_terms:

            output_level = term.getResultLevel()
            if output_level not in (0, 1):
                logger.warning('ResultLevel %i is not 0 or 1', output_level)

            logger.debug('ResultLevel %i', output_level)

            if term.getName().lower() == "defaultterm":
                continue

            try:
                rule = MathMLParser.parse(term.getMath(), all_species, inputs)
            except Exception as err:
                raise BoolDogSBMLException(
                    f"Failed parsing transition {transition.getId()}") from err

            logger.debug('%s <==> %s',
                         libsbml.formulaToL3String(term.getMath()), rule)

            if output_level == 1:
                activation.append(rule)
            else:
                inhibition.append(rule)

        default_term = transition.getDefaultTerm().getResultLevel()

        # TODO TODO TODO!!!
        # The DefaultTerm defines the default result of a Transition. This term
        # is used if there are no other FunctionTerm elements or if none of the
        # Math elements of the FunctionTerm elements evaluates to “true”.

        # BoolNet logic, not sure I agree...
        # if default_term == 0:
        #     # default is off, can only activate
        #     logic_rule = "( " + " | ".join(activation_terms) + " )"
        #     if inhibition_terms:
        #         logger.info("Ignoring contradictions in rule for %s", ','.join(inputs))
        # else:
        #     # default is on, can only inhibt
        #     logic_rule = "!( " + " | ".join(inhibition_terms) + " )"
        #     if activation_terms:
        #         logger.info("Ignoring contradictions in rule for %s", ','.join(inputs))

        # alternative logic...
        logger.debug("Activation: %s", activation)
        logger.debug("Inhibition: %s", inhibition)
        if len(activation) > 0:
            rule = f"( {' | '.join(activation)} )"
            if len(inhibition) > 0:
                rule += f" & !( {' | '.join(inhibition)} )"
        elif len(inhibition) > 0:
            rule = f"!( {' | '.join(inhibition)} )"
        else:
            rule = str(default_term)

        return rule


class MathMLParser:
    '''Recursively parse a libsbml MathML AST (as used in SBML-qual
    FunctionTerms) into a bnet-format Boolean rule string.'''

    @staticmethod
    def parse(node, all_species, inputs, level=0):
        '''Recursively parse a MathML AST node to bnet syntax.

        Parameters
        ----------
        node : libsbml.ASTNode
            The (sub-)expression to parse.
        all_species : list
            List of ids of all species present in the model; leaf nodes
            named after one of these are treated as species references.
        inputs : dict
            Mapping of transition input id to its species information (as
            returned by :meth:`TransitionParser.parse_io`); leaf nodes
            named after one of these keys are resolved to that input's
            ``"threshold"`` value.
        level : int, optional
            Current recursion depth, used by :meth:`_handle_operator` to
            decide whether to wrap the result in parentheses (top-level
            expressions, ``level == 0``, are not parenthesised). Default 0.

        Returns
        -------
        str or int
            For a leaf node: the species id (str) if it names a species in
            `all_species`; the referenced input's threshold (int)
            if it names a key in `inputs`; or the node's integer value
            (int) if it is an integer literal. For an internal node: the
            bnet-format string built by :meth:`_handle_operator` from its
            (recursively parsed) children.

        Raises
        ------
        ValueError
            If a leaf node's name matches neither a species nor an input
            id, and it is not an integer literal.
        '''
        node_name = node.getName()
        if node.getNumChildren() == 0:
            if node_name in all_species:
                return node_name
            if node_name in inputs:
                return inputs[node_name]["threshold"]
            if node.isInteger():
                return node.getInteger()
            raise ValueError(
                f"Unspecified input '{node_name}' in transition function!")

        children = [
            MathMLParser.parse(node.getChild(i),
                               all_species,
                               inputs,
                               level=level + 1)
            for i in range(node.getNumChildren())
        ]

        return MathMLParser._handle_operator(node_name, children, level)

    @staticmethod
    def _handle_operator(operator, children, level):
        '''Combine already-parsed child expressions with a MathML
        operator, into a bnet-format expression string.

        Parameters
        ----------
        operator : str
            MathML operator name (e.g. "and", "or", "times", "plus", "xor",
            "not", or a comparison: "eq", "neq", "gt", "lt", "geq", "leq").
        children : list
            The operator's operands, already parsed to bnet-format strings
            (or, for comparisons, possibly ints — see
            :meth:`_handle_comparison`).
        level : int
            Recursion depth of the containing expression (see
            :meth:`parse`); if greater than 0 the combined "and"/"or"
            expression is wrapped in parentheses.

        Returns
        -------
        str
            The combined bnet-format expression. "times"/"plus" are
            treated as "and"/"or" respectively (a common encoding when
            Boolean values are represented as 0/1 numerically).

        Raises
        ------
        ValueError
            If `operator` is "not" and does not have exactly one child, or
            if `operator` is not one of the recognised MathML operators.
        '''

        if operator in ["and", "times"]:
            op = " & "  # Treat "times" as a logical "and"
        elif operator in ["or", "plus"]:
            op = " | "  # Treat "plus" as a logical "or"
        elif operator == "xor":
            return MathMLParser._handle_xor(children)
        elif operator in ["eq", "neq", "gt", "lt", "geq", "leq"]:
            return MathMLParser._handle_comparison(operator, children)
        elif operator == "not":
            if len(children) != 1:
                raise ValueError(
                    "Unary operator \"not\" can only have one argument!")
            return f"!{children[0]}"
        else:
            raise ValueError(f"Unsupported math operator: {operator}")

        return f"({op.join(children)})" if level > 0 else f"{op.join(children)}"

    @staticmethod
    def _handle_xor(children):
        '''Combine already-parsed child expressions with an n-ary xor,
        via a minimal disjunctive normal form (DNF).

        Since bnet syntax has no native xor operator, each of `children`
        (bnet-format expression strings) is treated as an opaque Boolean
        variable, an n-input xor truth table over them is built, and
        :func:`booldog.utils.boolean_normal_forms.functions2mindnf` is used
        to minimise it to a DNF bnet-format expression string, substituting
        the original child expression strings back in as "variable names".

        Parameters
        ----------
        children : list of str
            The xor's operands, already parsed to bnet-format strings.

        Returns
        -------
        str
            A minimal-DNF bnet-format expression equivalent to the xor of
            `children`.
        '''

        def xor(*l):
            return not (sum(l) % 2 == 0)

        xor.depends = children
        return functions2mindnf({"xor_func": xor})["xor_func"]

    @staticmethod
    def _handle_comparison(operator, children):
        '''Return the bnet form of a MathML comparison operator applied to
        two already-parsed operands.

        Parameters
        ----------
        operator : str
            One of "eq", "neq", "gt", "lt", "geq", "leq".
        children : list
            Exactly two operands: each either a bnet-format expression
            string (a Boolean-valued sub-expression) or an int (a
            threshold/integer-literal leaf value, from :meth:`parse`).

        Returns
        -------
        str
            The bnet-format result of applying `operator` to the two
            operands:

            * if both operands are int: the Python comparison's Boolean
              result, as bnet's ``"1"``/``"0"``;
            * if exactly one operand is an int (0 or 1): a simplified
              bnet-format expression referencing only the variable
              operand (e.g. ``x >= 1`` is just ``x``; ``x >= 0`` is
              always true, i.e. ``"1"``);
            * if neither operand is an int: a full bnet-format Boolean
              expression combining both operands' expression strings.

        Raises
        ------
        ValueError
            If `children` does not have exactly two elements.
        '''

        if len(children) != 2:
            raise ValueError(f"{operator} requires two operands.")

        is_const = [isinstance(child, int) for child in children]

        if all(is_const):
            children = [int(child) for child in children]
            bool_result = {
                "eq": lambda x, y: x == y,
                "neq": lambda x, y: x != y,
                "gt": lambda x, y: x > y,
                "lt": lambda x, y: x < y,
                "geq": lambda x, y: x >= y,
                "leq": lambda x, y: x <= y,
            }[operator](children[0], children[1])
            return "1" if bool_result else "0"

        if any(is_const):
            const_child = int(children[is_const.index(True)])
            var_child = children[is_const.index(False)]
            return {
                "eq": f"{var_child}" if const_child == 1 else f"!{var_child}",
                "neq": f"{var_child}" if const_child == 0 else f"!{var_child}",
                "gt": "0" if const_child == 1 else f"{var_child}",
                "lt": "0" if const_child == 0 else f"!{var_child}",
                "geq": "1" if const_child == 0 else f"{var_child}",
                "leq": "1" if const_child == 1 else f"!{var_child}",
            }[operator]

        return {
            "eq":
            f"(({children[0]} & {children[1]}) | (!{children[0]} & !{children[1]}))",
            "neq":
            f"(({children[0]} & !{children[1]}) | (!{children[0]} & {children[1]}))",
            "gt": f"({children[0]} & !{children[1]})",
            "lt": f"(!{children[0]} & {children[1]})",
            "geq": f"({children[0]} | !{children[1]})",
            "leq": f"(!{children[0]} | {children[1]})",
        }[operator]


class SBMLQualWriter:
    '''Build and write an SBML-qual representation of a Boolean
    :class:`BoolDogModel`.

    Each node becomes a qualitative species, and each rule a Transition, with
    a FunctionTerm for the rule (result level 1) and a DefaultTerm (result level
    0). Constant rules only have a DefaultTerm. Input nodes (with their own
    identifier as rule) have no Transition.

    Identifiers are not changed, unless they are not valid in SBML.
    Annotations, notes, compartments and levels are written too. See
    :meth:`SBMLMetadata.write_rule_info` for rules that were changed.

    Parameters
    ----------
    network : BoolDogModel
        The Boolean network to export.
    level : int, optional
        SBML level. Default 3.
    version : int, optional
        SBML version. Default 1.
    qual_version : int, optional
        Version of the 'qual' package. Default 1.
    '''

    def __init__(self, network, level=3, version=1, qual_version=1):
        self.network = network
        '''BoolDogModel: The network being exported, as given at
        construction.'''

        ns = SBMLNamespaces(level, version, "qual", qual_version)
        doc = SBMLDocument(ns)

        # mark qual as required
        doc.setPackageRequired("qual", True)

        self.used_ids = set()
        '''set of str: All SBML ids and metaids in use.'''
        self.node_dict = {}
        '''dict: Mapping of BoolDog node identifier to its SBML-qual species
        id.'''
        for node_id in sorted(network.nodes, key=lambda n: self._sid(n) != n):
            # valid identifiers first, so that those are never changed
            self.node_dict[node_id] = self._unique(self._sid(node_id))

        # create model
        info = network.modelinfo
        self.model = doc.createModel()
        '''libsbml.Model: The SBML model being built.'''
        self.model.setId(self._unique(self._sid(info.identifier)))
        if info.name:
            self.model.setName(info.name)
        self._write_metadata(self.model, info)

        # get a QualModelPlugin object plugged in the model object.
        self.mplugin = self.model.getPlugin("qual")
        '''libsbml.QualModelPlugin: The 'qual' plugin of the SBML model
        being built, used to create qualitative species and transitions.'''

        self._add_compartments()
        self._add_species()
        self._add_transitions()

        if num_errors := doc.getNumErrors() > 0:
            logger.warning("Generated SBML file has %i error(s):", num_errors)
            for i in range(num_errors):
                logger.warning("SBML error: %s", doc.getError(i).getMessage())

        self.doc = doc
        '''libsbml.SBMLDocument: The fully-built SBML document, ready to be
        written out with :meth:`write`.'''

    def write(self, outfile):
        '''Write the built SBML document to file.

        Parameters
        ----------
        outfile : str or Path
            Path to write the SBML-qual XML file to.

        Returns
        -------
        None
        '''

        if isinstance(outfile, Path):
            outfile = str(outfile)

        libsbml.writeSBML(self.doc, outfile)
        logger.info('Wrote Network as a Boolean model in SBML-qual to %s',
                    outfile)

    @staticmethod
    def _sid(identifier):
        '''Make a valid SBML id: letters, digits and underscores, not
        starting with a digit.'''
        sid = re.sub(r"[^A-Za-z0-9_]", "_", str(identifier))
        return f"_{sid}" if not sid or sid[0].isdigit() else sid

    def _unique(self, identifier):
        '''Add a number to an id if it is already used, and reserve it.'''
        new, i = identifier, 1
        while new in self.used_ids:
            i += 1
            new = f"{identifier}_{i}"
        self.used_ids.add(new)
        return new

    def _metaid(self, element, sbml):
        '''The original metaid of an element, or a new one.'''
        return self._unique(sbml.get("metaid") or f"meta_{element.getId()}")

    def _write_metadata(self, element, info):
        '''Write the metadata of a node or model.'''
        SBMLMetadata.write(element, self._metaid(element, info.sbml),
                           info.annotations, info.notes, info.sbml)

    def _add_compartments(self):
        '''Create the compartments of the model, and one for the nodes that
        have none.'''
        self.compartment_dict = {}
        '''dict: Mapping of compartment identifier (None for nodes without
        one) to its SBML id.'''
        compartments = dict(self.network.modelinfo.compartments)
        for node in self.network.nodes.values():
            compartments.setdefault(node.compartment, {})
        for identifier, data in compartments.items():
            sid = self._unique(self._sid(identifier or "c"))
            self.compartment_dict[identifier] = sid
            compartment = self.model.createCompartment()
            compartment.setId(sid)
            compartment.setConstant(data.get("constant", True))
            if data.get("name"):
                compartment.setName(data["name"])
            sbml = data.get("sbml", {})
            SBMLMetadata.write(compartment, self._metaid(compartment, sbml),
                               data.get("annotations", {}), data.get("notes"),
                               sbml)

    def _add_species(self):
        '''Create a qualitative species for every node in :attr:`network`.'''
        for node_id, node in self.network.nodes.items():
            species = self.mplugin.createQualitativeSpecies()
            species.setId(self.node_dict[node_id])
            species.setCompartment(self.compartment_dict[node.compartment])
            # The level of a constant species can't be set by a transition,
            # also not to a constant.
            species.setConstant(False)
            if node.name != node_id or node_id != self.node_dict[node_id]:
                species.setName(node.name)
            if node.initial_level is not None:
                species.setInitialLevel(node.initial_level)
            if node.max_level is not None:
                species.setMaxLevel(node.max_level)
            self._write_metadata(species, node)

    def _add_transitions(self):
        '''Create a Transition for every node in :attr:`network` that is not
        an input.

        Raises
        ------
        BoolDogSBMLException
            If building the formula for the rule of a node fails (wraps the
            underlying exception).
        '''
        for node_id, target in self.network.nodes.items():
            rule = target.rule.strip()
            info = target.rule_info
            if rule == node_id and info is None:
                continue
            info = info or RuleInfo()
            target_id = self.node_dict[node_id]

            transition = self.mplugin.createTransition()
            transition.setId(self._unique(info.transition_id
                                          or f"tr_{target_id}"))
            original_rule = info.original_rule and "".join(
                f" {token} " if token in ("&", "|")
                else self.node_dict.get(token, token)
                for token in TOKEN_REGEX.findall(info.original_rule))
            SBMLMetadata.write_rule_info(
                transition, self._metaid(transition, info.sbml), info,
                original_rule)

            on_primes = self.network.primes[node_id][1]
            is_constant = on_primes in ([], [{}])
            transition.createDefaultTerm().setResultLevel(
                int(is_constant and on_primes == [{}]))

            out = transition.createOutput()
            out.setQualitativeSpecies(target_id)
            out.setTransitionEffect(
                libsbml.OUTPUT_TRANSITION_EFFECT_ASSIGNMENT_LEVEL)
            if is_constant:
                continue

            signs = {}
            for prime in on_primes:
                for parent, value in prime.items():
                    signs.setdefault(parent, set()).add(value)
            for parent in sorted(signs):
                inp = transition.createInput()
                inp.setQualitativeSpecies(self.node_dict[parent])
                inp.setTransitionEffect(libsbml.INPUT_TRANSITION_EFFECT_NONE)
                inp.setSign({
                    (1, ): libsbml.INPUT_SIGN_POSITIVE,
                    (0, ): libsbml.INPUT_SIGN_NEGATIVE,
                }.get(tuple(signs[parent]), libsbml.INPUT_SIGN_DUAL))

            func = transition.createFunctionTerm()
            func.setResultLevel(1)
            try:
                func.setMath(self._rule_to_math(rule))
            except Exception as err:
                raise BoolDogSBMLException(
                    f"Could not write the rule of {node_id}: '{rule}'"
                ) from err

    def _rule_to_math(self, rule):
        '''Convert a bnet-format rule to a MathML AST.

        Built directly and not with ``libsbml.parseL3Formula``, which reads
        some names, such as PI and time, as constants.

        Parameters
        ----------
        rule : str
            A Boolean rule in bnet format, with the node identifiers of
            :attr:`network`.

        Returns
        -------
        libsbml.ASTNode
            With ``level >= 1`` for each node.

        Raises
        ------
        KeyError
            If there is a name in `rule` that is not a node.
        ValueError
            If `rule` is not a valid rule.
        '''
        tokens = TOKEN_REGEX.findall(rule)[::-1]

        def operator(type_, children):
            node = libsbml.ASTNode(type_)
            for child in children:
                node.addChild(child)
            return node

        def integer(value):
            node = libsbml.ASTNode(libsbml.AST_INTEGER)
            node.setValue(value)
            return node

        def parse_or():
            terms = [parse_and()]
            while tokens and tokens[-1] == "|":
                tokens.pop()
                terms.append(parse_and())
            return terms[0] if len(terms) == 1 else operator(
                libsbml.AST_LOGICAL_OR, terms)

        def parse_and():
            terms = [parse_not()]
            while tokens and tokens[-1] == "&":
                tokens.pop()
                terms.append(parse_not())
            return terms[0] if len(terms) == 1 else operator(
                libsbml.AST_LOGICAL_AND, terms)

        def parse_not():
            token = tokens.pop() if tokens else ""
            if token == "!":
                return operator(libsbml.AST_LOGICAL_NOT, [parse_not()])
            if token == "(":
                node = parse_or()
                if not tokens or tokens.pop() != ")":
                    raise ValueError("Missing ) in rule.")
                return node
            if token in ("", ")", "&", "|"):
                raise ValueError(f"Unexpected {token or 'end'} in rule.")
            if token in ("0", "1"):
                return operator(libsbml.AST_RELATIONAL_EQ,
                                [integer(int(token)), integer(1)])
            name = libsbml.ASTNode(libsbml.AST_NAME)
            name.setName(self.node_dict[token])
            return operator(libsbml.AST_RELATIONAL_GEQ, [name, integer(1)])

        math = parse_or()
        if tokens:
            raise ValueError(f"Unexpected {tokens[-1]} in rule.")
        return math


###############################
# In
###############################

def read_sbmlqual(file):
    ''' Parse an SBML-qual file into the data needed to construct a
    :py:class:`BoolDogModel`.

    Parameters
    ----------
    file : str
        Path to SBML-qual file.

    Returns
    -------
    data : dict
        Dictionary with keys ``"nodes"`` (list of :class:`BoolDogNode`, one
        per qualitative species; nodes with no associated transition get
        ``rule=None``), ``"modelinfo"`` (:class:`BoolDogModelInfo`, with
        ``identifier`` set to the SBML model id and ``source_format`` set
        to ``"sbml-qual"``). Annotations, notes, compartments and levels are
        read too, see `BoolDogNode`, `RuleInfo` and `BoolDogModelInfo`, and ``"primes"`` (``None``, since primes are
        not computed by this reader). Suitable for ``BoolDogModel(**data)``.

    Raises
    ------
    ImportError
        If libsbml is not installed.

    Notes
    -----

    The SBML-qual file is converted to a Boolean network using libsbml, via
    the bnet format. To access the bnet format directly, you can construct
    a :class:`SBMLQualReader` and call its :meth:`SBMLQualReader.to_bnet`
    method.


    '''
    require_optional("libsbml", extra="sbml")

    reader = SBMLQualReader(file)
    nodes = []
    for i, node_id in enumerate(reader.all_species):
        species = reader.plugin.getQualitativeSpecies(i)
        if node_id in reader.rules:
            rule = reader.rules[node_id]
        else:
            rule = None
        node = BoolDogNode(
            identifier=node_id,
            rule=rule,

            name=reader.species_names[node_id],
            compartment=species.getCompartment() or None,
            initial_level=(species.getInitialLevel()
                           if species.isSetInitialLevel() else None),
            max_level=(species.getMaxLevel()
                       if species.isSetMaxLevel() else None),
            rule_info=reader.rule_info.get(node_id),
            **SBMLMetadata.read(species))
        nodes.append(node)

    modelinfo = BoolDogModelInfo(identifier=reader.model_id,
                                 source=file,
                                 source_format="sbml-qual",
                                 name=reader.model.getName() or None,
                                 **SBMLMetadata.read(reader.model))
    for i in range(reader.model.getNumCompartments()):
        compartment = reader.model.getCompartment(i)
        modelinfo.compartments[compartment.getId()] = {
            "name": compartment.getName() or None,
            "constant": compartment.getConstant(),
            **SBMLMetadata.read(compartment)}

    return {"nodes": nodes, "modelinfo": modelinfo, "primes": None}


################################
# Out
################################


def write_sbmlqual(model, outfile, **kwargs):
    ''' Write a BoolDogModel object to an SBML-qual file, via
    :class:`SBMLQualWriter`.

    Parameters
    ----------
    model : BoolDogModel
        A BoolDog object representing a Boolean network.
    outfile : str or Path
        Path to write the SBML-qual XML file to.
    **kwargs
        Forwarded to :meth:`SBMLQualWriter.write`. ``SBMLQualWriter`` is
        also always constructed with its default
        ``level``/``version``/``qual_version``; those are not currently
        configurable from this function.

    Returns
    -------
    None

    Raises
    ------
    ImportError
        If libsbml is not installed.
    TypeError
        **Known bug, not intentional behaviour**: :meth:`SBMLQualWriter.write`
        only accepts ``outfile``, so passing any keyword arguments in
        ``**kwargs`` here raises `TypeError`. See ``KNOWN_BUGS.md``.
    '''

    # IDEA: Keep the original (and updated) logic rules as
    # attribute, and have an option to use them to create the sbml -qual
    # transitions, instead of using the bnet/primes DNF

    require_optional("libsbml", extra="sbml")

    model._warn_rule_metadata()
    writer = SBMLQualWriter(model)
    writer.write(outfile, **kwargs)
