Modifying models
================

The examples on this page use this small model of ABA signalling:

.. code:: python

   from booldog import BoolDogModel

   model = BoolDogModel.from_bnet("""
   ABA, ABA
   PYL, ABA
   PP2C, !PYL
   SNRK2, !PP2C
   """)

Changing nodes and rules
------------------------

These methods change the model itself:

.. code:: python

   model.add_node("ABF", "SNRK2")               # a new node, with its rule
   model.update_node("SNRK2", "!PP2C & ABA")    # another rule
   model.remove_node("ABF")                     # or remove_nodes([...])

All nodes in a rule have to be in the model. A node can only be removed if it is
not in the rule of another node.

The changes are recorded in ``model.modifications``. Several changes can be
applied together with ``modify_network``.

Fixing nodes
------------

``fix_nodes`` sets nodes to a constant value, such as an input that is always on
or a knockout, and simplifies the rules that depend on them. It returns a new
model, and does not change the original one:

.. code:: python

   with_aba = model.fix_nodes({"ABA": 1})
   knockout = model.fix_nodes({"PP2C": 0}, remove=True)

* Nodes that become constant as a result are simplified too.
* ``remove=True`` also removes all constant nodes.
* ``simplify=False`` only sets the values, and keeps the other rules.

The attractors are the same as those of the original model with these nodes held
at their value. How they are reached can be different, since nodes that become
constant have their value from the start.

.. _annotations:

Annotations and notes
---------------------

Nodes and rules can have references and notes. They are read from SBML-qual and
TabularQual files, and written to SBML-qual files. The metadata of a node is
separate from that of its rule:

* The metadata of a **node** describes what it is, e.g. a protein in UniProt.
* The metadata of a **rule** describes why it is there, e.g. the paper that shows
  that PYL inhibits PP2C.

Use ``annotate_node`` and ``annotate_rule`` to add references. This does not
change the rule:

.. code:: python

   model.annotate_node("PP2C", {"isVersionOf": ["GO:0004722"]})
   model.annotate_rule("PP2C", {"isDescribedBy": ["pubmed:1234567"]},
                       notes="Only in guard cells")

   model.nodes["PP2C"].annotations            # of the node
   model.nodes["PP2C"].rule_info.annotations  # of the rule
   model.nodes["PP2C"].rule_info.notes

References are added to the ones that are there. Use ``replace=True`` to replace
them. ``notes`` always replaces the present notes, and ``notes=""`` removes them.

To find the nodes with a reference:

.. code:: python

   model.find_by_annotation("pubmed:1234567")  # {"PP2C": ["rule"]}

Which qualifier to use
~~~~~~~~~~~~~~~~~~~~~~

Read a reference as a sentence: *[the node or rule] qualifier [the reference]*.
These are the most useful ones:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Qualifier
     - The node or rule ...
   * - ``is``
     - is exactly this
   * - ``isVersionOf``
     - is a specific case of this, e.g. a member of a protein family
   * - ``hasVersion``
     - is the general case, and this is a specific one, e.g. a node for a family
       and one of its genes
   * - ``hasPart``, ``isPartOf``
     - contains this, or is contained in it, e.g. a complex or a pathway
   * - ``isEncodedBy``
     - is encoded by this gene
   * - ``isDescribedBy``
     - is described in this, usually a paper

There are more in the `list of qualifiers
<https://github.com/combine-org/combine-specifications/blob/main/specifications/qualifiers-1.1.md>`_.
Start the name with ``bqmodel:`` for a model qualifier, e.g.
``bqmodel:isDerivedFrom``. TabularQual does not support those for nodes and
rules.

If you change a rule
~~~~~~~~~~~~~~~~~~~~

The references of a rule may be wrong for a new rule. BoolDog can't know this, so
**check them yourself** if you change a rule. There is a warning to remind you:

.. code:: python

   model.update_node("PP2C", "!PYL & !ABA")

.. code:: text

   Check the metadata of changed rules. It was written for the original rule,
   and may be wrong for the new one:
     PP2C: isDescribedBy pubmed:1234567; notes

The references are not lost, but moved to those of the original rule:

.. code:: python

   info = model.nodes["PP2C"].rule_info
   info.modified              # True
   info.original_rule         # "!PYL"
   info.original_annotations  # {"isDescribedBy": ["pubmed:1234567"]}
   info.annotations           # {}

The notes stay with the rule, so correct them if needed. Then do one of these:

.. code:: python

   # add the references that are right for the new rule
   model.annotate_rule("PP2C", {"isDescribedBy": ["pubmed:1234567"]},
                       notes="In all cells")

   # or, if there are none, only mark the rule as checked
   model.annotate_rule("PP2C")

You can also give the references together with the new rule, in ``update_node(...,
annotations={...})``. Then there is no warning.

* ``to_sbmlqual`` gives the warning again for rules that are not checked.
* ``modify_network`` and ``fix_nodes`` treat references in the same way.
* If a rule is only written in another way (``A & B`` or ``B & A``), its
  references are kept. If it is changed back to the original rule, it gets them
  back.

In the SBML-qual file, a changed rule has a note with the original rule and its
references. BoolDog also keeps them in an annotation of its own, to restore them
when it reads the file. In a TabularQual spreadsheet, only the note is left.
