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

.. warning::

   If a rule has references or notes, they may be wrong after the rule is changed.
   BoolDog sets the references aside and gives a warning. Until you confirm or
   correct them, the new rule has no references. See
   :ref:`annotations-changed-rule`.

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

The warning above is also for rules that are simplified by ``fix_nodes``.
