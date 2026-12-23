'''Export BoolDog Boolean models to a running Cytoscape session, via the
optional `py4cytoscape <https://py4cytoscape.readthedocs.io/>`_ dependency.
'''

import logging
import sys

from booldog.resources import cytoscape_style_xml
from booldog.utils.decorators import silence_stdout
from booldog.utils.optional import import_optional, require_optional

p4c = import_optional("py4cytoscape")
if p4c is not None:
    from booldog.utils import cytoscape_utils

# ---- Utility functions ------------------------------------------------------

_P4C_ORIGINAL = {}

def silence_py4cytoscape(silence=True):
    """Hide (or show again) the console output of py4cytoscape.

    py4cytoscape prints the text of every error it raises, also if the error
    is handled, and prints progress messages in notebooks. Its log of every
    request also reaches the console if the root logger has a handler, e.g.
    after `logging.basicConfig`.

    Parameters
    ----------
    silence : bool, default True
        True to hide the console output, False to show it as py4cytoscape
        does by default, e.g. for debugging.

    Notes
    -----
    Called automatically at import time (if py4cytoscape is available). Errors
    are still raised, and py4cytoscape's log file
    (``logs/py4cytoscape.log`` in the working directory) still gets
    everything. Based on the function of the same name in skm-tools.
    """
    # show_error (text of errors) and narrate (progress) use print, and are
    # imported into many modules of py4cytoscape, so replace them in each.
    for module_name, module in list(sys.modules.items()):
        if module is None or module_name.partition(".")[0] != "py4cytoscape":
            continue
        for name in ("show_error", "narrate"):
            key = (module_name, name)
            if silence and hasattr(module, name) and key not in _P4C_ORIGINAL:
                _P4C_ORIGINAL[key] = getattr(module, name)
                # narrate returns its text
                setattr(module, name, lambda text, *args, **kwargs: text)
            elif not silence and key in _P4C_ORIGINAL:
                setattr(module, name, _P4C_ORIGINAL.pop(key))

    summary = logging.getLogger("py4...S")
    detail = logging.getLogger("py4...")  # writes to the log file
    if silence and "loggers" not in _P4C_ORIGINAL:
        _P4C_ORIGINAL["loggers"] = (summary.level, detail.propagate)
        summary.setLevel(logging.CRITICAL)
        detail.propagate = False
    elif not silence and "loggers" in _P4C_ORIGINAL:
        level, detail.propagate = _P4C_ORIGINAL.pop("loggers")
        summary.setLevel(level)

if p4c is not None:
    silence_py4cytoscape()

@silence_stdout
def test_cytoscape_connection():
    """Test if a connection to Cytoscape can be established.

    Returns
    -------
    bool
        True, if a running Cytoscape instance was successfully pinged.

    Raises
    ------
    ImportError
        If the optional `py4cytoscape <https://py4cytoscape.readthedocs.io/>`_
        dependency is not installed.
    ConnectionError
        If py4cytoscape is installed but no running Cytoscape instance could
        be reached.
    """
    require_optional("py4cytoscape", extra="cytoscape")

    try:
        p4c.cytoscape_ping()
        return True
    except Exception as e:
        raise ConnectionError(
            "Unable to connect to Cytoscape. Make sure Cytoscape is running.") from e


# ---- Main function ----------------------------------------------------------

def booldog2cytoscape(model, as_logic_circuit=False, title=None,
    collection="Booldog Network", layout=None, style=None
    ):
    """Display a BoolDog Boolean model in Cytoscape.

    Parameters
    ----------
    model : booldog:BoolDogModel
        A BoolDog object representing a Boolean network.

    as_logic_circuit: bool
        If True, the graph is exported as a logic circuit (Boolean rules
        are represented as "logical" nodes (and, or, not) and edges.
        Otherwise, it is exported as a interaction graph. Default is False.

    title: str or None
        The title of the Cytoscape network. Default is '{model_id} interaction network' if
        `as_logic_circuit` is False and '{model_id} logic circuit' else.

    collection: str
        The name of the Cytoscape collection to add the network to. Default is "Booldog Network".

    layout: str or None
        The name of the Cytoscape layout to apply to the network. Default is None (no layout).

    style: str or None
        The name of the Cytoscape visual style to apply to the network.
        If None, a default style will be applied. Default is None.

    Returns
    -------
    suid : int
        The SUID of the created Cytoscape network.
    """

    test_cytoscape_connection()

    if title is None:
        title = f"{model.modelinfo.identifier} logic circuit" if as_logic_circuit else f"{model.modelinfo.identifier} interaction network"

    g = model.to_networkx(as_logic_circuit=as_logic_circuit)

    # pyboolnet edges have an attribute "sign" which is a set of 1 (activation)
    # or -1 (inhibition). These are not supported by Cytoscape, so
    # overwrite to a str (and use the "type" edge attribute)
    if not as_logic_circuit:
        for _, _, data in g.edges(data=True):
            data["sign"] = str(data['sign'])

    # add a label attribute to each node for Cytoscape style
    for node_id in model.node_ids:
        g.nodes[node_id]["label"] = model.nodes[node_id].name

    suid = p4c.networks.create_network_from_networkx(g, title=title, collection=collection)

    if layout:
        p4c.layouts.layout_network(layout_name=layout, network=suid)

    if not style:
        style = "logical_circuit"
        if not style in p4c.styles.get_visual_style_names():
            p4c.import_visual_styles(cytoscape_style_xml)

    p4c.styles.set_visual_style(style, network=suid)

    return suid
