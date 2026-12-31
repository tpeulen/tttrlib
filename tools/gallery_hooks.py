"""Hooks of the example gallery (``sphinx_gallery_conf`` in ``doc/conf.py``)."""
import os


def set_example_file(gallery_conf, script_vars):
    """Gives the examples ``__file__``, which they have when they are started as programs.

    Sphinx-Gallery leaves it out; the examples find their helpers and data with it. This is the
    ``reset_argv`` hook: it runs right before an example and returns its command line arguments.
    """
    script_vars["example_globals"]["__file__"] = os.path.abspath(script_vars["src_file"])
    return []
