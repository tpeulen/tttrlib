"""Hooks of the example gallery (``sphinx_gallery_conf`` in ``doc/conf.py``)."""
import builtins
import os


def set_example_file(gallery_conf, fname):
    """Gives the examples ``__file__``, which they have when they are started as programs.

    Sphinx-Gallery leaves it out. The examples use it to find ``examples/_example_data.py``.
    It is set as a builtin because the hook does not see the namespace of the example.
    """
    if fname is not None:
        builtins.__file__ = os.path.abspath(fname)
