%{
#include "BurstSearchMaxTree.h"
%}

// The 1-D max-tree (component tree) the max-tree burst search filters. Exposed
// as an (n_nodes, 4) int64 array [level, lo, hi, parent] so it can be inspected,
// filtered by other attributes, and A/B-tested against
// skimage.morphology.max_tree (identical component set,
// test/python/burstfilter/test_ab_burst_reference.py). Shared by all bindings:
// the IN_ARRAY1 / ARGOUTVIEWM_ARRAY2 names exist in ext/{r,java,js}/*arrays.i.
%apply (int* IN_ARRAY1, int DIM1) {(const int* levels, int n_levels)}
%apply (long long** ARGOUTVIEWM_ARRAY2, int* DIM1, int* DIM2) {(long long** out_nodes, int* out_rows, int* out_cols)}
%feature("docstring") max_tree_1d "
Build the max-tree of a signal of whole numbers: all its peaks, and how they lie
inside each other.

A node of the tree is a run of neighbouring samples that are all at or above one
level and cannot be made longer without going below that level; at least one of
its samples is at exactly that level. A peak on a plateau is a node inside the node
of the plateau. This is the tree that the max-tree burst search filters.

Parameters
----------
* `levels` :
    the signal, an int32 array with values of 0 or more; one value for each sample

Returns
-------
int64 array of the shape (nodes, 4), one row for each node: the level of the node;
its first sample; its last sample (included); the row of the node that encloses it,
or -1 for the node that has none. The node that encloses another has a lower level.
The rows are in the order in which the nodes are found from the first sample to the
last. An empty signal gives an array of the shape (0, 4).
";
%inline %{
void max_tree_1d(const int* levels, int n_levels,
                 long long** out_nodes, int* out_rows, int* out_cols) {
    std::vector<int> lv(levels, levels + n_levels);
    std::vector<tttrlib::MaxTreeNode> nodes = tttrlib::build_max_tree_1d(lv);
    long long* out = (long long*) malloc(sizeof(long long) * (nodes.size() * 4 + 1));
    for (size_t i = 0; i < nodes.size(); ++i) {
        out[i * 4 + 0] = nodes[i].level;
        out[i * 4 + 1] = nodes[i].lo;
        out[i * 4 + 2] = nodes[i].hi;
        out[i * 4 + 3] = nodes[i].parent;
    }
    *out_nodes = out; *out_rows = (int) nodes.size(); *out_cols = 4;
}
%}
%clear (const int* levels, int n_levels);
%clear (long long** out_nodes, int* out_rows, int* out_cols);
