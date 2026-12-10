/*!
\ingroup PkgIndexedTriangulation2Concepts
\cgalConcept

The visitor of the combinatorial operations of a triangulation data
structure. Data stored per face *position*, per vertex position (vertex `j`
of a face) or per edge position (the edge opposite to vertex `j`), must
follow the vertices and edges when an operation moves them between
positions. Each operation calls the hook which describes it once, after the
change of connectivity. Face properties are never changed by the data
structure: a hook can still read the old values of the old faces, while new
faces hold default values.

In the descriptions, `f[j]` denotes position `j` of face `f` before the
operation, `a <- b` that position `a` gets what position `b` held, and a
*new* position holds a vertex or edge that did not exist.

\cgalHasModelsBegin
\cgalHasModels{CGAL::No_tds_visitor}
\cgalHasModels{CGAL::Compose_tds_visitor}
\cgalHasModelsEnd
*/
class TriangulationDataStructureVisitor_2
{
public:
  /// The operation has just created the vertex `v`, before changing the
  /// connectivity, e.g. to store its point, which the other hooks may read.
  void after_add_vertex(Vertex_index v);

  /// \link PkgIndexedTriangulation2TDSOperations `insert_in_face()`\endlink of the vertex `v` in `f`. After the operation, `v` is
  /// `vertex(f, 0)`, `vertex(f1, 1)` and `vertex(f2, 2)`; the other vertices of
  /// `f`, `f1` and `f2` are the ones of `f` before, at the same indices.
  /// - vertex positions: `f1[0], f2[0] <- f[0]`; `f1[2] <- f[2]`; `f2[1] <- f[1]`;
  ///   `f[1]`, `f[2]` unchanged; `f[0]`, `f1[1]`, `f2[2]` hold the new vertex
  /// - edge positions: `f[0]` unchanged; `f1[1] <- f[1]`; `f2[2] <- f[2]`; the others are new
  void after_insert_in_face(Face_index f, Face_index f1, Face_index f2);

  /// \link PkgIndexedTriangulation2TDSOperations `insert_in_edge()`\endlink in dimension 2, the edge `(a, b) = (f, i)` split by `v`.
  /// Before: `vertex(f, ccw(i)) == a`, `vertex(f, cw(i)) == b`, `vertex(f, i) == u`,
  /// and `n` is the neighbor across the edge, with `vertex(n, ni) == w`.
  /// After: `vertex(f, cw(i)) == v` and `vertex(n, cw(ni)) == v`, the other
  /// vertices of `f` and `n` being unchanged; `g` has the vertices `u`, `v`, `b`
  /// and `h` the vertices `w`, `v`, `a`, at the indices 0, 1, 2.
  /// - vertex positions: `f[cw(i)]`, `g[1]`, `n[cw(ni)]`, `h[1]` hold the new vertex;
  ///   `g[0] <- f[i]`; `g[2] <- f[cw(i)]`; `h[0] <- n[ni]`; `h[2] <- n[cw(ni)]`; the others unchanged
  /// - edge positions: the halves of `(a, b)`, `f[i]` and `g[0]`, come from `f[i]`;
  ///   `n[ni]` and `h[0]` come from `n[ni]`; `g[1] <- f[ccw(i)]`; `h[1] <- n[ccw(ni)]`;
  ///   `f[cw(i)]`, `n[cw(ni)]` unchanged; `f[ccw(i)]`, `g[2]`, `n[ccw(ni)]`, `h[2]` are new
  void after_insert_in_edge(Face_index f, int i, Face_index n, int ni, Face_index g, Face_index h);

  /// \link PkgIndexedTriangulation2TDSOperations `flip()`\endlink of the edge `(f, i)`, `ni` being its index in `n`.
  /// Before: `vertex(f, i) == v`, `vertex(n, ni) == c`, and the edge joins
  /// `vertex(f, ccw(i)) == vertex(n, cw(ni))` and `vertex(f, cw(i)) == vertex(n, ccw(ni))`.
  /// After: `vertex(f, cw(i)) == c` and `vertex(n, cw(ni)) == v`, the other
  /// vertices being unchanged: the new edge joins `v` and `c`.
  /// - vertex positions: `f[cw(i)] <- n[ni]`; `n[cw(ni)] <- f[i]`; the others unchanged
  /// - edge positions: `f[i] <- n[ccw(ni)]`; `n[ni] <- f[ccw(i)]`; `f[ccw(i)]` and
  ///   `n[ccw(ni)]` are the new edge; `f[cw(i)]`, `n[cw(ni)]` unchanged
  void after_flip(Face_index f, int i, Face_index n, int ni);

  /// \link PkgIndexedTriangulation2TDSOperations `detach_degree_3()`\endlink of the vertex `x`. Before: `vertex(f, i) == x`,
  /// `f1 = neighbor(f, ccw(i))` and `f2 = neighbor(f, cw(i))`, with
  /// `vertex(f1, j1) == x` and `vertex(f2, j2) == x`.
  /// After: `vertex(f, i)` is `vertex(f1, cw(j1))` before, the third vertex of
  /// the three faces; `f1` and `f2` are removed after the call.
  /// - vertex positions: `f[i] <- f1[cw(j1)]`
  /// - edge positions: `f[ccw(i)] <- f1[j1]`; `f[cw(i)] <- f2[j2]`; `f[i]` unchanged
  void after_detach_degree_3(Face_index f, int i, Face_index f1, int j1, Face_index f2, int j2);

  /// \link PkgIndexedTriangulation2TDSOperations `detach_vertex_1()`\endlink, dimension 1: `f` is the merged edge; `g` is removed after the call.
  void after_detach_vertex_1(Face_index f, Face_index g);

  /// \link PkgIndexedTriangulation2TDSOperations `reorient()`\endlink: positions 0 and 1 of `f` are swapped, for vertices and edges.
  void after_reorient(Face_index f);

  /// \link PkgIndexedTriangulation2TDSOperations `insert_dim_up()`\endlink: `g` is a copy of `f`.
  void after_copy_face(Face_index g, Face_index f);

  /// \link PkgIndexedTriangulation2TDSOperations `insert_in_edge()`\endlink in dimension 1. Before: `f = (a, b)`. After: `f = (a, v)`, `g = (v, b)`.
  void after_insert_in_edge_1(Face_index f, Face_index g);
};
