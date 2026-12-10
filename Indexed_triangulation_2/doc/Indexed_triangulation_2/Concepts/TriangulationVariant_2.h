/*!
\ingroup PkgIndexedTriangulation2Concepts
\cgalConcept

The kind of a triangulation: the type of its points, what the repair does
after an insertion, and the data it maintains (hidden vertices, constrained
edges, constraints). A variant may hold state; it is stored in the
triangulation, and stores its per-element data in properties of the data
structure. Variants derive from `CGAL::Triangulation_variant_base`, which
implements every member, and redefine what they need.

In the member functions, `Tr` is the triangulation type, `V` and `F` its
vertex and face descriptors.

\cgalHasModelsBegin
\cgalHasModels{CGAL::Basic_triangulation_variant}
\cgalHasModels{CGAL::Delaunay_triangulation_variant}
\cgalHasModels{CGAL::Regular_triangulation_variant}
\cgalHasModels{CGAL::Constrained_triangulation_variant}
\cgalHasModels{CGAL::Constrained_Delaunay_triangulation_variant}
\cgalHasModels{CGAL::Constraint_hierarchy}
\cgalHasModelsEnd

\sa `TriangulationSpace_2`
*/
class TriangulationVariant_2
{
public:
  /// \name Types and Constants
  /// @{

  /// The type of the points stored at the vertices, from the geometric traits.
  template <class GT> using Point = unspecified_type;
  /// Whether some vertices can be hidden.
  static constexpr bool has_hidden_vertices;
  /// `true` if the insertion of a range of points may sort them along a
  /// space-filling curve: when the triangulation does not depend on the
  /// order of insertion.
  static constexpr bool sort_range_insertion;
  /// @}

  /// \name Data
  /// @{

  /// Creates the variant's properties and resets its state.
  template <class Tr> void initialize(Tr& tr);
  /// Re-binds the variant's property maps after a copy of the triangulation.
  template <class Tr> void attach(Tr& tr);
  /// The data structure visitor keeping the variant's data up to date.
  template <class Tr> TriangulationDataStructureVisitor_2 make_visitor(Tr& tr);
  /// @}

  /// \name Insertion
  /// @{

  /// Handles the insertion of `p` at `lr` itself when it must: returns the
  /// vertex and whether the repair must run, or nothing for the general case.
  /// (Regular triangulations: hidden points, and points replacing a vertex.)
  /// `existing`, if not null, is the isolated vertex to use (reinsertion of a
  /// hidden vertex after a removal).
  template <class Tr>
  std::optional<std::pair<V, bool>> insert_special(const Point& p, const Locate_result<F, Offset>& lr, Tr& tr, V existing);
  /// Event: the edge `(a, b)` was split by the new vertex `v`.
  template <class Tr> void after_edge_split(V a, V b, V v, Tr& tr);
  /// Called after the point of the new vertex is stored, before the repair.
  template <class Tr> void after_insertion(V v, Tr& tr);
  /// What the repair does with the edge `(f, i)` opposite to the new vertex
  /// `vertex(f, i)`, when the space allows a flip.
  template <class Tr> Repair_action repair_action(F f, int i, const Tr& tr) const;
  /// Hides the vertex `x` (3-1 or 4-2 flip) and returns a face around it.
  template <class Tr, class Visitor> F hide_vertex(V x, Tr& tr, Visitor& vis);
  /// @}

  /// \name Removal
  /// @{

  /// Called first when the visible vertex `v` is removed. Returns the two
  /// vertices to join by a constraint after the removal, if `v` is in the
  /// middle of a constraint. (Constrained variants.)
  template <class Tr> std::optional<std::pair<V, V>> before_removal(V v, Tr& tr);
  /// The hidden vertices of the faces of `v`, taken out of their faces: they
  /// are inserted again, with their index, after the removal. (Regular triangulations.)
  template <class Tr> std::vector<V> extract_hidden_around(V v, Tr& tr);
  /// Whether `x` prevents `(p, w, q)` from being an ear of the hole: the
  /// in-circle test for Delaunay triangulations, the power test for regular ones.
  template <class Tr> bool ear_conflict(const Point& p, const Point& w, const Point& q, const Point& x, const Tr& tr) const;
  /// Called once the hole of a removal is filled, with the edges of the hole
  /// (constrained Delaunay triangulations: Lawson flips from them).
  template <class Tr> void after_hole_filled(const std::vector<std::pair<V, V>>& edges, Tr& tr);
  /// Called last, with the result of \link TriangulationVariant_2::before_removal() `before_removal()`\endlink.
  template <class Tr> void after_removal(std::optional<std::pair<V, V>> merge, Tr& tr);
  /// The data to keep when the dimension decreases and the data structure is rebuilt.
  template <class Tr> unspecified_type extract_for_rebuild(Tr& tr);
  /// Restores the data kept by \link TriangulationVariant_2::extract_for_rebuild() `extract_for_rebuild()`\endlink.
  template <class Tr, class State> void restore_after_rebuild(Tr& tr, const State& state);
  /// Removes the hidden vertex `v` from the data of the variant.
  template <class Tr> void remove_hidden(V v, Tr& tr);
  /// @}

  /// \name Queries and Validity
  /// @{

  /// Whether `v` is hidden.
  template <class Tr> bool is_hidden(V v, const Tr& tr) const;
  /// Whether the edge `(f, i)` is constrained.
  template <class Tr> bool is_constrained(F f, int i, const Tr& tr) const;
  /// Checks the invariants of the variant.
  template <class Tr> bool check_validity(const Tr& tr, bool verbose) const;
  /// @}

  /// \name Renumbering
  /// @{

  /// Called by \link PkgIndexedTriangulation2Storage `reorder(tr)`\endlink and \link PkgIndexedTriangulation2Storage `collect_garbage(tr)`\endlink once the elements are
  /// renumbered: the variant updates the indices it holds outside the internal
  /// properties of the data structure. `new_vertex[v]` and `new_face[f]` are
  /// the new indices of the vertex `v` and of the face `f`, null for removed elements.
  template <class Tr> void after_reorder(const std::vector<V>& new_vertex, const std::vector<F>& new_face, Tr& tr);
  /// @}
};
