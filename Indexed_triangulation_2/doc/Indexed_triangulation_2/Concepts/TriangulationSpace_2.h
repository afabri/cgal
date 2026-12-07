/*!
\ingroup PkgIndexedTriangulation2Concepts
\cgalConcept

The domain of a triangulation: everything that depends on it, as opposed to
the kind of triangulation (the variant). A space stores its own data in
properties of the data structure, and is stored in the triangulation.

In the member functions, `Tr` is the triangulation type, `V` and `F` its
vertex and face descriptors.

\cgalHasModelsBegin
\cgalHasModels{CGAL::Plane_space}
\cgalHasModels{CGAL::Flat_torus_space}
\cgalHasModelsEnd

\sa `TriangulationVariant_2`
*/
class TriangulationSpace_2
{
public:
  /// \name Types and Constants
  /// @{

  /// The offset of a frame: an empty type if the space has a single frame.
  typedef unspecified_type Offset;
  /// Whether the space has an infinite vertex, the vertex of index 0.
  static constexpr bool has_infinite_vertex;
  /// The Euler characteristic of the data structure in dimension 2.
  int euler_characteristic() const;
  /// @}

  /// \name Data
  /// @{

  /// Creates the initial elements in the empty data structure, and the space's properties.
  template <class Tr> void initialize(Tr& tr);
  /// Re-binds the space's property maps after a copy of the triangulation.
  template <class Tr> void attach(Tr& tr);
  /// @}

  /// \name Elements
  /// @{

  /// Whether `v` is an auxiliary (infinite) vertex.
  template <class Tr> bool is_infinite_vertex(V v, const Tr& tr) const;
  /// Whether `f` is an auxiliary (infinite) face.
  template <class Tr> bool is_infinite_face(F f, const Tr& tr) const;
  /// The finite vertices, as a range of the vertex iterator of the data structure.
  template <class Tr> Iterator_range<typename Tr::vertex_iterator> finite_vertex_range(const Tr& tr) const;
  /// The number of finite vertices which are not hidden.
  template <class Tr> std::size_t count_finite_vertices(const Tr& tr) const;
  /// The number of finite faces.
  template <class Tr> std::size_t count_finite_faces(const Tr& tr) const;
  /// @}

  /// \name Frames
  /// @{

  /// The point of the vertex `i` of `f`, in the frame of `f`.
  template <class Tr> Point point_in_face(F f, int i, const Tr& tr) const;
  /// The point of `mirror_vertex(f, i)`, in the frame of `f`.
  template <class Tr> Point point_across(F f, int i, const Tr& tr) const;
  /// The point `p` in the frame `off`.
  template <class Tr> Point translate(const Point& p, Offset off, const Tr& tr) const;
  /// The frame of `neighbor(f, i)` of a point which is in the frame `off` of `f`.
  template <class Tr> Offset offset_to_neighbor(Offset off, F f, int i, const Tr& tr) const;
  /// The data structure visitor keeping the space's data up to date; `off`
  /// is the frame of the new vertex in the face where it is inserted.
  template <class Tr> TriangulationDataStructureVisitor_2 make_visitor(Tr& tr, Offset off = Offset()) const;
  /// @}

  /// \name Location and Insertion
  /// @{

  /// Locates `p`, starting from `hint`, typically with `ITR_internal::walk()` in dimension 2.
  template <class Tr> Locate_result<F, Offset> locate_point(const Point& p, const Tr& tr, F hint) const;
  /// Inserts `p` located outside the convex hull or the affine hull, with the
  /// isolated vertex `existing` if it is not null.
  template <class Tr, class Visitor> V insert_outside(const Point& p, const Locate_result<F, Offset>& lr, Tr& tr, Visitor& vis, V existing = V()) const;
  /// Whether the space requires the flip of the edge `(f, i)` opposite to a new vertex (the convex hull in the plane).
  template <class Tr> bool must_flip(F f, int i, const Tr& tr) const;
  /// Whether the variant may flip the edge `(f, i)`.
  template <class Tr> bool can_flip(F f, int i, const Tr& tr) const;
  /// @}

  /// \name Validity
  /// @{

  /// Checks the invariants of the space.
  template <class Tr> bool check_validity(const Tr& tr, bool verbose) const;
  /// @}
};
