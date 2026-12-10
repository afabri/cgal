/*!
\ingroup PkgIndexedTriangulation2Concepts
\cgalConcept

An index-based triangulation data structure: vertices and faces are
descriptors (indices), their incidences are given by free functions, and data
is attached to them with property maps.

Besides the member functions listed here, a model provides the free functions
of \ref PkgIndexedTriangulation2TDSFunctions, of
\ref PkgIndexedTriangulation2TDSGraph and of
\ref PkgIndexedTriangulation2TDSOperations, found by argument-dependent lookup,
and a specialization of `boost::graph_traits`: it is a model of `FaceListGraph`,
`HalfedgeListGraph`, `EdgeListGraph`, `VertexListGraph`, `IncidenceGraph` and
`AdjacencyGraph`.

\cgalHasModelsBegin
\cgalHasModels{CGAL::Indexed_triangulation_data_structure_2}
\cgalHasModelsEnd

\sa `TriangulationDataStructureVisitor_2`
*/
class IndexedTriangulationDataStructure_2
{
public:
  /// \name Types
  /// @{

  /// The vertex descriptor.
  typedef unspecified_type Vertex_index;
  /// The face descriptor.
  typedef unspecified_type Face_index;
  /// The halfedge descriptor, constructible from a face and an index in 0, 1, 2,
  /// with the member functions `face()` and \link PkgIndexedTriangulation2TDSFunctions `index()`\endlink.
  typedef unspecified_type Halfedge_index;
  /// The edge descriptor, with the member function \link PkgIndexedTriangulation2TDSGraph `halfedge()`\endlink.
  typedef unspecified_type Edge_index;
  /// Size type.
  typedef unspecified_type size_type;
  /// The property map of a property of value type `T` attached to the
  /// elements of descriptor type `I`, a model of `ReadWritePropertyMap`.
  template <class I, class T> using Property_map = unspecified_type;
  /// @}

  /// \name Dimension and Elements
  /// @{

  /// The dimension, from -2 to 2.
  int dimension() const;
  /// Sets the dimension.
  void set_dimension(int d);
  /// Adds an isolated vertex.
  Vertex_index add_vertex();
  /// Adds a face with the given vertices and null neighbors.
  Face_index add_face(Vertex_index v0, Vertex_index v1, Vertex_index v2);
  /// Marks a vertex as removed.
  void remove_vertex(Vertex_index v);
  /// Marks a face as removed.
  void remove_face(Face_index f);
  /// Whether the vertex is removed.
  bool is_removed(Vertex_index v) const;
  /// Whether the face is removed.
  bool is_removed(Face_index f) const;
  /// Whether the index is the index of a slot.
  bool has_valid_index(Vertex_index v) const;
  /// Whether the index is the index of a slot.
  bool has_valid_index(Face_index f) const;
  /// Removes all elements; property maps are kept.
  void clear();
  /// Swaps two data structures; property maps follow their data structure.
  void swap(IndexedTriangulationDataStructure_2& other);
  /// @}

  /// \name Property Maps
  /// @{

  /// Adds a property, or returns the existing one and `false`.
  template <class I, class T>
  std::pair<Property_map<I, T>, bool> add_property_map(const std::string& name, const T& t = T());
  /// The property of that name and value type, if it exists.
  template <class I, class T>
  std::optional<Property_map<I, T>> property_map(const std::string& name) const;
  /// Removes a property.
  template <class I, class T>
  bool remove_property_map(Property_map<I, T>& pm);
  /// @}
};
