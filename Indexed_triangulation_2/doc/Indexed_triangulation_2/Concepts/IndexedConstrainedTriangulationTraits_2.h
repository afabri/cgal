/*!
\ingroup PkgIndexedTriangulation2Concepts
\cgalConcept
\cgalRefines{IndexedDelaunayTriangulationTraits_2}

The geometric traits of constrained triangulations. The intersection types
are only needed with the intersection tags `CGAL::Exact_predicates_tag` and
`CGAL::Exact_intersections_tag`.

\cgalHasModelsBegin
\cgalHasModelsBare{All models of the \cgal concept `Kernel`}
\cgalHasModelsEnd
*/
class IndexedConstrainedTriangulationTraits_2
{
public:
  /// The segment type.
  typedef unspecified_type Segment_2;
  /// A function object: `Segment_2 operator()(Point_2 p, Point_2 q)`.
  typedef unspecified_type Construct_segment_2;
  /// A function object: `std::optional<std::variant<Point_2, Segment_2>> operator()(Segment_2 s, Segment_2 t)`.
  typedef unspecified_type Intersect_2;

  Construct_segment_2 construct_segment_2_object() const;
  Intersect_2 intersect_2_object() const;
};
