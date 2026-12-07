/*!
\ingroup PkgIndexedTriangulation2Concepts
\cgalConcept

The geometric traits of `CGAL::Indexed_triangulation_2`, for every variant.

\cgalHasModelsBegin
\cgalHasModelsBare{All models of the \cgal concept `Kernel`}
\cgalHasModelsEnd

\sa `IndexedDelaunayTriangulationTraits_2`
\sa `IndexedRegularTriangulationTraits_2`
\sa `IndexedConstrainedTriangulationTraits_2`
*/
class IndexedTriangulationTraits_2
{
public:
  /// The point type. For `CGAL::Flat_torus_space`, it is constructible from two
  /// coordinates and provides `x()` and `y()`.
  typedef unspecified_type Point_2;
  /// The number type (`CGAL::Flat_torus_space`).
  typedef unspecified_type FT;
  /// A function object: `Orientation operator()(Point_2 p, Point_2 q, Point_2 r)`.
  typedef unspecified_type Orientation_2;
  /// A function object: `Comparison_result operator()(Point_2 p, Point_2 q)`, lexicographic.
  typedef unspecified_type Compare_xy_2;

  Orientation_2 orientation_2_object() const;
  Compare_xy_2 compare_xy_2_object() const;
};
