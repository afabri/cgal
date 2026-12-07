/*!
\ingroup PkgIndexedTriangulation2Concepts
\cgalConcept
\cgalRefines{IndexedTriangulationTraits_2}

The geometric traits of Delaunay and constrained Delaunay triangulations.

\cgalHasModelsBegin
\cgalHasModelsBare{All models of the \cgal concept `Kernel`}
\cgalHasModelsEnd
*/
class IndexedDelaunayTriangulationTraits_2
{
public:
  /// A function object: `Oriented_side operator()(Point_2 p, Point_2 q, Point_2 r, Point_2 t)`,
  /// `ON_POSITIVE_SIDE` if `t` is inside the circle of the counterclockwise triangle `pqr`.
  typedef unspecified_type Side_of_oriented_circle_2;

  Side_of_oriented_circle_2 side_of_oriented_circle_2_object() const;
};
