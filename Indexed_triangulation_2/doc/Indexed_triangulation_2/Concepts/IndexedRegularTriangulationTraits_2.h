/*!
\ingroup PkgIndexedTriangulation2Concepts
\cgalConcept
\cgalRefines{IndexedTriangulationTraits_2}

The geometric traits of regular triangulations.

\cgalHasModelsBegin
\cgalHasModelsBare{All models of the \cgal concept `Kernel`}
\cgalHasModelsEnd
*/
class IndexedRegularTriangulationTraits_2
{
public:
  /// The weighted point type, with `weight()`.
  typedef unspecified_type Weighted_point_2;
  /// A function object: `Point_2 operator()(Weighted_point_2 p)`, the bare point.
  typedef unspecified_type Construct_point_2;
  /// A function object: `Oriented_side operator()(Weighted_point_2 p, q, r, t)`,
  /// `ON_POSITIVE_SIDE` if the power distance of `t` to the power circle of the
  /// counterclockwise triangle `pqr` is negative.
  typedef unspecified_type Power_side_of_oriented_power_circle_2;
  /// A function object: `Bounded_side operator()(Weighted_point_2 p, q, t)` for collinear
  /// points, `ON_BOUNDED_SIDE` if the power distance of `t` to the smallest
  /// circle orthogonal to `p` and `q` is negative.
  typedef unspecified_type Power_side_of_bounded_power_circle_2;

  Construct_point_2 construct_point_2_object() const;
  Power_side_of_oriented_power_circle_2 power_side_of_oriented_power_circle_2_object() const;
  Power_side_of_bounded_power_circle_2 power_side_of_bounded_power_circle_2_object() const;
};
