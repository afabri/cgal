#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Indexed_constrained_triangulation_2.h>

#include <cstdlib>
#include <iostream>
#include <vector>

using K     = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = K::Point_2;

// With the default intersection tag, constraints may share vertices and overlap,
// but must not cross.
using CDT  = CGAL::Indexed_constrained_Delaunay_triangulation_2<K>;
// With Exact_predicates_tag, crossings are allowed: intersection points are
// constructed and inserted.
using CDTi = CGAL::Indexed_constrained_Delaunay_triangulation_2<K, CGAL::Exact_predicates_tag>;

int main()
{
  // A square domain with a square hole, and points inside.
  CDT cdt;
  const std::vector<Point> outer = { { 0, 0 }, { 10, 0 }, { 10, 10 }, { 0, 10 } };
  const std::vector<Point> hole  = { { 4, 4 }, { 6, 4 }, { 6, 6 }, { 4, 6 } };
  for(const auto* poly : { &outer, &hole })
    for(std::size_t i = 0; i < poly->size(); ++i)
      insert_constraint((*poly)[i], (*poly)[(i + 1) % poly->size()], cdt);
  for(const Point& p : { Point(2, 2), Point(8, 3), Point(3, 8), Point(5, 1) })
    insert(p, cdt);

  // A point on a constraint splits it into two constrained edges.
  insert(Point(5, 0), cdt);

  std::cout << constrained_edges(cdt).size() << " constrained edges, "
            << number_of_finite_faces(cdt) << " finite faces" << std::endl;

  // A vertex in the middle of a constraint can be removed: the constraint
  // goes straight over the hole.
  remove(insert(Point(5, 0), cdt), cdt);
  std::cout << constrained_edges(cdt).size() << " constrained edges after removing (5, 0)" << std::endl;

  // Constraints are removed by their endpoints; the vertices stay.
  remove_constraint(insert(Point(4, 4), cdt), insert(Point(6, 4), cdt), cdt);
  std::cout << constrained_edges(cdt).size() << " constrained edges after removing a side of the hole" << std::endl;

  // A crossing is rejected by the default intersection tag.
  try {
    insert_constraint(Point(0, 0), Point(10, 10), cdt);
  } catch(const CGAL::Constraint_intersection_exception& e) {
    std::cout << "rejected: " << e.what() << std::endl;
  }

  // With Exact_predicates_tag the two diagonals of the square cross at (5, 5).
  CDTi cdti;
  insert_constraint(Point(0, 0), Point(10, 10), cdti);
  const auto chain = insert_constraint(Point(0, 10), Point(10, 0), cdti);
  std::cout << "the second diagonal goes through";
  for(auto v : chain) std::cout << " (" << point(v, cdti) << ")";
  std::cout << std::endl;

  // Each constrained edge once, as (face, index).
  for(auto [f, i] : constrained_edges(cdti))
    std::cout << "constrained edge (" << point(vertex(f, CGAL::ccw(i), cdti), cdti) << ") - ("
              << point(vertex(f, CGAL::cw(i), cdti), cdti) << ")" << std::endl;

  // The edges which are not constrained have the empty circle property:
  // is_delaunay() checks it.

  return (is_valid(cdt) && is_delaunay(cdt) && is_valid(cdti) && is_delaunay(cdti)) ? EXIT_SUCCESS : EXIT_FAILURE;
}
